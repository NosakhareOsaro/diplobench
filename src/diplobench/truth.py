"""Consensus call sets.

The truth side of the comparison. A truth set is a table of sample, gene
and consensus diplotype, carrying its own provenance: where the
consensus came from, which version, and what it does and does not cover.

Provenance is mandatory rather than optional metadata. A concordance
figure against GeT-RM consensus means something different depending on
whether the consensus was established by a single method or by several,
and whether the panel over-represents normal-function alleles, which the
public reference panels do. Reporting the number without the source is
reporting half a result.

A truth set is not a gold standard. Published consensus genotypes carry
their own method bias: alleles invisible to the methods used to
establish the consensus are absent from it, not absent from the samples.
Where a caller and the consensus disagree, the caller is not
automatically wrong, which is exactly why the newly described alleles in
under-represented populations matter here.
"""

from __future__ import annotations

import csv
import hashlib
import json
from collections.abc import Iterator
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from .nomenclature import ParseError, is_no_call, parse_diplotype

__all__ = ["TruthSet", "TruthSetError", "Provenance"]


class TruthSetError(RuntimeError):
    """Raised when a truth set is missing, malformed or unusable."""


@dataclass(frozen=True, slots=True)
class Provenance:
    """Where a truth set came from."""

    source: str
    version: str
    retrieved: str
    url: str | None = None
    checksum: str | None = None
    coverage_note: str | None = None
    limitations: tuple[str, ...] = field(default=())

    def as_dict(self) -> dict[str, Any]:
        return {
            "source": self.source,
            "version": self.version,
            "retrieved": self.retrieved,
            "url": self.url,
            "checksum": self.checksum,
            "coverage_note": self.coverage_note,
            "limitations": list(self.limitations),
        }

    @classmethod
    def from_dict(cls, payload: dict[str, Any]) -> Provenance:
        missing = [k for k in ("source", "version", "retrieved") if not payload.get(k)]
        if missing:
            raise TruthSetError(
                f"truth set provenance is missing required field(s): "
                f"{', '.join(missing)}"
            )
        return cls(
            source=payload["source"],
            version=payload["version"],
            retrieved=payload["retrieved"],
            url=payload.get("url"),
            checksum=payload.get("checksum"),
            coverage_note=payload.get("coverage_note"),
            limitations=tuple(payload.get("limitations", [])),
        )


class TruthSet:
    """Consensus diplotypes keyed by sample then gene."""

    def __init__(
        self,
        calls: dict[str, dict[str, str]],
        provenance: Provenance,
        *,
        name: str = "truth",
    ) -> None:
        self.name = name
        self.provenance = provenance
        self._calls = {
            sample: {gene.upper(): value for gene, value in per_gene.items()}
            for sample, per_gene in calls.items()
        }

    def get(self, sample: str, gene: str) -> str | None:
        return self._calls.get(sample, {}).get(gene.upper())

    @property
    def samples(self) -> tuple[str, ...]:
        return tuple(sorted(self._calls))

    @property
    def genes(self) -> tuple[str, ...]:
        found: set[str] = set()
        for per_gene in self._calls.values():
            found.update(per_gene)
        return tuple(sorted(found))

    def pairs(self, gene: str | None = None) -> Iterator[tuple[str, str, str | None]]:
        """Yield ``(sample, gene, diplotype)`` for every consensus call."""
        for sample in sorted(self._calls):
            for gene_name in sorted(self._calls[sample]):
                if gene is not None and gene_name != gene.upper():
                    continue
                yield sample, gene_name, self._calls[sample][gene_name]

    def coverage(self) -> dict[str, int]:
        """Number of samples with a consensus call, per gene."""
        counts: dict[str, int] = {}
        for _, gene, value in self.pairs():
            if not is_no_call(value):
                counts[gene] = counts.get(gene, 0) + 1
        return dict(sorted(counts.items()))

    def validate(self) -> list[str]:
        """Parse every consensus call, returning a list of problems.

        Run at load time. A truth set with unparseable entries would
        otherwise raise part-way through a benchmark run, after the
        expensive work.
        """
        problems: list[str] = []
        for sample, gene, value in self.pairs():
            try:
                parse_diplotype(value, gene=gene)
            except ParseError as exc:
                problems.append(f"{sample}/{gene}: {exc}")
        return problems

    def __len__(self) -> int:
        return sum(len(per_gene) for per_gene in self._calls.values())

    @classmethod
    def from_json(cls, path: str | Path) -> TruthSet:
        """Load a truth set bundling its calls and provenance in one file.

        Expected shape::

            {
              "name": "...",
              "provenance": {"source": ..., "version": ..., "retrieved": ...},
              "calls": {"NA12878": {"CYP2C19": "*1/*17"}}
            }
        """
        path = Path(path)
        try:
            with open(path, encoding="utf-8") as handle:
                payload = json.load(handle)
        except json.JSONDecodeError as exc:
            raise TruthSetError(f"{path} is not valid JSON: {exc}") from exc

        if "calls" not in payload:
            raise TruthSetError(f"{path} has no 'calls' object")
        if "provenance" not in payload:
            raise TruthSetError(
                f"{path} has no 'provenance' object; a truth set without "
                f"a recorded source cannot be reported against"
            )

        provenance = Provenance.from_dict(payload["provenance"])
        if provenance.checksum is None:
            provenance = Provenance(
                source=provenance.source,
                version=provenance.version,
                retrieved=provenance.retrieved,
                url=provenance.url,
                checksum=file_checksum(path),
                coverage_note=provenance.coverage_note,
                limitations=provenance.limitations,
            )

        truth = cls(
            payload["calls"],
            provenance,
            name=payload.get("name", path.stem),
        )

        problems = truth.validate()
        if problems:
            shown = "\n  ".join(problems[:10])
            more = f"\n  ... and {len(problems) - 10} more" if len(problems) > 10 else ""
            raise TruthSetError(
                f"{path} contains {len(problems)} unparseable consensus "
                f"call(s):\n  {shown}{more}"
            )

        return truth

    @classmethod
    def from_table(
        cls,
        path: str | Path,
        provenance: Provenance,
        *,
        name: str | None = None,
    ) -> TruthSet:
        """Load consensus calls from a CSV or TSV with provenance supplied."""
        path = Path(path)
        calls: dict[str, dict[str, str]] = {}

        with open(path, encoding="utf-8-sig", newline="") as handle:
            first = handle.readline()
            handle.seek(0)
            delimiter = "\t" if first.count("\t") >= first.count(",") else ","
            reader = csv.DictReader(handle, delimiter=delimiter)
            if reader.fieldnames is None:
                raise TruthSetError(f"{path} has no header row")

            lowered = {n.strip().lower(): n for n in reader.fieldnames}
            try:
                sample_col = next(
                    lowered[c] for c in ("sample", "sample_id", "id") if c in lowered
                )
                gene_col = next(lowered[c] for c in ("gene", "locus") if c in lowered)
                dip_col = next(
                    lowered[c]
                    for c in ("diplotype", "consensus", "genotype", "call")
                    if c in lowered
                )
            except StopIteration:
                raise TruthSetError(
                    f"{path} needs sample, gene and diplotype columns; header "
                    f"was {', '.join(reader.fieldnames)}"
                ) from None

            for row in reader:
                sample = (row.get(sample_col) or "").strip()
                gene = (row.get(gene_col) or "").strip()
                if not sample or not gene:
                    continue
                calls.setdefault(sample, {})[gene.upper()] = (
                    row.get(dip_col) or ""
                ).strip()

        if not calls:
            raise TruthSetError(f"{path} contained no consensus calls")

        truth = cls(calls, provenance, name=name or path.stem)
        problems = truth.validate()
        if problems:
            raise TruthSetError(
                f"{path} contains {len(problems)} unparseable consensus "
                f"call(s); first: {problems[0]}"
            )
        return truth


def file_checksum(path: str | Path, algorithm: str = "sha256") -> str:
    """Hex digest of a file, prefixed with the algorithm name."""
    digest = hashlib.new(algorithm)
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 16), b""):
            digest.update(block)
    return f"{algorithm}:{digest.hexdigest()}"
