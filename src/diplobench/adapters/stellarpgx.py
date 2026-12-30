"""StellarPGx adapter.

Reads the per-sample ``*_genotype.txt`` files the StellarPGx Nextflow
pipeline writes into its results directory.

StellarPGx matters disproportionately for this benchmark. It is the
caller used in the published characterisations of CYP2D6 variation in
sub-Saharan African populations, which is where the novel star alleles
that the reference tables are still catching up with were described. A
benchmark of star allele calling across ancestries that omits it is not
measuring the state of the art for the populations where the gap is
largest.

The output is a small set of ``Key: value`` lines. StellarPGx reports
candidate genotypes and, separately, its resolved call. Where it offers
several candidates and no single resolved call, this adapter records a
no-call, consistent with the other adapters.
"""

from __future__ import annotations

import re
from pathlib import Path

from .base import AdapterError, CallerAdapter, CallSet, register

__all__ = ["StellarPGxAdapter"]

_KEY_VALUE = re.compile(r"^\s*(?P<key>[A-Za-z][A-Za-z0-9 _/-]*)\s*:\s*(?P<value>.*)$")

# Keys that carry the resolved call, most to least specific.
_CALL_KEYS = (
    "resolved genotype",
    "likely genotype",
    "likely genotypes",
    "genotype",
    "candidate genotypes",
)

_SAMPLE_KEYS = ("sample", "sample id", "sample_id")
_GENE_KEYS = ("gene", "locus")


@register
class StellarPGxAdapter(CallerAdapter):
    name = "stellarpgx"
    target_version = "StellarPGx 1.2 genotype text output"

    def __init__(self, default_gene: str = "CYP2D6") -> None:
        # StellarPGx is run per gene and does not always name the gene
        # in the output body. The pipeline's directory layout carries
        # it, so the directory name is tried before this default.
        self.default_gene = default_gene.upper()

    def load(self, path: Path) -> CallSet:
        path = Path(path)
        if path.is_dir():
            files = sorted(path.rglob("*_genotype.txt"))
            if not files:
                files = sorted(path.rglob("*.txt"))
        else:
            files = [path]

        if not files:
            raise AdapterError(f"no StellarPGx genotype files under {path}")

        call_set = CallSet(tool=self.name, source_files=list(files))

        for file_path in files:
            fields = self._parse(file_path)
            sample = self._first(fields, _SAMPLE_KEYS) or file_path.stem.replace(
                "_genotype", ""
            )
            gene = (
                self._first(fields, _GENE_KEYS)
                or self._gene_from_path(file_path)
                or self.default_gene
            )

            raw_call = self._first(fields, _CALL_KEYS)
            if raw_call is None:
                raise AdapterError(
                    f"{file_path} has none of the expected call keys "
                    f"({', '.join(_CALL_KEYS)}); adapter targets "
                    f"{self.target_version}"
                )

            call_set.add(sample, gene, self._resolve(raw_call))

        return call_set

    def _parse(self, file_path: Path) -> dict[str, str]:
        fields: dict[str, str] = {}
        with open(file_path, encoding="utf-8") as handle:
            for raw in handle:
                match = _KEY_VALUE.match(raw.rstrip("\n"))
                if not match:
                    continue
                key = " ".join(match.group("key").lower().split())
                value = match.group("value").strip()
                # First occurrence wins: StellarPGx repeats some keys in
                # its trailing detail block with less specific values.
                fields.setdefault(key, value)
        return fields

    @staticmethod
    def _first(fields: dict[str, str], keys: tuple[str, ...]) -> str | None:
        for key in keys:
            value = fields.get(key)
            if value:
                return value
        return None

    @staticmethod
    def _gene_from_path(file_path: Path) -> str | None:
        for part in reversed(file_path.parts[:-1]):
            upper = part.upper()
            if upper.startswith(("CYP", "TPMT", "DPYD", "UGT", "SLCO", "NUDT")):
                return upper
        return None

    @staticmethod
    def _resolve(raw: str) -> str:
        """Collapse a candidate list to a single call or a no-call."""
        cleaned = raw.strip().strip("[]")
        if not cleaned:
            return "no call"

        # A semicolon or comma separated list of whole diplotypes means
        # StellarPGx could not resolve between them.
        for separator in (";", ","):
            if separator in cleaned:
                candidates = {c.strip() for c in cleaned.split(separator) if c.strip()}
                if len(candidates) == 1:
                    return candidates.pop()
                return "no call"
        return cleaned
