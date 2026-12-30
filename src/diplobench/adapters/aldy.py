"""Aldy adapter.

Reads the ``.aldy`` solution files Aldy writes with ``--output``.

The file is a commented header followed by a TSV body. The solution
itself appears on ``#Solution`` comment lines, one per optimal solution.
Aldy genuinely returns more than one solution when the data support
several equally good explanations, and the ``--solutions`` flag controls
how many it reports.

Multiple reported solutions are recorded as a no-call. Aldy is telling
you it cannot distinguish them, and scoring the first one against the
consensus measures the order Aldy happened to emit them in.
"""

from __future__ import annotations

import re
from pathlib import Path

from .base import AdapterError, CallerAdapter, CallSet, register

__all__ = ["AldyAdapter"]

_SOLUTION = re.compile(r"^#Solution\s+\d+:\s*(?P<alleles>.+?)\s*$")
_GENE_HEADER = re.compile(r"^#(?:Gene|Sample)\b", re.IGNORECASE)


@register
class AldyAdapter(CallerAdapter):
    name = "aldy"
    target_version = "Aldy 4.x .aldy output"

    def load(self, path: Path) -> CallSet:
        path = Path(path)
        files = sorted(path.glob("*.aldy")) if path.is_dir() else [path]
        if not files:
            raise AdapterError(f"no .aldy files under {path}")

        call_set = CallSet(tool=self.name, source_files=list(files))

        for file_path in files:
            sample, gene, solutions = self._parse(file_path)
            if gene is None:
                raise AdapterError(
                    f"{file_path} has no gene column or header; "
                    f"adapter targets {self.target_version}"
                )

            unique = sorted(set(solutions))
            if not unique:
                diplotype = "no call"
            elif len(unique) > 1:
                diplotype = "no call"
                call_set.notes.append(
                    f"{sample}/{gene}: {len(unique)} solutions reported, "
                    f"recorded as no-call"
                )
            else:
                diplotype = unique[0]

            call_set.add(sample, gene, diplotype)

        return call_set

    def _parse(self, file_path: Path) -> tuple[str, str | None, list[str]]:
        sample = file_path.stem
        gene: str | None = None
        solutions: list[str] = []
        body_majors: set[str] = set()
        header: list[str] | None = None

        with open(file_path, encoding="utf-8") as handle:
            for raw in handle:
                line = raw.rstrip("\n")
                if not line.strip():
                    continue

                match = _SOLUTION.match(line)
                if match:
                    solutions.append(self._to_diplotype(match.group("alleles")))
                    continue

                if line.startswith("#"):
                    if _GENE_HEADER.match(line):
                        header = [c.strip().lower() for c in line[1:].split("\t")]
                    continue

                if header is None:
                    continue

                fields = line.split("\t")
                row = dict(zip(header, fields, strict=False))
                if gene is None and row.get("gene"):
                    gene = row["gene"].strip().upper()
                if row.get("sample"):
                    sample = row["sample"].strip()
                major = (row.get("major") or "").strip()
                if major:
                    body_majors.add(major)

        if not solutions and body_majors:
            # Older output without #Solution lines. The body's Major
            # column repeats the called major alleles per variant row.
            solutions.append(self._to_diplotype(", ".join(sorted(body_majors))))

        return sample, gene, solutions

    @staticmethod
    def _to_diplotype(alleles: str) -> str:
        """Turn Aldy's comma-separated allele list into a diplotype.

        Aldy prints ``*1, *4``. Anything that is not two alleles is left
        as the raw string so it fails parsing loudly rather than being
        reshaped into something that happens to parse.
        """
        parts = [p.strip() for p in alleles.split(",") if p.strip()]
        if len(parts) == 2:
            return "/".join(parts)
        return alleles.strip()
