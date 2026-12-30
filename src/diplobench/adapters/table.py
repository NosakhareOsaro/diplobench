"""Delimited table adapter.

The universal path. Any caller whose output can be reduced to three
columns, sample, gene and diplotype, can be benchmarked without writing
an adapter, which matters because a new caller appears faster than
adapters get written for it.

This is also the adapter to use when calls have been pulled out of a
database or a published supplementary table rather than produced
locally.
"""

from __future__ import annotations

import csv
from pathlib import Path

from .base import AdapterError, CallerAdapter, CallSet, register

__all__ = ["TableAdapter"]

_SAMPLE_COLUMNS = ("sample", "sample_id", "sampleid", "subject", "iid", "id")
_GENE_COLUMNS = ("gene", "gene_symbol", "locus")
_DIPLOTYPE_COLUMNS = (
    "diplotype",
    "genotype",
    "call",
    "star_alleles",
    "result",
)


def _pick(header: list[str], candidates: tuple[str, ...], role: str) -> str:
    lowered = {name.strip().lower(): name for name in header}
    for candidate in candidates:
        if candidate in lowered:
            return lowered[candidate]
    raise AdapterError(
        f"no {role} column found; looked for {', '.join(candidates)}, "
        f"header was {', '.join(header)}"
    )


def _sniff_delimiter(path: Path) -> str:
    with open(path, encoding="utf-8-sig", newline="") as handle:
        first = handle.readline()
    if not first:
        raise AdapterError(f"{path} is empty")
    # Count rather than rely on csv.Sniffer, which guesses badly on
    # files whose first field contains a comma inside quotes.
    tabs, commas = first.count("\t"), first.count(",")
    if tabs == 0 and commas == 0:
        raise AdapterError(f"{path} has no tab or comma in its first line")
    return "\t" if tabs >= commas else ","


@register
class TableAdapter(CallerAdapter):
    """Reads a TSV or CSV of sample, gene and diplotype columns."""

    name = "table"
    target_version = "version independent, any tool via a delimited table"

    def load(self, path: Path) -> CallSet:
        path = Path(path)
        if path.is_dir():
            raise AdapterError(
                f"{path} is a directory; the table adapter takes a single file"
            )

        delimiter = _sniff_delimiter(path)
        call_set = CallSet(tool=self.name, source_files=[path])

        with open(path, encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle, delimiter=delimiter)
            if reader.fieldnames is None:
                raise AdapterError(f"{path} has no header row")

            header = list(reader.fieldnames)
            sample_col = _pick(header, _SAMPLE_COLUMNS, "sample")
            gene_col = _pick(header, _GENE_COLUMNS, "gene")
            dip_col = _pick(header, _DIPLOTYPE_COLUMNS, "diplotype")

            seen: set[tuple[str, str]] = set()
            for line_number, row in enumerate(reader, start=2):
                sample = (row.get(sample_col) or "").strip()
                gene = (row.get(gene_col) or "").strip()
                if not sample or not gene:
                    continue

                key = (sample, gene.upper())
                if key in seen:
                    raise AdapterError(
                        f"{path}:{line_number} repeats {sample}/{gene}; "
                        f"a duplicated call would be counted twice"
                    )
                seen.add(key)

                call_set.add(sample, gene, row.get(dip_col) or "")

        if not call_set.calls:
            raise AdapterError(f"{path} produced no calls")

        version_note = f"columns: {sample_col}, {gene_col}, {dip_col}"
        call_set.notes.append(version_note)
        return call_set
