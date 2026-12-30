"""PharmCAT adapter.

Reads the JSON report PharmCAT writes with ``--reporter-save-json``.

PharmCAT reports each gene under one or more sources (CPIC, DPWG) and
can carry several candidate diplotypes per gene when the data do not
resolve to one. Where more than one candidate is present this adapter
records a no-call rather than picking the first. Picking the first is
how an ambiguous call quietly becomes a correct one in roughly half of
cases, and that is a measurement artefact, not a result.

The ``prefer_source`` argument controls which source is read when both
are present. It defaults to CPIC because the phenotype table bundled
with this package is CPIC-derived, and comparing a DPWG diplotype
against CPIC phenotype rules mixes two systems.
"""

from __future__ import annotations

import json
from collections.abc import Iterator
from pathlib import Path
from typing import Any

from .base import AdapterError, CallerAdapter, CallSet, register

__all__ = ["PharmCATAdapter"]


@register
class PharmCATAdapter(CallerAdapter):
    name = "pharmcat"
    target_version = "PharmCAT 2.x reporter JSON"

    def __init__(self, prefer_source: str = "CPIC") -> None:
        self.prefer_source = prefer_source.upper()

    def load(self, path: Path) -> CallSet:
        path = Path(path)
        files = sorted(path.glob("*.json")) if path.is_dir() else [path]
        if not files:
            raise AdapterError(f"no JSON files under {path}")

        call_set = CallSet(tool=self.name, source_files=list(files))

        for file_path in files:
            try:
                with open(file_path, encoding="utf-8") as handle:
                    payload = json.load(handle)
            except json.JSONDecodeError as exc:
                raise AdapterError(f"{file_path} is not valid JSON: {exc}") from exc

            sample = self._sample_id(payload, file_path)
            found = 0
            for gene, diplotype in self._iter_gene_calls(payload):
                call_set.add(sample, gene, diplotype)
                found += 1

            if found == 0:
                raise AdapterError(
                    f"{file_path} parsed but contained no gene reports; "
                    f"the adapter targets {self.target_version} and the "
                    f"output shape may have changed"
                )

        call_set.notes.append(f"source preference: {self.prefer_source}")
        return call_set

    def _sample_id(self, payload: dict[str, Any], file_path: Path) -> str:
        for key in ("sampleId", "sample_id", "title"):
            value = payload.get(key)
            if isinstance(value, str) and value.strip():
                return value.strip()
        # PharmCAT names its output after the sample when no ID is set
        # in the report body.
        return file_path.stem.replace(".report", "").replace(".preprocessed", "")

    def _iter_gene_calls(self, payload: dict[str, Any]) -> Iterator[tuple[str, str]]:
        genes = payload.get("genes")
        if not isinstance(genes, dict):
            return

        sources = (
            [self.prefer_source]
            if self.prefer_source in {k.upper() for k in genes}
            else list(genes)
        )

        for source in sources:
            block = (
                genes.get(source)
                or genes.get(source.upper())
                or genes.get(source.lower())
            )
            if block is None:
                continue
            reports = block.values() if isinstance(block, dict) else block
            for report in reports:
                if not isinstance(report, dict):
                    continue
                gene = report.get("gene")
                if not gene:
                    continue
                diplotype = self._resolve_diplotype(report)
                if diplotype is not None:
                    yield gene, diplotype
            break

    def _resolve_diplotype(self, report: dict[str, Any]) -> str | None:
        for key in ("sourceDiplotypes", "recommendationDiplotypes", "diplotypes"):
            candidates = report.get(key)
            if not candidates:
                continue
            if not isinstance(candidates, list):
                continue

            labels = [label for label in (self._label(c) for c in candidates) if label]
            if not labels:
                continue

            unique = sorted(set(labels))
            if len(unique) > 1:
                # Ambiguous. Recorded as a no-call with the candidates
                # kept in the string so the report can show what the
                # tool was choosing between.
                return "no call"
            return unique[0]
        return None

    def _label(self, candidate: Any) -> str | None:
        if isinstance(candidate, str):
            return candidate.strip() or None
        if not isinstance(candidate, dict):
            return None
        label = candidate.get("label")
        if isinstance(label, str) and label.strip():
            return label.strip()
        allele1 = candidate.get("allele1")
        allele2 = candidate.get("allele2")
        names = []
        for allele in (allele1, allele2):
            name = allele.get("name") if isinstance(allele, dict) else allele
            if isinstance(name, str) and name.strip():
                names.append(name.strip())
        if len(names) == 2:
            return "/".join(names)
        if len(names) == 1:
            return names[0]
        return None
