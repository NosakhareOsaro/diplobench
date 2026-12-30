"""PharmInform adapter.

Reads the JSON report PharmInform's CLI writes, one file per sample.

PharmInform attaches a confidence level to every call and flags calls
resting on a linkage proxy rather than the defining variant, for example
UGT1A1 *28 inferred from *80. Both are available here as filters.

``min_confidence`` defaults to accepting every call. Filtering to
high-confidence calls only is a legitimate question to ask, but it is a
different question, and making it the default would compare PharmInform's
filtered output against other tools' unfiltered output. When the filter
is on, excluded calls become no-calls rather than disappearing, so the
cost of the filter shows up in the no-call rate where it belongs.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from .base import AdapterError, CallerAdapter, CallSet, register

__all__ = ["PharmInformAdapter"]

_CONFIDENCE_ORDER = {"low": 0, "medium": 1, "high": 2}


@register
class PharmInformAdapter(CallerAdapter):
    name = "pharminform"
    target_version = "PharmInform 0.2 report JSON"

    def __init__(
        self,
        min_confidence: str | None = None,
        exclude_proxy_only: bool = False,
    ) -> None:
        if min_confidence is not None:
            key = min_confidence.lower()
            if key not in _CONFIDENCE_ORDER:
                raise AdapterError(
                    f"min_confidence must be one of "
                    f"{', '.join(_CONFIDENCE_ORDER)}, got {min_confidence!r}"
                )
            self.min_confidence: int | None = _CONFIDENCE_ORDER[key]
        else:
            self.min_confidence = None
        self.exclude_proxy_only = exclude_proxy_only

    def load(self, path: Path) -> CallSet:
        path = Path(path)
        files = sorted(path.glob("*.json")) if path.is_dir() else [path]
        if not files:
            raise AdapterError(f"no JSON files under {path}")

        call_set = CallSet(tool=self.name, source_files=list(files))
        filtered = 0

        for file_path in files:
            try:
                with open(file_path, encoding="utf-8") as handle:
                    payload = json.load(handle)
            except json.JSONDecodeError as exc:
                raise AdapterError(f"{file_path} is not valid JSON: {exc}") from exc

            sample = self._sample_id(payload, file_path)
            rows = self._gene_rows(payload)
            if rows is None:
                raise AdapterError(
                    f"{file_path} has no gene rows; adapter targets "
                    f"{self.target_version}"
                )

            for row in rows:
                gene = row.get("gene")
                if not gene:
                    continue
                diplotype = (row.get("diplotype") or "").strip()

                if self._is_filtered(row):
                    filtered += 1
                    diplotype = "no call"

                call_set.add(sample, gene, diplotype)

        if self.min_confidence is not None:
            call_set.notes.append(
                f"min_confidence filter removed {filtered} call(s), "
                f"recorded as no-calls"
            )
        if self.exclude_proxy_only:
            call_set.notes.append("proxy-only alleles excluded")

        return call_set

    def _is_filtered(self, row: dict[str, Any]) -> bool:
        if self.min_confidence is not None:
            level = (row.get("confidence_level") or "").lower()
            rank = _CONFIDENCE_ORDER.get(level)
            if rank is None or rank < self.min_confidence:
                return True
        return bool(self.exclude_proxy_only and row.get("proxy_only_alleles"))

    @staticmethod
    def _sample_id(payload: dict[str, Any], file_path: Path) -> str:
        for key in ("sample", "sample_id", "sampleId"):
            value = payload.get(key)
            if isinstance(value, str) and value.strip():
                return value.strip()
        return file_path.stem

    @staticmethod
    def _gene_rows(payload: dict[str, Any]) -> list[dict[str, Any]] | None:
        for key in ("gene_rows", "genes", "results"):
            rows = payload.get(key)
            if isinstance(rows, list):
                return [r for r in rows if isinstance(r, dict)]
            if isinstance(rows, dict):
                collected = []
                for gene, value in rows.items():
                    if isinstance(value, dict):
                        collected.append({"gene": gene, **value})
                    elif isinstance(value, str):
                        collected.append({"gene": gene, "diplotype": value})
                return collected
        return None
