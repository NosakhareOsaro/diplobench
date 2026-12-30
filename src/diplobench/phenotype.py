"""Diplotype to phenotype mapping.

Phenotype assignment is clinical content with a version and an owner. It
is not something this package should invent, so the mapping lives in a
data file with a recorded source and retrieval date, and anything absent
from that file raises rather than being guessed.

Two models are supported because CPIC uses both:

Activity score
    Each allele carries a numeric activity value. The two haplotype
    values are summed and the total falls into a phenotype band. Used
    for CYP2D6 and CYP2C9.

Function category
    Each allele is labelled (no function, decreased, normal, increased)
    and the pair of labels maps to a phenotype. Used for CYP2C19, TPMT,
    DPYD and others where no numeric score is defined.

Copy number multiplies the activity contribution of a haplotype under
the activity score model, which is the whole reason CYP2D6 duplications
matter clinically. Under the function category model a duplication of a
normal-function allele is treated as increased function where the
source table says so, and otherwise left as the base category, since
inventing a rule there would be inventing clinical content.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from .nomenclature import Allele, Diplotype, Haplotype

__all__ = [
    "PhenotypeTable",
    "PhenotypeUnavailable",
    "GeneModel",
    "default_table_path",
    "load_default_table",
]

DEFAULT_TABLE = Path(__file__).parent / "data" / "phenotype_tables.json"


class PhenotypeUnavailable(LookupError):
    """No phenotype can be assigned for this gene or diplotype."""


def _within_band(score: float, band: dict[str, Any]) -> bool:
    """Test an activity score against one band of a gene's table.

    A band states ``min`` and ``max``, either of which may be absent for
    an open-ended band, and may mark either edge exclusive. An
    ``*_exclusive`` flag with no corresponding bound is meaningless and
    is ignored rather than compared against ``None``.
    """
    low = band.get("min")
    if low is not None:
        if band.get("min_exclusive"):
            if score <= low:
                return False
        elif score < low:
            return False

    high = band.get("max")
    if high is not None:
        if band.get("max_exclusive"):
            if score >= high:
                return False
        elif score > high:
            return False

    return True


@dataclass(frozen=True, slots=True)
class GeneModel:
    gene: str
    model: str  # "activity_score" or "function_category"
    alleles: dict[str, Any]
    bands: list[dict[str, Any]] = field(default_factory=list)
    category_rules: dict[str, str] = field(default_factory=dict)
    default_allele_value: Any = None
    notes: str | None = None

    def allele_value(self, allele: Allele) -> Any:
        """Look up the table value for one allele.

        Tries the full suballele designation first, then the core
        allele. PharmVar suballeles share the function of their core
        allele unless stated otherwise, so falling back to core is
        correct rather than lossy.
        """
        if allele.suballele is not None:
            # Numeric suballeles are dotted (*2.001); legacy letter
            # suballeles are not (*3A). Getting this wrong silently
            # falls back to the core allele, which is usually the right
            # answer and therefore hides the bug.
            if allele.suballele.isdigit():
                full = f"*{allele.core}.{allele.suballele}"
            else:
                full = f"*{allele.core}{allele.suballele}"
            if full in self.alleles:
                return self.alleles[full]
        core = f"*{allele.core}"
        if core in self.alleles:
            return self.alleles[core]
        if self.default_allele_value is not None:
            return self.default_allele_value
        raise PhenotypeUnavailable(f"{self.gene}{core} is not in the phenotype table")


class PhenotypeTable:
    """Phenotype assignment backed by a versioned data file."""

    def __init__(self, payload: dict[str, Any]) -> None:
        self.source: str = payload.get("source", "unspecified")
        self.version: str = payload.get("version", "unspecified")
        self.retrieved: str = payload.get("retrieved", "unspecified")
        self.coverage_note: str | None = payload.get("coverage_note")

        self._genes: dict[str, GeneModel] = {}
        for gene, spec in payload.get("genes", {}).items():
            self._genes[gene.upper()] = GeneModel(
                gene=gene.upper(),
                model=spec["model"],
                alleles=spec.get("alleles", {}),
                bands=spec.get("bands", []),
                category_rules=spec.get("category_rules", {}),
                default_allele_value=spec.get("default_allele_value"),
                notes=spec.get("notes"),
            )

    @property
    def genes(self) -> tuple[str, ...]:
        return tuple(sorted(self._genes))

    def supports(self, gene: str) -> bool:
        return gene.upper() in self._genes

    def phenotype(self, gene: str, diplotype: Diplotype) -> str:
        key = gene.upper()
        model = self._genes.get(key)
        if model is None:
            raise PhenotypeUnavailable(
                f"no phenotype model for {gene}; "
                f"table covers {', '.join(self.genes) or 'nothing'}"
            )

        if model.model == "activity_score":
            return self._by_activity_score(model, diplotype)
        if model.model == "function_category":
            return self._by_function_category(model, diplotype)
        raise PhenotypeUnavailable(f"unknown phenotype model {model.model!r} for {gene}")

    def activity_score(self, gene: str, diplotype: Diplotype) -> float:
        """Total activity score, for reporting alongside the phenotype."""
        model = self._genes.get(gene.upper())
        if model is None or model.model != "activity_score":
            raise PhenotypeUnavailable(f"{gene} has no activity score model")
        return self._total_activity(model, diplotype)

    def _haplotype_activity(self, model: GeneModel, hap: Haplotype) -> float:
        total = 0.0
        for allele in hap.units:
            value = model.allele_value(allele)
            if not isinstance(value, int | float):
                raise PhenotypeUnavailable(
                    f"{model.gene}*{allele.core} has a non-numeric value "
                    f"in an activity score table"
                )
            if allele.has_unresolved_copies:
                raise PhenotypeUnavailable(
                    f"copy number is unresolved (xN) for {model.gene}"
                    f"*{allele.core}; activity score cannot be computed"
                )
            total += float(value) * (allele.copies if allele.copies else 1)
        return total

    def _total_activity(self, model: GeneModel, diplotype: Diplotype) -> float:
        return sum(self._haplotype_activity(model, hap) for hap in diplotype.haplotypes)

    def _by_activity_score(self, model: GeneModel, diplotype: Diplotype) -> str:
        score = self._total_activity(model, diplotype)
        for band in model.bands:
            if not _within_band(score, band):
                continue
            phenotype = band.get("phenotype")
            if not isinstance(phenotype, str):
                raise PhenotypeUnavailable(
                    f"a {model.gene} activity band carries no phenotype name"
                )
            return phenotype
        raise PhenotypeUnavailable(
            f"activity score {score} for {model.gene} falls outside every band"
        )

    def _by_function_category(self, model: GeneModel, diplotype: Diplotype) -> str:
        categories = []
        for hap in diplotype.haplotypes:
            if hap.is_tandem:
                raise PhenotypeUnavailable(
                    f"tandem haplotype {hap} has no function category rule "
                    f"for {model.gene}"
                )
            allele = hap.units[0]
            value = model.allele_value(allele)
            if not isinstance(value, str):
                raise PhenotypeUnavailable(
                    f"{model.gene}*{allele.core} has a non-category value "
                    f"in a function category table"
                )
            categories.append(value)

        rule_key = "|".join(sorted(categories))
        phenotype = model.category_rules.get(rule_key)
        if phenotype is None:
            raise PhenotypeUnavailable(
                f"no rule for category pair {rule_key!r} in {model.gene}"
            )
        return phenotype

    def describe(self) -> str:
        parts = [
            f"source: {self.source}",
            f"version: {self.version}",
            f"retrieved: {self.retrieved}",
            f"genes: {', '.join(self.genes) or 'none'}",
        ]
        if self.coverage_note:
            parts.append(f"coverage: {self.coverage_note}")
        return "\n".join(parts)

    @classmethod
    def from_path(cls, path: str | Path) -> PhenotypeTable:
        with open(path, encoding="utf-8") as handle:
            return cls(json.load(handle))


def default_table_path() -> Path:
    return DEFAULT_TABLE


def load_default_table() -> PhenotypeTable:
    return PhenotypeTable.from_path(DEFAULT_TABLE)
