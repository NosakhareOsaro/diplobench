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


class _Absent:
    """Sentinel for 'not present in the table', distinct from a null value."""

    def __repr__(self) -> str:  # pragma: no cover - debugging aid
        return "<absent>"


_ABSENT = _Absent()

# CPIC's answer when an allele's function is not established. It is a
# real phenotype result, not a failure to look one up: the diplotype was
# recognised and CPIC declines to assign a metaboliser status.
INDETERMINATE = "Indeterminate"


class _Indeterminate(Exception):
    """Internal: a known allele with no established function was reached.

    Raised from deep inside score accumulation and converted to the
    ``Indeterminate`` phenotype at the top. It is deliberately not a
    subclass of :class:`PhenotypeUnavailable`: "CPIC says indeterminate"
    is an answer, whereas PhenotypeUnavailable means no answer exists.
    Conflating them would move thousands of real CYP2D6 results out of
    the comparison and into the unsupported bucket.
    """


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

    def named_haplotype_value(self, hap: Haplotype) -> Any:
        """Table value for a whole haplotype named as a single allele.

        Some tandem arrangements are themselves named alleles with their
        own stated function, rather than two alleles to be combined:
        UGT1A1 ``*80+*28`` and CYP2D6 ``*36+*10`` are single entries in
        CPIC's allele table. Looking the arrangement up before
        decomposing it is what makes those come out right.

        Returns :data:`_ABSENT` when the arrangement is not itself named,
        which is different from a named allele whose value is ``None``.
        """
        return self.alleles.get(str(hap), _ABSENT)


class PhenotypeTable:
    """Phenotype assignment backed by a versioned data file."""

    def __init__(self, payload: dict[str, Any]) -> None:
        self.source: str = payload.get("source", "unspecified")
        self.version: str = payload.get("version", "unspecified")
        self.retrieved: str = payload.get("retrieved", "unspecified")
        self.coverage_note: str | None = payload.get("coverage_note")
        # Present when the table was generated and checked against the
        # source's own enumeration. The report prints it, because "this
        # table reproduces CPIC exactly" is a stronger claim than "this
        # table came from CPIC" and should not be taken on trust.
        self.verification: dict[str, Any] | None = payload.get("verification")
        self.excluded_genes: dict[str, str] = payload.get("excluded_genes", {})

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

    def provenance(self) -> dict[str, Any]:
        """What this table is, for the report and the manifest.

        A phenotype-level figure is not reproducible without knowing
        which table produced it, so this travels with the results rather
        than being left in the file.
        """
        payload: dict[str, Any] = {
            "source": self.source,
            "version": self.version,
            "retrieved": self.retrieved,
            "genes": list(self.genes),
        }
        if self.coverage_note:
            payload["coverage_note"] = self.coverage_note
        if self.excluded_genes:
            payload["excluded_genes"] = dict(self.excluded_genes)
        if self.verification:
            payload["verification"] = self.verification
        return payload

    def phenotype(self, gene: str, diplotype: Diplotype) -> str:
        key = gene.upper()
        model = self._genes.get(key)
        if model is None:
            raise PhenotypeUnavailable(
                f"no phenotype model for {gene}; "
                f"table covers {', '.join(self.genes) or 'nothing'}"
            )

        try:
            if model.model == "activity_score":
                return self._by_activity_score(model, diplotype)
            if model.model == "function_category":
                return self._by_function_category(model, diplotype)
        except _Indeterminate:
            return INDETERMINATE
        raise PhenotypeUnavailable(f"unknown phenotype model {model.model!r} for {gene}")

    def activity_score(self, gene: str, diplotype: Diplotype) -> float:
        """Total activity score, for reporting alongside the phenotype."""
        model = self._genes.get(gene.upper())
        if model is None or model.model != "activity_score":
            raise PhenotypeUnavailable(f"{gene} has no activity score model")
        return self._total_activity(model, diplotype)

    def _haplotype_activity(self, model: GeneModel, hap: Haplotype) -> float:
        # A tandem arrangement may be a named allele with its own stated
        # activity. Use that in preference to summing the units.
        named = model.named_haplotype_value(hap)
        if named is not _ABSENT:
            if named is None:
                raise _Indeterminate(f"{model.gene} {hap} has no established function")
            if not isinstance(named, int | float):
                raise PhenotypeUnavailable(
                    f"{model.gene} {hap} has a non-numeric value "
                    f"in an activity score table"
                )
            return float(named)

        total = 0.0
        for allele in hap.units:
            value = model.allele_value(allele)
            if value is None:
                # A known allele whose function CPIC has not established.
                raise _Indeterminate(
                    f"{model.gene}*{allele.core} has no established function"
                )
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
            copies = allele.minimum_copies
            assert copies is not None  # has_unresolved_copies ruled this out
            total += float(value) * copies
        return total

    def _total_activity(self, model: GeneModel, diplotype: Diplotype) -> float:
        return sum(self._haplotype_activity(model, hap) for hap in diplotype.haplotypes)

    def _growth_per_extra_copy(self, model: GeneModel, diplotype: Diplotype) -> float:
        """Activity one more copy of each lower-bounded allele would add.

        Zero means the stated bound costs nothing: ``*4x≥3`` is at least
        three copies of a no-function allele, and no number of copies of
        a no-function allele changes the score. The phenotype is then
        exact despite the copy number being unresolved.

        Named tandem arrangements contribute nothing here because their
        activity is stated for the arrangement as a whole.
        """
        growth = 0.0
        for hap in diplotype.haplotypes:
            if model.named_haplotype_value(hap) is not _ABSENT:
                continue
            for allele in hap.units:
                if not allele.copies_at_least:
                    continue
                value = model.allele_value(allele)
                if isinstance(value, int | float):
                    growth += float(value)
        return growth

    def _band_phenotype(self, model: GeneModel, score: float) -> str:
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

    def _by_activity_score(self, model: GeneModel, diplotype: Diplotype) -> str:
        score = self._total_activity(model, diplotype)
        phenotype = self._band_phenotype(model, score)

        if self._growth_per_extra_copy(model, diplotype) > 0:
            # The score is only a lower bound, because a bounded allele
            # carries activity and more copies would raise the total. The
            # phenotype is settled only if no larger score could land in
            # a different band, which holds exactly when this is already
            # the top, open-ended band.
            top = model.bands[-1] if model.bands else {}
            if top.get("phenotype") != phenotype or "max" in top:
                raise PhenotypeUnavailable(
                    f"{model.gene} {diplotype} states at least "
                    f"{diplotype.minimum_copies} copies, giving an activity "
                    f"score of at least {score}; a higher count would change "
                    f"the phenotype, so it cannot be assigned"
                )
        return phenotype

    def _by_function_category(self, model: GeneModel, diplotype: Diplotype) -> str:
        categories = []
        for hap in diplotype.haplotypes:
            # A tandem may itself be a named allele with its own function
            # category (UGT1A1 *80+*28).
            named = model.named_haplotype_value(hap)
            if named is not _ABSENT:
                if not isinstance(named, str):
                    raise _Indeterminate(
                        f"{model.gene} {hap} has no established function"
                    )
                categories.append(named)
                continue

            if hap.is_tandem:
                raise PhenotypeUnavailable(
                    f"tandem haplotype {hap} has no function category rule "
                    f"for {model.gene}"
                )
            allele = hap.units[0]
            value = model.allele_value(allele)
            if value is None:
                raise _Indeterminate(
                    f"{model.gene}*{allele.core} has no established function"
                )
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
