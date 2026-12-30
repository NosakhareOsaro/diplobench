"""Call matching semantics.

Deciding whether two diplotype calls agree is a choice, not a fact. A
caller that returns ``*2.002/*4.001`` where the consensus says ``*2/*4``
has identified the same two core alleles at finer resolution. Whether
that counts as agreement depends on the question being asked.

This module makes that choice explicit and records it in the output, so
a reported concordance figure always carries the resolution it was
measured at.

Four levels are provided:

``EXACT``
    Suballele and copy number must both match.

``CORE``
    Suballeles collapse to their core allele. Copy number still matters,
    so ``*1x2/*4`` does not match ``*1/*4``.

``CORE_CN_AGNOSTIC``
    Suballeles collapse and copy number is ignored. Useful for comparing
    a short-read caller that cannot resolve CYP2D6 copy number against
    a long-read or qPCR-backed consensus, where scoring every
    duplication as a mismatch tells you only that one method cannot see
    duplications.

``PHENOTYPE``
    Both calls map to a metaboliser phenotype and those are compared.
    This is the clinically actionable level: a wrong diplotype that
    lands in the right phenotype band changes no prescription.

No-calls are never scored as mismatches. A caller declining to call is a
different failure from a caller calling wrongly, and collapsing the two
is the most common way a benchmark flatters a tool: no-call the hard
samples and concordance on the remainder looks excellent. Concordance
here is computed over attempted calls, with no-call rate reported
alongside it, and neither figure is meaningful without the other.
"""

from __future__ import annotations

from dataclasses import dataclass
from enum import Enum
from typing import Any

from .nomenclature import Diplotype, ParseError, parse_diplotype
from .phenotype import PhenotypeTable, PhenotypeUnavailable

__all__ = [
    "MatchLevel",
    "Outcome",
    "Comparison",
    "compare_calls",
    "compare_strings",
]


class MatchLevel(str, Enum):
    EXACT = "exact"
    CORE = "core"
    CORE_CN_AGNOSTIC = "core_cn_agnostic"
    PHENOTYPE = "phenotype"

    @property
    def description(self) -> str:
        return {
            MatchLevel.EXACT: "suballele and copy number must match",
            MatchLevel.CORE: "suballeles collapsed, copy number compared",
            MatchLevel.CORE_CN_AGNOSTIC: "suballeles collapsed, copy number ignored",
            MatchLevel.PHENOTYPE: "compared as metaboliser phenotype",
        }[self]


class Outcome(str, Enum):
    """Result of comparing one query call against one truth call."""

    MATCH = "match"
    MISMATCH = "mismatch"

    #: The caller returned no call. Counted in the denominator of
    #: no-call rate, excluded from the denominator of concordance.
    QUERY_NO_CALL = "query_no_call"

    #: No consensus call exists for this sample and gene. Excluded from
    #: every denominator: there is nothing to be right or wrong about.
    TRUTH_NO_CALL = "truth_no_call"

    BOTH_NO_CALL = "both_no_call"

    #: The query string would not parse. A bug in the adapter or an
    #: unhandled nomenclature extension, and loud on purpose.
    QUERY_UNPARSEABLE = "query_unparseable"

    #: Phenotype comparison was requested for a gene with no phenotype
    #: mapping available.
    UNSUPPORTED = "unsupported"

    @property
    def is_scored(self) -> bool:
        """Whether this outcome enters the concordance denominator."""
        return self in (Outcome.MATCH, Outcome.MISMATCH)

    @property
    def is_attempted(self) -> bool:
        """Whether the caller attempted a call on a scorable sample."""
        return self in (Outcome.MATCH, Outcome.MISMATCH, Outcome.QUERY_UNPARSEABLE)


@dataclass(frozen=True, slots=True)
class Comparison:
    sample: str
    gene: str
    level: MatchLevel
    outcome: Outcome
    truth: str | None
    query: str | None

    #: Populated for PHENOTYPE comparisons so the report can show what
    #: each diplotype was mapped to before being compared.
    truth_phenotype: str | None = None
    query_phenotype: str | None = None

    #: Set when the outcome is QUERY_UNPARSEABLE or UNSUPPORTED.
    detail: str | None = None


def _normalise(dip: Diplotype, level: MatchLevel) -> Diplotype:
    if level is MatchLevel.EXACT:
        return dip
    if level is MatchLevel.CORE:
        return dip.to_core()
    if level is MatchLevel.CORE_CN_AGNOSTIC:
        return dip.to_core().without_copies()
    raise ValueError(f"{level} is not a structural match level")


def compare_calls(
    *,
    sample: str,
    gene: str,
    truth: Diplotype | None,
    query: Diplotype | None,
    level: MatchLevel,
    truth_raw: str | None = None,
    query_raw: str | None = None,
    phenotypes: PhenotypeTable | None = None,
) -> Comparison:
    """Compare two parsed calls at the given level."""
    base: dict[str, Any] = {
        "sample": sample,
        "gene": gene,
        "level": level,
        "truth": truth_raw if truth_raw is not None else _maybe_str(truth),
        "query": query_raw if query_raw is not None else _maybe_str(query),
    }

    if truth is None and query is None:
        return Comparison(outcome=Outcome.BOTH_NO_CALL, **base)
    if truth is None:
        return Comparison(outcome=Outcome.TRUTH_NO_CALL, **base)
    if query is None:
        return Comparison(outcome=Outcome.QUERY_NO_CALL, **base)

    if level is MatchLevel.PHENOTYPE:
        if phenotypes is None:
            return Comparison(
                outcome=Outcome.UNSUPPORTED,
                detail="no phenotype table supplied",
                **base,
            )
        try:
            truth_pheno = phenotypes.phenotype(gene, truth)
            query_pheno = phenotypes.phenotype(gene, query)
        except PhenotypeUnavailable as exc:
            return Comparison(outcome=Outcome.UNSUPPORTED, detail=str(exc), **base)
        return Comparison(
            outcome=Outcome.MATCH if truth_pheno == query_pheno else Outcome.MISMATCH,
            truth_phenotype=truth_pheno,
            query_phenotype=query_pheno,
            **base,
        )

    matched = _normalise(truth, level) == _normalise(query, level)
    return Comparison(outcome=Outcome.MATCH if matched else Outcome.MISMATCH, **base)


def compare_strings(
    *,
    sample: str,
    gene: str,
    truth: str | None,
    query: str | None,
    level: MatchLevel,
    phenotypes: PhenotypeTable | None = None,
) -> Comparison:
    """Parse both sides, then compare.

    A truth string that will not parse is a data error and raises. A
    query string that will not parse is recorded as
    :attr:`Outcome.QUERY_UNPARSEABLE` and carried into the report,
    because that is a property of the tool under test.
    """
    truth_dip = parse_diplotype(truth, gene=gene)

    try:
        query_dip = parse_diplotype(query, gene=gene)
    except ParseError as exc:
        return Comparison(
            sample=sample,
            gene=gene,
            level=level,
            outcome=Outcome.QUERY_UNPARSEABLE,
            truth=truth,
            query=query,
            detail=str(exc),
        )

    return compare_calls(
        sample=sample,
        gene=gene,
        truth=truth_dip,
        query=query_dip,
        level=level,
        truth_raw=truth,
        query_raw=query,
        phenotypes=phenotypes,
    )


def _maybe_str(dip: Diplotype | None) -> str | None:
    return None if dip is None else str(dip)
