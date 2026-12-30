"""Benchmark orchestration.

Ties a truth set, one or more call sets and a cohort panel into results.

The iteration is driven by the truth set, not by the call sets. Every
sample and gene with a consensus call is compared for every tool,
whether or not that tool produced output for it. Driving from the call
sets instead would let a tool shrink its own denominator by omitting
samples, and the resulting concordance would not be comparable across
tools.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, field
from typing import Any

from .adapters.base import CallSet
from .cohort import Cohort
from .compare import Comparison, MatchLevel, Outcome, compare_strings
from .metrics import (
    ConcordanceResult,
    HomogeneityResult,
    homogeneity_test,
    stratify,
    summarise,
)
from .phenotype import PhenotypeTable
from .truth import TruthSet

__all__ = ["GeneResult", "BenchmarkRun", "run_benchmark", "DEFAULT_STRATA"]

DEFAULT_STRATA = ("super_population", "population")


@dataclass(slots=True)
class GeneResult:
    """Results for one tool, one gene, one match level."""

    tool: str
    gene: str
    level: MatchLevel
    overall: ConcordanceResult
    strata: dict[str, dict[str, ConcordanceResult]] = field(default_factory=dict)
    homogeneity: dict[str, HomogeneityResult | None] = field(default_factory=dict)
    comparisons: list[Comparison] = field(default_factory=list)

    #: Samples with a consensus call that the tool produced no output
    #: for at all, as opposed to producing an explicit no-call. Usually
    #: means a pipeline dropped them.
    missing_samples: tuple[str, ...] = field(default=())

    @property
    def mismatches(self) -> list[Comparison]:
        return [c for c in self.comparisons if c.outcome is Outcome.MISMATCH]

    @property
    def unparseable(self) -> list[Comparison]:
        return [c for c in self.comparisons if c.outcome is Outcome.QUERY_UNPARSEABLE]

    def as_dict(self, *, include_comparisons: bool = False) -> dict[str, Any]:
        payload: dict[str, Any] = {
            "tool": self.tool,
            "gene": self.gene,
            "level": self.level.value,
            "level_description": self.level.description,
            "overall": self.overall.as_dict(),
            "strata": {
                name: {label: result.as_dict() for label, result in groups.items()}
                for name, groups in self.strata.items()
            },
            "homogeneity": {
                name: (result.as_dict() if result else None)
                for name, result in self.homogeneity.items()
            },
            "missing_samples": list(self.missing_samples),
            "n_mismatches": len(self.mismatches),
            "n_unparseable": len(self.unparseable),
        }
        if include_comparisons:
            payload["comparisons"] = [
                {
                    "sample": c.sample,
                    "gene": c.gene,
                    "outcome": c.outcome.value,
                    "truth": c.truth,
                    "query": c.query,
                    "truth_phenotype": c.truth_phenotype,
                    "query_phenotype": c.query_phenotype,
                    "detail": c.detail,
                }
                for c in self.comparisons
            ]
        return payload


@dataclass(slots=True)
class BenchmarkRun:
    """Every result from one invocation."""

    results: list[GeneResult]
    truth_name: str
    truth_provenance: dict[str, Any]
    cohort_name: str
    cohort_counts: dict[str, dict[str, int]]
    tools: dict[str, dict[str, Any]]
    levels: tuple[str, ...]
    genes: tuple[str, ...]
    warnings: list[str] = field(default_factory=list)
    # Only set when a phenotype level was compared. A phenotype figure
    # cannot be reproduced without knowing which table produced it.
    phenotype_provenance: dict[str, Any] | None = None

    def by_tool(self, tool: str) -> list[GeneResult]:
        return [r for r in self.results if r.tool == tool]

    def select(
        self,
        *,
        tool: str | None = None,
        gene: str | None = None,
        level: MatchLevel | None = None,
    ) -> list[GeneResult]:
        return [
            r
            for r in self.results
            if (tool is None or r.tool == tool)
            and (gene is None or r.gene == gene.upper())
            and (level is None or r.level is level)
        ]

    def as_dict(self, *, include_comparisons: bool = False) -> dict[str, Any]:
        return {
            "truth": {
                "name": self.truth_name,
                "provenance": self.truth_provenance,
            },
            "phenotype_table": self.phenotype_provenance,
            "cohort": {
                "name": self.cohort_name,
                "counts": self.cohort_counts,
            },
            "tools": self.tools,
            "levels": list(self.levels),
            "genes": list(self.genes),
            "warnings": list(self.warnings),
            "results": [
                r.as_dict(include_comparisons=include_comparisons) for r in self.results
            ],
        }


def run_benchmark(
    *,
    truth: TruthSet,
    call_sets: Sequence[CallSet],
    cohort: Cohort | None = None,
    genes: Sequence[str] | None = None,
    levels: Sequence[MatchLevel] = (MatchLevel.CORE, MatchLevel.PHENOTYPE),
    strata: Sequence[str] = DEFAULT_STRATA,
    phenotypes: PhenotypeTable | None = None,
    min_stratum_size: int = 1,
) -> BenchmarkRun:
    """Compare every call set against the truth set.

    ``min_stratum_size`` drops strata with fewer than that many scored
    comparisons from the stratified tables. It does not drop them from
    the overall figures. The default keeps everything, on the view that a
    stratum of three samples with a wide interval is more informative
    than a stratum silently removed, but a threshold is available for
    reports where the small strata are noise.
    """
    if not call_sets:
        raise ValueError("no call sets supplied")

    target_genes = tuple(g.upper() for g in (genes if genes is not None else truth.genes))
    if not target_genes:
        raise ValueError("truth set covers no genes")

    warnings: list[str] = []

    unknown = [g for g in target_genes if g not in truth.genes]
    if unknown:
        warnings.append(
            f"requested gene(s) absent from the truth set, skipped: "
            f"{', '.join(unknown)}"
        )
    target_genes = tuple(g for g in target_genes if g in truth.genes)

    if MatchLevel.PHENOTYPE in levels and phenotypes is None:
        warnings.append(
            "phenotype level requested with no phenotype table; those "
            "comparisons will be reported as unsupported"
        )

    stratum_keys: dict[str, dict[str, str]] = {}
    cohort_counts: dict[str, dict[str, int]] = {}
    if cohort is not None:
        for level_name in strata:
            stratum_keys[level_name] = cohort.stratum_key(level_name)
            cohort_counts[level_name] = cohort.counts(level_name)

        panel_samples = set(cohort.identifiers)
        truth_samples = set(truth.samples)
        unpanelled = truth_samples - panel_samples
        if unpanelled:
            warnings.append(
                f"{len(unpanelled)} sample(s) in the truth set are absent "
                f"from the panel and will stratify as 'unassigned': "
                f"{', '.join(sorted(unpanelled)[:5])}"
                f"{' ...' if len(unpanelled) > 5 else ''}"
            )

    results: list[GeneResult] = []

    for call_set in call_sets:
        produced = set(call_set.samples)

        for gene in target_genes:
            consensus = [(sample, value) for sample, _, value in truth.pairs(gene=gene)]
            missing = tuple(
                sorted(sample for sample, _ in consensus if sample not in produced)
            )
            if missing:
                warnings.append(
                    f"{call_set.tool}/{gene}: no output for {len(missing)} "
                    f"sample(s) with a consensus call, counted as no-calls"
                )

            for level in levels:
                comparisons = [
                    compare_strings(
                        sample=sample,
                        gene=gene,
                        truth=truth_value,
                        query=call_set.get(sample, gene),
                        level=level,
                        phenotypes=phenotypes,
                    )
                    for sample, truth_value in consensus
                ]

                result = GeneResult(
                    tool=call_set.tool,
                    gene=gene,
                    level=level,
                    overall=summarise(comparisons, label="overall"),
                    comparisons=comparisons,
                    missing_samples=missing,
                )

                for level_name, key in stratum_keys.items():
                    grouped = stratify(comparisons, key)
                    if min_stratum_size > 1:
                        grouped = {
                            label: value
                            for label, value in grouped.items()
                            if value.n_scored >= min_stratum_size
                        }
                    result.strata[level_name] = grouped
                    result.homogeneity[level_name] = homogeneity_test(
                        list(grouped.values())
                    )

                results.append(result)

    return BenchmarkRun(
        results=results,
        truth_name=truth.name,
        truth_provenance=truth.provenance.as_dict(),
        phenotype_provenance=(
            phenotypes.provenance()
            if phenotypes is not None and MatchLevel.PHENOTYPE in levels
            else None
        ),
        cohort_name=cohort.name if cohort else "none",
        cohort_counts=cohort_counts,
        tools={
            cs.tool: {
                "version": cs.version,
                "n_calls": len(cs),
                "n_samples": len(cs.samples),
                "genes": list(cs.genes),
                "source_files": [str(p) for p in cs.source_files],
                "notes": list(cs.notes),
            }
            for cs in call_sets
        },
        levels=tuple(level.value for level in levels),
        genes=target_genes,
        warnings=warnings,
    )
