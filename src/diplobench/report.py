"""Report rendering.

Markdown, written to be read by a person. Intervals are printed next to
every proportion and no figure is printed without its denominator, so a
number cannot be lifted out of a table and quoted without the
uncertainty attached to it.

Where the chi-square homogeneity test is unreliable because an expected
cell count is below five, the p-value is withheld rather than printed
with a footnote. A number in a table gets quoted whatever the footnote
says.
"""

from __future__ import annotations

from collections.abc import Sequence
from datetime import UTC, datetime

from .benchmark import BenchmarkRun, GeneResult
from .compare import MatchLevel, Outcome
from .metrics import ConcordanceResult

__all__ = ["render_markdown", "render_summary_table"]


def _pct(value: float | None) -> str:
    return "n/a" if value is None else f"{value * 100:.1f}%"


def _interval(result: ConcordanceResult) -> str:
    ci = result.concordance_ci
    if ci is None:
        return "n/a"
    return f"{_pct(result.concordance)} ({_pct(ci[0])} to {_pct(ci[1])})"


def _no_call(result: ConcordanceResult) -> str:
    if result.n_scorable == 0:
        return "n/a"
    count = result.n_query_no_call + result.n_unparseable
    return f"{_pct(result.no_call_rate)} ({count}/{result.n_scorable})"


def render_summary_table(results: Sequence[GeneResult]) -> str:
    """One row per tool, gene and level."""
    lines = [
        "| Tool | Gene | Level | Concordance (95% CI) | Scored | No-call rate |",
        "|---|---|---|---|---|---|",
    ]
    for result in sorted(results, key=lambda r: (r.gene, r.level.value, r.tool)):
        overall = result.overall
        lines.append(
            f"| {result.tool} | {result.gene} | {result.level.value} | "
            f"{_interval(overall)} | {overall.n_match}/{overall.n_scored} | "
            f"{_no_call(overall)} |"
        )
    return "\n".join(lines)


def _stratum_section(result: GeneResult, level_name: str) -> list[str]:
    groups = result.strata.get(level_name) or {}
    if not groups:
        return []

    lines = [
        "",
        f"#### {result.tool}, {result.gene}, {result.level.value}, "
        f"by {level_name.replace('_', ' ')}",
        "",
        "| Stratum | Concordance (95% CI) | Scored | Mismatches | No-call rate |",
        "|---|---|---|---|---|",
    ]
    for label, group in groups.items():
        lines.append(
            f"| {label} | {_interval(group)} | {group.n_scored} | "
            f"{group.n_mismatch} | {_no_call(group)} |"
        )

    homogeneity = result.homogeneity.get(level_name)
    if homogeneity is not None:
        lines.append("")
        if homogeneity.is_reliable:
            lines.append(
                f"Homogeneity across strata: chi-square = "
                f"{homogeneity.statistic:.2f} on "
                f"{homogeneity.degrees_of_freedom} df, p = "
                f"{homogeneity.p_value:.3g}."
            )
        else:
            lines.append(
                f"Homogeneity across strata: not tested. The smallest "
                f"expected cell count is {homogeneity.min_expected_count:.2f}, "
                f"below the threshold of 5 at which the chi-square "
                f"approximation holds. Compare the intervals above instead."
            )
    return lines


def render_markdown(
    run: BenchmarkRun,
    *,
    title: str = "Star allele calling concordance",
    max_mismatches: int = 25,
    include_strata: bool = True,
) -> str:
    generated = datetime.now(UTC).strftime("%Y-%m-%d %H:%M UTC")
    provenance = run.truth_provenance

    lines: list[str] = [
        f"# {title}",
        "",
        f"Generated {generated}.",
        "",
        "## What this measures",
        "",
        "Agreement between each tool's diplotype calls and a published "
        "consensus, overall and broken down by population group.",
        "",
        "Concordance is computed over calls the tool attempted on samples "
        "that have a consensus call. No-calls are reported separately and "
        "are not counted as mismatches. Neither figure is interpretable "
        "without the other: a tool can reach high concordance by declining "
        "the difficult samples.",
        "",
        "Consensus genotypes are not ground truth. They carry the method "
        "bias of whatever established them, so a disagreement is a "
        "disagreement, not necessarily a caller error.",
        "",
        "## Truth set",
        "",
        f"- Name: {run.truth_name}",
        f"- Source: {provenance.get('source')}",
        f"- Version: {provenance.get('version')}",
        f"- Retrieved: {provenance.get('retrieved')}",
    ]
    if provenance.get("url"):
        lines.append(f"- URL: {provenance['url']}")
    if provenance.get("checksum"):
        lines.append(f"- Checksum: `{provenance['checksum']}`")
    if provenance.get("coverage_note"):
        lines += ["", f"{provenance['coverage_note']}"]

    limitations = provenance.get("limitations") or []
    if limitations:
        lines += ["", "Stated limitations of this truth set:", ""]
        lines += [f"- {item}" for item in limitations]

    pheno = run.phenotype_provenance
    if pheno:
        lines += [
            "",
            "## Phenotype table",
            "",
            "Used for the phenotype-level comparison below.",
            "",
            f"- Source: {pheno.get('source')}",
            f"- Version: {pheno.get('version')}",
            f"- Retrieved: {pheno.get('retrieved')}",
            f"- Genes: {', '.join(pheno.get('genes') or []) or 'none'}",
        ]
        totals = (pheno.get("verification") or {}).get("totals") or {}
        if totals:
            lines.append(
                f"- Verification: reproduces {totals.get('reproduced')} of the "
                f"{totals.get('cpic_diplotypes')} diplotypes the source "
                f"enumerates for these genes"
            )
        for gene, reason in (pheno.get("excluded_genes") or {}).items():
            lines.append(f"- {gene} is not covered: {reason}")
        if pheno.get("coverage_note"):
            lines += ["", str(pheno["coverage_note"])]

    lines += ["", "## Cohort", ""]
    if run.cohort_counts:
        for level_name, counts in run.cohort_counts.items():
            total = sum(counts.values())
            breakdown = ", ".join(f"{k} {v}" for k, v in counts.items())
            lines.append(
                f"- {level_name.replace('_', ' ').capitalize()} "
                f"({total} samples): {breakdown}"
            )
    else:
        lines.append("- No panel supplied, so no stratification was performed.")

    lines += ["", "## Tools compared", ""]
    for name, meta in run.tools.items():
        version = meta.get("version") or "version not recorded"
        lines.append(
            f"- **{name}** ({version}): {meta['n_calls']} calls across "
            f"{meta['n_samples']} samples, genes "
            f"{', '.join(meta['genes']) or 'none'}"
        )
        for note in meta.get("notes", []):
            lines.append(f"  - {note}")

    lines += [
        "",
        "## Match levels",
        "",
        "| Level | Meaning |",
        "|---|---|",
    ]
    for value in run.levels:
        level = MatchLevel(value)
        lines.append(f"| {level.value} | {level.description} |")

    lines += ["", "## Overall", "", render_summary_table(run.results)]

    if include_strata:
        lines += ["", "## Stratified"]
        any_strata = False
        for result in sorted(run.results, key=lambda r: (r.gene, r.level.value, r.tool)):
            for level_name in result.strata:
                section = _stratum_section(result, level_name)
                if section:
                    any_strata = True
                    lines += section
        if not any_strata:
            lines += ["", "No stratification was performed."]

    lines += _discordance_section(run, max_mismatches)

    if run.warnings:
        lines += ["", "## Warnings", ""]
        lines += [f"- {warning}" for warning in run.warnings]

    lines += [
        "",
        "## Reading this report",
        "",
        "A difference between two strata is only a finding if the "
        "intervals separate. At the sample counts a reference panel "
        "provides, per-population intervals are wide, and two point "
        "estimates twenty points apart can be entirely consistent with "
        "equal underlying performance.",
        "",
        "Unparseable calls are a property of the adapter as much as of "
        "the tool. Before reporting them as tool failures, check that "
        "the adapter targets the output version actually produced.",
        "",
    ]

    return "\n".join(lines)


def _discordance_section(run: BenchmarkRun, limit: int) -> list[str]:
    rows: list[tuple[str, str, str, str, str, str]] = []
    for result in run.results:
        for comparison in result.comparisons:
            if comparison.outcome is Outcome.MISMATCH:
                truth_side = comparison.truth or ""
                query_side = comparison.query or ""
                if comparison.truth_phenotype or comparison.query_phenotype:
                    truth_side = f"{truth_side} [{comparison.truth_phenotype}]"
                    query_side = f"{query_side} [{comparison.query_phenotype}]"
                rows.append(
                    (
                        result.tool,
                        result.gene,
                        result.level.value,
                        comparison.sample,
                        truth_side,
                        query_side,
                    )
                )

    unparseable = [
        (r.tool, r.gene, c.sample, c.query or "", c.detail or "")
        for r in run.results
        for c in r.comparisons
        if c.outcome is Outcome.QUERY_UNPARSEABLE
    ]

    lines: list[str] = []

    if rows:
        lines += [
            "",
            "## Discordant calls",
            "",
            f"{len(rows)} discordant comparison(s)"
            + (f", first {limit} shown." if len(rows) > limit else "."),
            "",
            "| Tool | Gene | Level | Sample | Consensus | Call |",
            "|---|---|---|---|---|---|",
        ]
        for row in sorted(rows)[:limit]:
            lines.append("| " + " | ".join(row) + " |")

    if unparseable:
        # Deduplicated: one adapter bug otherwise fills the table with
        # the same message once per sample.
        seen: dict[tuple[str, str, str], int] = {}
        for tool, gene, _sample, _query, detail in unparseable:
            key = (tool, gene, detail)
            seen[key] = seen.get(key, 0) + 1

        lines += [
            "",
            "## Unparseable calls",
            "",
            "Strings the nomenclature parser rejected. Check the adapter "
            "before reading these as tool failures.",
            "",
            "| Tool | Gene | Count | Reason |",
            "|---|---|---|---|",
        ]
        for (tool, gene, detail), count in sorted(seen.items()):
            lines.append(f"| {tool} | {gene} | {count} | {detail} |")

    return lines
