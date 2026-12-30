"""End to end tests.

The table fixture is built so that the CYP2D6 calls are correct for the
European and East Asian samples and wrong or absent for the African
ones. That is the pattern the harness exists to surface, so these tests
check it is surfaced rather than averaged away.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from diplobench.adapters import get_adapter
from diplobench.benchmark import run_benchmark
from diplobench.cohort import Cohort
from diplobench.compare import MatchLevel, Outcome
from diplobench.phenotype import load_default_table
from diplobench.report import render_markdown
from diplobench.truth import TruthSet


@pytest.fixture
def run(truth_path: Path, panel_path: Path, table_calls_path: Path):
    return run_benchmark(
        truth=TruthSet.from_json(truth_path),
        call_sets=[get_adapter("table").load(table_calls_path)],
        cohort=Cohort.from_panel(panel_path),
        levels=(MatchLevel.CORE, MatchLevel.PHENOTYPE),
        phenotypes=load_default_table(),
    )


class TestOverall:
    def test_covers_every_gene_and_level(self, run) -> None:
        assert len(run.results) == 3 * 2
        assert set(run.genes) == {"CYP2C19", "CYP2D6", "TPMT"}

    def test_perfect_gene_reports_perfect_concordance(self, run) -> None:
        result = run.select(gene="CYP2C19", level=MatchLevel.CORE)[0]
        assert result.overall.concordance == 1.0
        assert result.overall.n_scored == 8
        assert result.overall.no_call_rate == 0.0

    def test_interval_is_wide_at_eight_samples(self, run) -> None:
        # Eight out of eight is not evidence of 100% accuracy. The lower
        # bound should make that obvious.
        result = run.select(gene="CYP2C19", level=MatchLevel.CORE)[0]
        low, high = result.overall.concordance_ci
        assert low < 0.70
        assert high == 1.0

    def test_no_calls_excluded_from_concordance_and_reported(self, run) -> None:
        result = run.select(gene="CYP2D6", level=MatchLevel.CORE)[0]
        # Two of eight samples were no-called.
        assert result.overall.n_query_no_call == 2
        assert result.overall.n_scored == 6
        assert result.overall.no_call_rate == pytest.approx(2 / 8)

    def test_discordant_calls_are_retained_for_inspection(self, run) -> None:
        result = run.select(gene="CYP2D6", level=MatchLevel.CORE)[0]
        mismatches = result.mismatches
        assert {c.sample for c in mismatches} == {"NA18861", "NA19017"}
        assert mismatches[0].truth == "*1/*17"


class TestStratification:
    def test_strata_are_populated(self, run) -> None:
        result = run.select(gene="CYP2D6", level=MatchLevel.CORE)[0]
        assert set(result.strata) == {"super_population", "population"}
        assert set(result.strata["super_population"]) == {"AFR", "EAS", "EUR"}

    def test_the_difference_the_harness_exists_to_find(self, run) -> None:
        # Overall CYP2D6 concordance is 4/6. Split by group, every
        # European and East Asian call is right and every scored
        # African call is wrong. A single figure hides that entirely.
        strata = run.select(gene="CYP2D6", level=MatchLevel.CORE)[0].strata[
            "super_population"
        ]
        assert strata["EUR"].concordance == 1.0
        assert strata["EAS"].concordance == 1.0
        assert strata["AFR"].concordance == 0.0
        assert strata["AFR"].n_scored == 2
        assert strata["AFR"].n_query_no_call == 2

    def test_no_call_burden_also_falls_on_one_group(self, run) -> None:
        strata = run.select(gene="CYP2D6", level=MatchLevel.CORE)[0].strata[
            "super_population"
        ]
        assert strata["AFR"].no_call_rate == 0.5
        assert strata["EUR"].no_call_rate == 0.0

    def test_homogeneity_is_withheld_when_cells_are_too_small(self, run) -> None:
        # Eight samples cannot support the chi-square approximation. The
        # test must say so rather than emit a quotable p-value.
        homogeneity = run.select(gene="CYP2D6", level=MatchLevel.CORE)[0].homogeneity[
            "super_population"
        ]
        assert homogeneity is not None
        assert not homogeneity.is_reliable

    def test_population_level_is_finer_than_super_population(self, run) -> None:
        result = run.select(gene="CYP2D6", level=MatchLevel.CORE)[0]
        assert len(result.strata["population"]) > len(result.strata["super_population"])

    def test_min_stratum_size_trims_only_the_stratified_tables(
        self, truth_path: Path, panel_path: Path, table_calls_path: Path
    ) -> None:
        trimmed = run_benchmark(
            truth=TruthSet.from_json(truth_path),
            call_sets=[get_adapter("table").load(table_calls_path)],
            cohort=Cohort.from_panel(panel_path),
            levels=(MatchLevel.CORE,),
            min_stratum_size=3,
        )
        result = trimmed.select(gene="CYP2D6", level=MatchLevel.CORE)[0]
        assert "AFR" not in result.strata["super_population"]
        # The overall figure is unchanged by the display threshold.
        assert result.overall.n_scored == 6


class TestPhenotypeLevel:
    def test_phenotype_forgives_a_structural_error(self, run) -> None:
        # NA18861 CYP2D6: consensus *1/*17 (activity 1.5, normal),
        # called *1/*1 (activity 2.0, normal). Wrong diplotype, same
        # phenotype band, so no prescription changes.
        structural = run.select(gene="CYP2D6", level=MatchLevel.CORE)[0]
        phenotype = run.select(gene="CYP2D6", level=MatchLevel.PHENOTYPE)[0]
        assert phenotype.overall.concordance > structural.overall.concordance

    def test_tandem_free_genes_are_all_supported(self, run) -> None:
        result = run.select(gene="CYP2C19", level=MatchLevel.PHENOTYPE)[0]
        assert result.overall.n_unsupported == 0


class TestMultipleTools:
    def test_tools_are_compared_on_the_same_denominator(
        self, truth_path: Path, panel_path: Path, fixtures: Path, table_calls_path: Path
    ) -> None:
        # PharmCAT output covers two samples, the table covers eight.
        # Both must be scored against all eight consensus calls, or the
        # smaller output would get a flattering denominator.
        result = run_benchmark(
            truth=TruthSet.from_json(truth_path),
            call_sets=[
                get_adapter("table").load(table_calls_path),
                get_adapter("pharmcat").load(fixtures / "pharmcat"),
            ],
            cohort=Cohort.from_panel(panel_path),
            levels=(MatchLevel.CORE,),
            genes=["CYP2C19"],
        )
        table_result = result.select(tool="table", gene="CYP2C19")[0]
        pharmcat_result = result.select(tool="pharmcat", gene="CYP2C19")[0]

        assert table_result.overall.n_total == 8
        assert pharmcat_result.overall.n_total == 8
        assert pharmcat_result.overall.n_scored == 2
        assert pharmcat_result.overall.n_query_no_call == 6

    def test_samples_absent_from_a_tool_are_listed(
        self, truth_path: Path, fixtures: Path
    ) -> None:
        result = run_benchmark(
            truth=TruthSet.from_json(truth_path),
            call_sets=[get_adapter("pharmcat").load(fixtures / "pharmcat")],
            levels=(MatchLevel.CORE,),
            genes=["CYP2C19"],
        )
        gene_result = result.select(gene="CYP2C19")[0]
        assert len(gene_result.missing_samples) == 6
        assert "NA19700" in gene_result.missing_samples
        assert any("no output for 6" in w for w in result.warnings)


class TestWarnings:
    def test_gene_absent_from_the_truth_set(
        self, truth_path: Path, table_calls_path: Path
    ) -> None:
        result = run_benchmark(
            truth=TruthSet.from_json(truth_path),
            call_sets=[get_adapter("table").load(table_calls_path)],
            genes=["CYP2C19", "SLCO1B1"],
            levels=(MatchLevel.CORE,),
        )
        assert any("SLCO1B1" in w for w in result.warnings)
        assert result.genes == ("CYP2C19",)

    def test_phenotype_level_without_a_table_warns(
        self, truth_path: Path, table_calls_path: Path
    ) -> None:
        result = run_benchmark(
            truth=TruthSet.from_json(truth_path),
            call_sets=[get_adapter("table").load(table_calls_path)],
            levels=(MatchLevel.PHENOTYPE,),
            phenotypes=None,
        )
        assert any("unsupported" in w for w in result.warnings)
        assert result.results[0].overall.n_scored == 0

    def test_samples_missing_from_the_panel(
        self, truth_path: Path, table_calls_path: Path, tmp_path: Path
    ) -> None:
        small = tmp_path / "small.panel"
        small.write_text("NA12878 CEU EUR female\n", encoding="utf-8")
        result = run_benchmark(
            truth=TruthSet.from_json(truth_path),
            call_sets=[get_adapter("table").load(table_calls_path)],
            cohort=Cohort.from_panel(small),
            levels=(MatchLevel.CORE,),
        )
        assert any("absent from the panel" in w for w in result.warnings)
        unassigned = result.select(gene="CYP2C19")[0].strata["super_population"]
        assert "unassigned" in unassigned

    def test_no_call_sets_is_an_error(self, truth_path: Path) -> None:
        with pytest.raises(ValueError, match="no call sets"):
            run_benchmark(truth=TruthSet.from_json(truth_path), call_sets=[])


class TestPhenotypeProvenance:
    def test_recorded_when_a_phenotype_level_ran(self, run) -> None:
        pheno = run.phenotype_provenance
        assert pheno is not None
        assert "CPIC" in pheno["source"]
        assert pheno["verification"]["totals"]["reproduced"] == 25666

    def test_absent_when_no_phenotype_level_ran(
        self, truth_path: Path, table_calls_path: Path
    ) -> None:
        # Recording a phenotype table that was never consulted would
        # imply the figures depend on it.
        result = run_benchmark(
            truth=TruthSet.from_json(truth_path),
            call_sets=[get_adapter("table").load(table_calls_path)],
            levels=(MatchLevel.CORE,),
            phenotypes=load_default_table(),
        )
        assert result.phenotype_provenance is None

    def test_printed_in_the_report(self, run) -> None:
        text = render_markdown(run)
        assert "## Phenotype table" in text
        assert "Verification: reproduces 25666" in text
        # The exclusions have to reach the reader: DPYD is a gene they
        # would otherwise assume was covered.
        assert "DPYD is not covered" in text


class TestSerialisation:
    def test_round_trips_to_json_safe_types(self, run) -> None:
        import json

        payload = run.as_dict(include_comparisons=True)
        restored = json.loads(json.dumps(payload))
        assert restored["truth"]["provenance"]["source"]
        assert restored["results"][0]["overall"]["n_scored"] >= 0

    def test_comparisons_are_omitted_by_default(self, run) -> None:
        assert "comparisons" not in run.as_dict()["results"][0]


class TestReport:
    def test_renders_without_error(self, run) -> None:
        text = render_markdown(run)
        assert "# Star allele calling concordance" in text
        assert "GeT-RM" in text

    def test_every_proportion_carries_its_denominator(self, run) -> None:
        text = render_markdown(run)
        # Concordance cells are "x/y", no-call cells are "(x/y)".
        assert "4/6" in text or "6/6" in text
        assert "(2/8)" in text

    def test_limitations_are_printed(self, run) -> None:
        assert "over-represent normal-function alleles" in render_markdown(run)

    def test_unreliable_homogeneity_withholds_the_p_value(self, run) -> None:
        text = render_markdown(run)
        assert "not tested" in text
        assert "below the threshold of 5" in text

    def test_discordant_calls_are_tabulated(self, run) -> None:
        text = render_markdown(run)
        assert "## Discordant calls" in text
        assert "NA18861" in text

    def test_strata_can_be_suppressed(self, run) -> None:
        text = render_markdown(run, include_strata=False)
        assert "by super population" not in text

    def test_unparseable_section_appears_only_when_relevant(self, run) -> None:
        assert "## Unparseable calls" not in render_markdown(run)

    def test_unparseable_calls_are_grouped_not_repeated(
        self, truth_path: Path, tmp_path: Path
    ) -> None:
        # One adapter bug across eight samples should be one row, not
        # eight identical rows.
        path = tmp_path / "broken.tsv"
        lines = ["sample\tgene\tdiplotype"]
        for sample in TruthSet.from_json(truth_path).samples:
            lines.append(f"{sample}\tCYP2C19\tWEIRD")
        path.write_text("\n".join(lines) + "\n", encoding="utf-8")

        result = run_benchmark(
            truth=TruthSet.from_json(truth_path),
            call_sets=[get_adapter("table").load(path)],
            levels=(MatchLevel.CORE,),
            genes=["CYP2C19"],
        )
        gene_result = result.select(gene="CYP2C19")[0]
        assert len(gene_result.unparseable) == 8
        assert gene_result.overall.n_scored == 0
        assert gene_result.overall.no_call_rate == 1.0

        text = render_markdown(result)
        assert "## Unparseable calls" in text
        assert text.count("| table | CYP2C19 | 8 |") == 1


class TestOutcomeCoverage:
    def test_every_outcome_is_reachable(self, run) -> None:
        # A guard against an outcome being defined but never produced,
        # which would mean a case silently falls into the wrong bucket.
        seen = {c.outcome for r in run.results for c in r.comparisons}
        assert Outcome.MATCH in seen
        assert Outcome.MISMATCH in seen
        assert Outcome.QUERY_NO_CALL in seen
