from __future__ import annotations

import pytest

from diplobench.compare import MatchLevel, Outcome, compare_strings
from diplobench.phenotype import load_default_table


@pytest.fixture(scope="module")
def phenotypes():
    return load_default_table()


def _compare(truth, query, level=MatchLevel.CORE, gene="CYP2D6", phenotypes=None):
    return compare_strings(
        sample="S1",
        gene=gene,
        truth=truth,
        query=query,
        level=level,
        phenotypes=phenotypes,
    )


class TestStructuralLevels:
    def test_identical_calls_match_at_every_level(self) -> None:
        for level in (MatchLevel.EXACT, MatchLevel.CORE, MatchLevel.CORE_CN_AGNOSTIC):
            assert _compare("*1/*4", "*1/*4", level).outcome is Outcome.MATCH

    def test_order_does_not_affect_matching(self) -> None:
        assert _compare("*1/*4", "*4/*1").outcome is Outcome.MATCH

    def test_suballele_matters_at_exact_level_only(self) -> None:
        assert (
            _compare("*2/*4", "*2.002/*4", MatchLevel.EXACT).outcome is Outcome.MISMATCH
        )
        assert _compare("*2/*4", "*2.002/*4", MatchLevel.CORE).outcome is Outcome.MATCH

    def test_copy_number_matters_until_it_is_waived(self) -> None:
        assert _compare("*1/*4", "*1x2/*4", MatchLevel.CORE).outcome is Outcome.MISMATCH
        assert (
            _compare("*1/*4", "*1x2/*4", MatchLevel.CORE_CN_AGNOSTIC).outcome
            is Outcome.MATCH
        )

    def test_genuinely_different_alleles_mismatch_at_every_level(self) -> None:
        for level in (MatchLevel.EXACT, MatchLevel.CORE, MatchLevel.CORE_CN_AGNOSTIC):
            assert _compare("*1/*4", "*1/*5", level).outcome is Outcome.MISMATCH

    def test_level_is_recorded_on_the_comparison(self) -> None:
        assert _compare("*1/*4", "*1/*4", MatchLevel.CORE).level is MatchLevel.CORE


class TestNoCallHandling:
    def test_caller_no_call_is_not_a_mismatch(self) -> None:
        assert _compare("*1/*4", "no call").outcome is Outcome.QUERY_NO_CALL

    def test_absent_query_is_a_no_call(self) -> None:
        assert _compare("*1/*4", None).outcome is Outcome.QUERY_NO_CALL

    def test_absent_consensus_is_excluded_rather_than_scored(self) -> None:
        assert _compare(None, "*1/*4").outcome is Outcome.TRUTH_NO_CALL

    def test_neither_side_has_a_call(self) -> None:
        assert _compare(None, None).outcome is Outcome.BOTH_NO_CALL

    def test_outcome_flags_are_consistent(self) -> None:
        assert Outcome.MATCH.is_scored and Outcome.MISMATCH.is_scored
        assert not Outcome.QUERY_NO_CALL.is_scored
        assert not Outcome.TRUTH_NO_CALL.is_scored
        assert Outcome.QUERY_UNPARSEABLE.is_attempted
        assert not Outcome.QUERY_UNPARSEABLE.is_scored


class TestUnparseableQuery:
    def test_recorded_rather_than_raised(self) -> None:
        result = _compare("*1/*4", "something unexpected")
        assert result.outcome is Outcome.QUERY_UNPARSEABLE
        assert result.detail
        assert result.query == "something unexpected"

    def test_unparseable_consensus_raises(self) -> None:
        # A broken truth set is a data error to fix, not a result to
        # report, so it fails loudly.
        from diplobench.nomenclature import ParseError

        with pytest.raises(ParseError):
            _compare("not a diplotype at all", "*1/*4")


class TestPhenotypeLevel:
    def test_same_phenotype_from_different_diplotypes_matches(self, phenotypes) -> None:
        # CYP2C19 *2 and *3 are both no-function, so *1/*2 and *1/*3
        # are both intermediate metabolisers. A caller that confuses
        # them changes no prescription.
        result = compare_strings(
            sample="S1",
            gene="CYP2C19",
            truth="*1/*2",
            query="*1/*3",
            level=MatchLevel.PHENOTYPE,
            phenotypes=phenotypes,
        )
        assert result.outcome is Outcome.MATCH
        assert result.truth_phenotype == "Intermediate Metabolizer"

        # The same pair is a mismatch at the structural level.
        structural = compare_strings(
            sample="S1",
            gene="CYP2C19",
            truth="*1/*2",
            query="*1/*3",
            level=MatchLevel.CORE,
            phenotypes=phenotypes,
        )
        assert structural.outcome is Outcome.MISMATCH

    def test_different_phenotype_bands_mismatch(self, phenotypes) -> None:
        result = compare_strings(
            sample="S1",
            gene="CYP2C19",
            truth="*1/*1",
            query="*2/*2",
            level=MatchLevel.PHENOTYPE,
            phenotypes=phenotypes,
        )
        assert result.outcome is Outcome.MISMATCH
        assert result.truth_phenotype == "Normal Metabolizer"
        assert result.query_phenotype == "Poor Metabolizer"

    def test_phenotypes_are_recorded_for_the_report(self, phenotypes) -> None:
        result = compare_strings(
            sample="S1",
            gene="CYP2D6",
            truth="*1/*1",
            query="*1/*4",
            level=MatchLevel.PHENOTYPE,
            phenotypes=phenotypes,
        )
        assert result.truth_phenotype == "Normal Metabolizer"
        assert result.query_phenotype == "Intermediate Metabolizer"

    def test_missing_table_is_unsupported_not_a_mismatch(self) -> None:
        result = _compare("*1/*4", "*1/*4", MatchLevel.PHENOTYPE, phenotypes=None)
        assert result.outcome is Outcome.UNSUPPORTED
        assert result.detail

    def test_unknown_gene_is_unsupported(self, phenotypes) -> None:
        result = compare_strings(
            sample="S1",
            gene="SLCO1B1",
            truth="*1/*5",
            query="*1/*5",
            level=MatchLevel.PHENOTYPE,
            phenotypes=phenotypes,
        )
        assert result.outcome is Outcome.UNSUPPORTED

    def test_unknown_allele_is_unsupported_not_assumed_normal(self, phenotypes) -> None:
        # The consequential default. An unrecognised CYP2D6 allele must
        # not be scored as normal function.
        result = compare_strings(
            sample="S1",
            gene="CYP2D6",
            truth="*1/*1",
            query="*1/*999",
            level=MatchLevel.PHENOTYPE,
            phenotypes=phenotypes,
        )
        assert result.outcome is Outcome.UNSUPPORTED
        assert "999" in (result.detail or "")

    def test_unresolved_copy_number_cannot_be_scored(self, phenotypes) -> None:
        result = compare_strings(
            sample="S1",
            gene="CYP2D6",
            truth="*1/*1",
            query="*1xN/*1",
            level=MatchLevel.PHENOTYPE,
            phenotypes=phenotypes,
        )
        assert result.outcome is Outcome.UNSUPPORTED
