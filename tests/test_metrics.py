"""Statistics tests.

Reference values come from published tables, not from this
implementation. A test that compares an implementation against itself
confirms only that it is deterministic.
"""

from __future__ import annotations

import math

import pytest

from diplobench.compare import Comparison, MatchLevel, Outcome
from diplobench.metrics import (
    ConcordanceResult,
    chi_square_sf,
    homogeneity_test,
    stratify,
    summarise,
    wilson_interval,
)


def _comparison(sample: str, outcome: Outcome) -> Comparison:
    return Comparison(
        sample=sample,
        gene="CYP2D6",
        level=MatchLevel.CORE,
        outcome=outcome,
        truth="*1/*2",
        query="*1/*2" if outcome is Outcome.MATCH else "*1/*4",
    )


class TestWilsonInterval:
    @pytest.mark.parametrize(
        ("successes", "total", "expected_low", "expected_high"),
        [
            # Published Wilson score intervals at 95%.
            (10, 10, 0.7225, 1.0000),
            (0, 10, 0.0000, 0.2775),
            (50, 100, 0.4038, 0.5962),
            (95, 100, 0.8883, 0.9785),
            (1, 2, 0.0945, 0.9055),
        ],
    )
    def test_against_published_values(
        self, successes: int, total: int, expected_low: float, expected_high: float
    ) -> None:
        low, high = wilson_interval(successes, total)
        assert low == pytest.approx(expected_low, abs=1e-4)
        assert high == pytest.approx(expected_high, abs=1e-4)

    def test_stays_inside_the_unit_interval(self) -> None:
        # The property the normal approximation fails. At 10/10 the
        # normal approximation gives an upper bound of exactly 1 and a
        # lower bound of 1, which is useless.
        for successes in range(0, 21):
            low, high = wilson_interval(successes, 20)
            assert 0.0 <= low <= high <= 1.0

    def test_no_observations_gives_the_whole_range(self) -> None:
        assert wilson_interval(0, 0) == (0.0, 1.0)

    def test_interval_narrows_as_n_grows(self) -> None:
        widths = [
            wilson_interval(n // 2, n)[1] - wilson_interval(n // 2, n)[0]
            for n in (10, 100, 1000)
        ]
        assert widths[0] > widths[1] > widths[2]

    def test_rejects_impossible_counts(self) -> None:
        with pytest.raises(ValueError, match="exceeds"):
            wilson_interval(11, 10)
        with pytest.raises(ValueError, match="non-negative"):
            wilson_interval(-1, 10)


class TestChiSquareSurvival:
    @pytest.mark.parametrize(
        ("statistic", "dof", "expected"),
        [
            # Standard chi-square critical values: each statistic is the
            # published quantile for the stated tail probability.
            (3.8415, 1, 0.05),
            (6.6349, 1, 0.01),
            (5.9915, 2, 0.05),
            (9.2103, 2, 0.01),
            (7.8147, 3, 0.05),
            (11.3449, 3, 0.01),
            (18.3070, 10, 0.05),
            (1.0000, 1, 0.31731),
            (2.0000, 2, 0.36788),
        ],
    )
    def test_against_published_quantiles(
        self, statistic: float, dof: int, expected: float
    ) -> None:
        assert chi_square_sf(statistic, dof) == pytest.approx(expected, abs=1e-4)

    def test_zero_statistic_is_certain(self) -> None:
        assert chi_square_sf(0.0, 1) == 1.0
        assert chi_square_sf(-1.0, 3) == 1.0

    def test_large_statistic_approaches_zero(self) -> None:
        assert chi_square_sf(200.0, 1) < 1e-20

    def test_monotonically_decreasing(self) -> None:
        values = [chi_square_sf(x, 4) for x in (0.5, 1, 2, 5, 10, 20)]
        assert values == sorted(values, reverse=True)

    def test_both_branches_agree_near_the_crossover(self) -> None:
        # The series and continued fraction expansions switch at
        # x = a + 1. They must agree either side of that boundary or
        # the function has a discontinuity there.
        #
        # They agree to about seven decimal places, which is the
        # truncation error of the two expansions rather than a bug. That
        # is several orders of magnitude finer than the three
        # significant figures a p-value is reported to.
        dof = 4
        a = dof / 2.0
        boundary = 2.0 * (a + 1.0)
        below = chi_square_sf(boundary - 1e-6, dof)
        above = chi_square_sf(boundary + 1e-6, dof)
        assert below == pytest.approx(above, abs=1e-6)

    def test_rejects_zero_degrees_of_freedom(self) -> None:
        with pytest.raises(ValueError):
            chi_square_sf(1.0, 0)


class TestSummarise:
    def test_counts_by_outcome(self) -> None:
        result = summarise(
            [
                _comparison("a", Outcome.MATCH),
                _comparison("b", Outcome.MATCH),
                _comparison("c", Outcome.MISMATCH),
                _comparison("d", Outcome.QUERY_NO_CALL),
                _comparison("e", Outcome.TRUTH_NO_CALL),
            ]
        )
        assert result.n_match == 2
        assert result.n_mismatch == 1
        assert result.n_query_no_call == 1
        assert result.n_truth_no_call == 1

    def test_no_calls_are_excluded_from_the_concordance_denominator(self) -> None:
        # The central claim of the design. Two matches and one no-call
        # is 100% concordance over two attempts, not 67% over three.
        result = summarise(
            [
                _comparison("a", Outcome.MATCH),
                _comparison("b", Outcome.MATCH),
                _comparison("c", Outcome.QUERY_NO_CALL),
            ]
        )
        assert result.n_scored == 2
        assert result.concordance == 1.0
        assert result.no_call_rate == pytest.approx(1 / 3)

    def test_truth_no_calls_are_excluded_from_both_denominators(self) -> None:
        # Nothing to be right or wrong about, and the tool cannot be
        # faulted for not being compared.
        result = summarise(
            [
                _comparison("a", Outcome.MATCH),
                _comparison("b", Outcome.TRUTH_NO_CALL),
            ]
        )
        assert result.n_scored == 1
        assert result.n_scorable == 1
        assert result.no_call_rate == 0.0

    def test_unparseable_counts_against_the_tool(self) -> None:
        # Output that will not parse is a failure to produce a usable
        # call, so it belongs in the no-call numerator even though it is
        # not a no-call.
        result = summarise(
            [
                _comparison("a", Outcome.MATCH),
                _comparison("b", Outcome.QUERY_UNPARSEABLE),
            ]
        )
        assert result.n_scored == 1
        assert result.n_scorable == 2
        assert result.no_call_rate == 0.5

    def test_empty_input_has_no_concordance_rather_than_zero(self) -> None:
        result = summarise([])
        assert result.concordance is None
        assert result.concordance_ci is None
        assert result.no_call_rate is None

    def test_as_dict_keeps_denominators(self) -> None:
        payload = summarise([_comparison("a", Outcome.MATCH)]).as_dict()
        assert payload["n_scored"] == 1
        assert payload["concordance_ci_low"] is not None


class TestStratify:
    def test_groups_by_key(self) -> None:
        comparisons = [
            _comparison("s1", Outcome.MATCH),
            _comparison("s2", Outcome.MISMATCH),
            _comparison("s3", Outcome.MATCH),
        ]
        groups = stratify(comparisons, {"s1": "AFR", "s2": "AFR", "s3": "EUR"})
        assert groups["AFR"].n_scored == 2
        assert groups["AFR"].concordance == 0.5
        assert groups["EUR"].concordance == 1.0

    def test_unmapped_samples_become_visible_not_dropped(self) -> None:
        # A mismatch between the call table and the panel must show up
        # in the output rather than quietly shrinking the cohort.
        groups = stratify([_comparison("s1", Outcome.MATCH)], {})
        assert "unassigned" in groups
        assert groups["unassigned"].n_scored == 1


class TestHomogeneity:
    def _result(self, label: str, match: int, mismatch: int) -> ConcordanceResult:
        return ConcordanceResult(
            label=label,
            n_match=match,
            n_mismatch=mismatch,
            n_query_no_call=0,
            n_truth_no_call=0,
            n_both_no_call=0,
            n_unparseable=0,
            n_unsupported=0,
        )

    def test_identical_strata_give_a_high_p_value(self) -> None:
        test = homogeneity_test(
            [self._result("AFR", 90, 10), self._result("EUR", 90, 10)]
        )
        assert test is not None
        assert test.statistic == pytest.approx(0.0, abs=1e-12)
        assert test.p_value == pytest.approx(1.0)

    def test_divergent_strata_give_a_low_p_value(self) -> None:
        test = homogeneity_test([self._result("AFR", 50, 50), self._result("EUR", 98, 2)])
        assert test is not None
        assert test.p_value < 0.001
        assert test.is_reliable

    def test_matches_a_hand_computed_statistic(self) -> None:
        # 2x2 table [[8, 2], [2, 8]]. Pearson chi-square without
        # continuity correction is n(ad - bc)^2 / (row/col products)
        # = 20 * (64 - 4)^2 / (10*10*10*10) = 20 * 3600 / 10000 = 7.2
        test = homogeneity_test([self._result("a", 8, 2), self._result("b", 2, 8)])
        assert test is not None
        assert test.statistic == pytest.approx(7.2)
        assert test.degrees_of_freedom == 1

    def test_small_expected_counts_are_flagged_as_unreliable(self) -> None:
        test = homogeneity_test([self._result("a", 3, 1), self._result("b", 2, 1)])
        assert test is not None
        assert not test.is_reliable
        assert test.min_expected_count < 5.0

    def test_one_stratum_is_not_a_comparison(self) -> None:
        assert homogeneity_test([self._result("only", 10, 0)]) is None

    def test_strata_with_no_scored_calls_are_ignored(self) -> None:
        assert (
            homogeneity_test([self._result("a", 10, 0), self._result("b", 0, 0)]) is None
        )

    def test_degenerate_table_does_not_divide_by_zero(self) -> None:
        # Every stratum agreed. The statistic is zero by construction
        # and the expected counts include a zero column, so a naive
        # implementation raises here.
        test = homogeneity_test([self._result("a", 10, 0), self._result("b", 20, 0)])
        assert test is not None
        assert test.statistic == 0.0
        assert not math.isnan(test.p_value)
