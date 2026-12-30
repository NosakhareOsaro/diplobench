"""Concordance statistics.

Two decisions here are worth stating, because benchmark numbers are
routinely reported without them and are not interpretable as a result.

Denominators are separated. Concordance is computed over calls the tool
actually attempted on samples that have a consensus call. No-calls and
samples with no consensus are counted and reported, but they do not
enter the concordance denominator. A single "accuracy" figure that
absorbs no-calls rewards a tool for declining the hard cases.

Intervals are Wilson score intervals, not normal approximations. At the
sample sizes a reference panel gives (tens per population group) and the
proportions a working caller produces (above 0.95), the normal
approximation puts the upper bound above 1 and the lower bound in the
wrong place. Wilson stays inside [0, 1] and is close to exact.

The chi-square homogeneity test answers one question: are the
per-stratum concordances different enough to be worth explaining, or is
the spread what sampling noise alone would produce. It is approximate
and unreliable when expected cell counts fall below about five, which
happens easily with per-population strata, so the expected-count
minimum is reported alongside the p-value and the caller is expected to
look at it.
"""

from __future__ import annotations

import math
from collections import Counter
from collections.abc import Iterable, Sequence
from dataclasses import dataclass, field
from typing import Any

from .compare import Comparison, Outcome

__all__ = [
    "ConcordanceResult",
    "HomogeneityResult",
    "wilson_interval",
    "summarise",
    "stratify",
    "homogeneity_test",
    "chi_square_sf",
]

# Two-sided z for a 95% interval. Exposed so the default is visible
# rather than buried as a literal.
Z_95 = 1.959963984540054


def wilson_interval(successes: int, total: int, z: float = Z_95) -> tuple[float, float]:
    """Wilson score interval for a binomial proportion.

    Returns ``(0.0, 1.0)`` for ``total == 0``: with no observations the
    honest interval is the whole range, not an error and not zero.
    """
    if total < 0 or successes < 0:
        raise ValueError("counts must be non-negative")
    if successes > total:
        raise ValueError(f"successes ({successes}) exceeds total ({total})")
    if total == 0:
        return (0.0, 1.0)

    n = float(total)
    p = successes / n
    z2 = z * z
    denom = 1.0 + z2 / n
    centre = (p + z2 / (2.0 * n)) / denom
    margin = (z / denom) * math.sqrt(p * (1.0 - p) / n + z2 / (4.0 * n * n))
    return (max(0.0, centre - margin), min(1.0, centre + margin))


@dataclass(frozen=True, slots=True)
class ConcordanceResult:
    """Concordance for one group of comparisons."""

    label: str
    n_match: int
    n_mismatch: int
    n_query_no_call: int
    n_truth_no_call: int
    n_both_no_call: int
    n_unparseable: int
    n_unsupported: int

    @property
    def n_scored(self) -> int:
        """Comparisons entering the concordance denominator."""
        return self.n_match + self.n_mismatch

    @property
    def n_scorable(self) -> int:
        """Samples with a consensus call, whether or not the tool called.

        The denominator for no-call rate. Excludes samples with no
        consensus, since a tool cannot be faulted for not being compared.
        """
        return self.n_scored + self.n_query_no_call + self.n_unparseable

    @property
    def n_total(self) -> int:
        return (
            self.n_scored
            + self.n_query_no_call
            + self.n_truth_no_call
            + self.n_both_no_call
            + self.n_unparseable
            + self.n_unsupported
        )

    @property
    def concordance(self) -> float | None:
        if self.n_scored == 0:
            return None
        return self.n_match / self.n_scored

    @property
    def concordance_ci(self) -> tuple[float, float] | None:
        if self.n_scored == 0:
            return None
        return wilson_interval(self.n_match, self.n_scored)

    @property
    def no_call_rate(self) -> float | None:
        if self.n_scorable == 0:
            return None
        return (self.n_query_no_call + self.n_unparseable) / self.n_scorable

    @property
    def no_call_rate_ci(self) -> tuple[float, float] | None:
        if self.n_scorable == 0:
            return None
        return wilson_interval(self.n_query_no_call + self.n_unparseable, self.n_scorable)

    def as_dict(self) -> dict[str, Any]:
        ci = self.concordance_ci
        nc_ci = self.no_call_rate_ci
        return {
            "label": self.label,
            "concordance": self.concordance,
            "concordance_ci_low": ci[0] if ci else None,
            "concordance_ci_high": ci[1] if ci else None,
            "n_scored": self.n_scored,
            "n_match": self.n_match,
            "n_mismatch": self.n_mismatch,
            "no_call_rate": self.no_call_rate,
            "no_call_rate_ci_low": nc_ci[0] if nc_ci else None,
            "no_call_rate_ci_high": nc_ci[1] if nc_ci else None,
            "n_query_no_call": self.n_query_no_call,
            "n_truth_no_call": self.n_truth_no_call,
            "n_both_no_call": self.n_both_no_call,
            "n_unparseable": self.n_unparseable,
            "n_unsupported": self.n_unsupported,
            "n_total": self.n_total,
        }


def summarise(comparisons: Iterable[Comparison], label: str = "all") -> ConcordanceResult:
    counts: Counter[Outcome] = Counter(c.outcome for c in comparisons)
    return ConcordanceResult(
        label=label,
        n_match=counts[Outcome.MATCH],
        n_mismatch=counts[Outcome.MISMATCH],
        n_query_no_call=counts[Outcome.QUERY_NO_CALL],
        n_truth_no_call=counts[Outcome.TRUTH_NO_CALL],
        n_both_no_call=counts[Outcome.BOTH_NO_CALL],
        n_unparseable=counts[Outcome.QUERY_UNPARSEABLE],
        n_unsupported=counts[Outcome.UNSUPPORTED],
    )


def stratify(
    comparisons: Iterable[Comparison],
    key: dict[str, str],
    *,
    missing_label: str = "unassigned",
) -> dict[str, ConcordanceResult]:
    """Group comparisons by a per-sample label and summarise each group.

    ``key`` maps sample identifier to stratum label, typically the
    population or super-population from a cohort panel. Samples absent
    from ``key`` are grouped under ``missing_label`` rather than dropped,
    so a mismatch between the call table and the panel is visible in the
    output instead of quietly shrinking the cohort.
    """
    buckets: dict[str, list[Comparison]] = {}
    for comparison in comparisons:
        label = key.get(comparison.sample, missing_label)
        buckets.setdefault(label, []).append(comparison)
    return {
        label: summarise(group, label=label) for label, group in sorted(buckets.items())
    }


@dataclass(frozen=True, slots=True)
class HomogeneityResult:
    statistic: float
    degrees_of_freedom: int
    p_value: float
    min_expected_count: float
    strata: tuple[str, ...] = field(default=())

    @property
    def is_reliable(self) -> bool:
        """Whether the chi-square approximation holds.

        The conventional threshold is an expected count of at least five
        in every cell. Below that the p-value should not be quoted.
        """
        return self.min_expected_count >= 5.0

    def as_dict(self) -> dict[str, Any]:
        return {
            "statistic": self.statistic,
            "degrees_of_freedom": self.degrees_of_freedom,
            "p_value": self.p_value,
            "min_expected_count": self.min_expected_count,
            "is_reliable": self.is_reliable,
            "strata": list(self.strata),
        }


def homogeneity_test(
    results: Sequence[ConcordanceResult],
) -> HomogeneityResult | None:
    """Chi-square test that concordance is equal across strata.

    Returns ``None`` when fewer than two strata have scored comparisons,
    since there is then nothing to compare.
    """
    usable = [r for r in results if r.n_scored > 0]
    if len(usable) < 2:
        return None

    total_match = sum(r.n_match for r in usable)
    total_mismatch = sum(r.n_mismatch for r in usable)
    grand = total_match + total_mismatch

    if total_match == 0 or total_mismatch == 0:
        # Every stratum agreed, or every stratum disagreed. The table is
        # degenerate and the statistic is zero by construction.
        return HomogeneityResult(
            statistic=0.0,
            degrees_of_freedom=len(usable) - 1,
            p_value=1.0,
            min_expected_count=0.0,
            strata=tuple(r.label for r in usable),
        )

    statistic = 0.0
    min_expected = math.inf
    for result in usable:
        row = result.n_scored
        for observed, column_total in (
            (result.n_match, total_match),
            (result.n_mismatch, total_mismatch),
        ):
            expected = row * column_total / grand
            min_expected = min(min_expected, expected)
            statistic += (observed - expected) ** 2 / expected

    dof = len(usable) - 1
    return HomogeneityResult(
        statistic=statistic,
        degrees_of_freedom=dof,
        p_value=chi_square_sf(statistic, dof),
        min_expected_count=min_expected,
        strata=tuple(r.label for r in usable),
    )


# --- Chi-square survival function -------------------------------------
#
# Implemented directly rather than pulling in scipy. This package is
# meant to drop into an existing analysis environment without forcing a
# solver to reconcile a scipy pin, and one upper-tail probability does
# not justify the dependency. The series and continued-fraction
# expansions for the regularised incomplete gamma function are standard;
# tests/test_metrics.py checks them against published chi-square
# quantiles.


def _lower_gamma_series(a: float, x: float, iterations: int = 1000) -> float:
    """Regularised lower incomplete gamma P(a, x) by series expansion."""
    if x <= 0.0:
        return 0.0
    ap = a
    total = 1.0 / a
    term = total
    for _ in range(iterations):
        ap += 1.0
        term *= x / ap
        total += term
        if abs(term) < abs(total) * 1e-16:
            break
    return total * math.exp(-x + a * math.log(x) - math.lgamma(a))


def _upper_gamma_continued_fraction(a: float, x: float, iterations: int = 1000) -> float:
    """Regularised upper incomplete gamma Q(a, x) by continued fraction.

    Modified Lentz's method. Converges quickly for x > a + 1, which is
    where the series expansion above is slow.
    """
    tiny = 1e-300
    b = x + 1.0 - a
    c = 1.0 / tiny
    d = 1.0 / b if b != 0.0 else 1.0 / tiny
    h = d
    for i in range(1, iterations + 1):
        an = -i * (i - a)
        b += 2.0
        d = an * d + b
        if abs(d) < tiny:
            d = tiny
        c = b + an / c
        if abs(c) < tiny:
            c = tiny
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < 1e-16:
            break
    return h * math.exp(-x + a * math.log(x) - math.lgamma(a))


def chi_square_sf(statistic: float, degrees_of_freedom: int) -> float:
    """Upper tail probability of the chi-square distribution.

    ``P(X >= statistic)`` for ``X ~ chi-square(df)``.
    """
    if degrees_of_freedom < 1:
        raise ValueError("degrees of freedom must be at least 1")
    if statistic <= 0.0:
        return 1.0

    a = degrees_of_freedom / 2.0
    x = statistic / 2.0

    if x < a + 1.0:
        return max(0.0, min(1.0, 1.0 - _lower_gamma_series(a, x)))
    return max(0.0, min(1.0, _upper_gamma_continued_fraction(a, x)))
