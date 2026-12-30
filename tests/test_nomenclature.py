from __future__ import annotations

import pytest

from diplobench.nomenclature import (
    Allele,
    ParseError,
    is_no_call,
    parse_diplotype,
    parse_haplotype,
)


class TestNoCall:
    @pytest.mark.parametrize(
        "text",
        ["", " ", ".", "./.", "no call", "NO CALL", "n/a", "unknown", "not called"],
    )
    def test_recognised_tokens(self, text: str) -> None:
        assert is_no_call(text)
        assert parse_diplotype(text) is None

    def test_none_is_a_no_call(self) -> None:
        assert is_no_call(None)
        assert parse_diplotype(None) is None

    def test_junk_is_not_silently_a_no_call(self) -> None:
        # The important property: an unrecognised string must raise
        # rather than join the no-call bucket, or an adapter bug becomes
        # an inflated no-call rate instead of a visible failure.
        with pytest.raises(ParseError):
            parse_diplotype("banana")


class TestOrderIndependence:
    def test_haplotype_order_does_not_matter(self) -> None:
        assert parse_diplotype("*1/*2") == parse_diplotype("*2/*1")

    def test_canonical_string_is_numerically_sorted(self) -> None:
        assert str(parse_diplotype("*10/*9")) == "*9/*10"

    def test_core_alleles_sort_numerically_not_lexically(self) -> None:
        # *9 before *10. Lexical sorting would put *10 first and make
        # two spellings of the same call compare unequal.
        assert str(parse_diplotype("*2/*10")) == "*2/*10"
        assert str(parse_diplotype("*10/*2")) == "*2/*10"


class TestSuballeles:
    def test_numeric_suballele(self) -> None:
        dip = parse_diplotype("*2.001/*4.002")
        assert dip is not None
        assert str(dip) == "*2.001/*4.002"
        assert str(dip.to_core()) == "*2/*4"

    def test_legacy_letter_suballele(self) -> None:
        dip = parse_diplotype("*1/*3A")
        assert dip is not None
        assert str(dip) == "*1/*3A"
        assert str(dip.to_core()) == "*1/*3"

    def test_suballele_differs_from_core_at_exact_resolution(self) -> None:
        assert parse_diplotype("*2.001/*4") != parse_diplotype("*2/*4")
        assert parse_diplotype("*2.001/*4").to_core() == parse_diplotype("*2/*4")


class TestCopyNumber:
    def test_duplication(self) -> None:
        dip = parse_diplotype("*1x2/*4")
        assert dip is not None
        assert str(dip) == "*1x2/*4"
        assert dip.total_copies == 3

    def test_unresolved_copy_number_is_distinct_from_one_copy(self) -> None:
        unresolved = parse_diplotype("*1xN/*4")
        single = parse_diplotype("*1/*4")
        assert unresolved != single
        assert unresolved.total_copies is None

    def test_copy_number_can_be_dropped(self) -> None:
        assert parse_diplotype("*1x2/*4").without_copies() == parse_diplotype("*1/*4")

    def test_whole_gene_deletion_contributes_no_copies(self) -> None:
        # *5 is the CYP2D6 whole-gene deletion.
        assert parse_diplotype("*1/*5").total_copies == 1
        assert parse_diplotype("*5/*5").total_copies == 0

    def test_zero_copies_rejected(self) -> None:
        with pytest.raises(ParseError):
            parse_diplotype("*1x0/*4")


class TestLowerBoundedCopies:
    """``x>=3``, which CPIC writes ``x≥3``: at least three copies."""

    def test_parsed_as_a_bound_not_an_exact_count(self) -> None:
        dip = parse_diplotype("*1x≥3/*4")
        assert dip is not None
        allele = (
            dip.haplotypes[1].units[0]
            if dip.haplotypes[1].units[0].core == "1"
            else dip.haplotypes[0].units[0]
        )
        assert allele.copies == 3
        assert allele.copies_at_least
        assert not allele.has_exact_copies

    def test_ascii_spelling_is_accepted(self) -> None:
        assert parse_diplotype("*1x>=3/*4") == parse_diplotype("*1x≥3/*4")

    def test_round_trips_to_the_unicode_form(self) -> None:
        assert str(parse_diplotype("*1x>=3/*4")) == "*1x≥3/*4"

    def test_distinct_from_an_exact_count_and_from_xN(self) -> None:
        bounded = parse_diplotype("*1x≥3/*4")
        exact = parse_diplotype("*1x3/*4")
        unresolved = parse_diplotype("*1xN/*4")
        assert bounded != exact
        assert bounded != unresolved
        assert exact != unresolved

    def test_no_exact_total_but_a_usable_minimum(self) -> None:
        dip = parse_diplotype("*1x≥3/*4")
        assert dip.total_copies is None
        assert dip.minimum_copies == 4

    def test_xN_bounds_nothing(self) -> None:
        # The distinction the three forms exist for: xN gives no bound
        # at all, so there is no minimum to report.
        assert parse_diplotype("*1xN/*4").minimum_copies is None

    def test_at_least_one_collapses_to_a_bare_allele(self) -> None:
        # Three spellings of one copy must be one call, or two tools
        # reporting the same thing would be scored as disagreeing.
        bare = parse_diplotype("*1/*4")
        assert parse_diplotype("*1x≥1/*4") == bare
        assert parse_diplotype("*1x1/*4") == bare
        assert str(parse_diplotype("*1x1/*4")) == "*1/*4"

    def test_at_least_an_unknown_number_is_rejected(self) -> None:
        with pytest.raises(ParseError, match="bounds nothing"):
            parse_diplotype("*1x≥N/*4")

    def test_bound_inside_a_tandem(self) -> None:
        dip = parse_diplotype("*2x≥3/*36x2+*10x2")
        assert dip is not None
        assert str(dip) == "*2x≥3/*36x2+*10x2"
        assert dip.minimum_copies == 7


class TestTandems:
    def test_gene_conversion_tandem(self) -> None:
        hap = parse_haplotype("*36+*10")
        assert hap.is_tandem
        assert len(hap.units) == 2
        assert str(hap) == "*36+*10"

    def test_tandem_unit_order_is_preserved(self) -> None:
        # The arrangement is part of the call, so *36+*10 and *10+*36
        # are not the same haplotype.
        assert parse_haplotype("*36+*10") != parse_haplotype("*10+*36")

    def test_tandem_within_a_diplotype(self) -> None:
        dip = parse_diplotype("*36+*10/*2")
        assert dip is not None
        assert str(dip) == "*2/*36+*10"


class TestTolerance:
    def test_gene_prefix_is_stripped(self) -> None:
        assert parse_diplotype("CYP2D6*1/CYP2D6*4") == parse_diplotype("*1/*4")

    def test_pipe_separator(self) -> None:
        assert parse_diplotype("*1|*4") == parse_diplotype("*1/*4")

    def test_bare_haplotype_reads_as_homozygous(self) -> None:
        assert parse_diplotype("*4") == parse_diplotype("*4/*4")

    def test_trailing_annotation_is_dropped(self) -> None:
        assert parse_diplotype("*1/*4; low confidence") == parse_diplotype("*1/*4")

    def test_surrounding_brackets(self) -> None:
        assert parse_diplotype("[*1/*4]") == parse_diplotype("*1/*4")

    def test_whitespace(self) -> None:
        assert parse_diplotype("  *1 / *4 ") == parse_diplotype("*1/*4")


class TestRejection:
    @pytest.mark.parametrize(
        "text",
        ["*1/*2/*3", "*/*2", "*1/", "1/2/3/4", "*-1/*2", "*1.x/*2"],
    )
    def test_malformed(self, text: str) -> None:
        with pytest.raises(ParseError):
            parse_diplotype(text)

    def test_three_haplotypes_names_the_count(self) -> None:
        with pytest.raises(ParseError, match="got 3"):
            parse_diplotype("*1/*2/*3")


class TestAllele:
    def test_equality_ignores_nothing(self) -> None:
        assert Allele("2") == Allele("2")
        assert Allele("2") != Allele("2", suballele="001")
        assert Allele("2") != Allele("2", copies=2)

    def test_hashable(self) -> None:
        assert len({Allele("2"), Allele("2"), Allele("3")}) == 2

    def test_str_round_trips_through_the_parser(self) -> None:
        for text in ("*1", "*2.001", "*3A", "*1x2", "*1xN"):
            allele = parse_haplotype(text).units[0]
            assert str(allele) == text
