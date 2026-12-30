from __future__ import annotations

import json
from pathlib import Path

import pytest

from diplobench.nomenclature import parse_diplotype
from diplobench.phenotype import (
    INDETERMINATE,
    PhenotypeTable,
    PhenotypeUnavailable,
    load_default_table,
)


@pytest.fixture(scope="module")
def table() -> PhenotypeTable:
    return load_default_table()


def _pheno(table: PhenotypeTable, gene: str, diplotype: str) -> str:
    parsed = parse_diplotype(diplotype, gene=gene)
    assert parsed is not None
    return table.phenotype(gene, parsed)


class TestConformsToCPIC:
    """The table must reproduce CPIC's own published answers.

    CPIC enumerates every diplotype for these genes and states the
    phenotype for each. The bundled table is a compact form of that, so
    the only question that matters is whether it gives the same answers.
    The fixture samples CPIC's enumeration, weighted towards the cases
    most likely to be wrong.
    """

    @pytest.fixture(scope="class")
    def pairs(self, fixtures: Path) -> list[dict[str, str]]:
        payload = json.loads(
            (fixtures / "cpic_diplotype_phenotypes.json").read_text(encoding="utf-8")
        )
        pairs: list[dict[str, str]] = payload["pairs"]
        assert len(pairs) > 1000
        return pairs

    def test_every_pair_matches(
        self, table: PhenotypeTable, pairs: list[dict[str, str]]
    ) -> None:
        mismatches = []
        unsupported = []
        for pair in pairs:
            parsed = parse_diplotype(pair["diplotype"], gene=pair["gene"])
            assert parsed is not None, pair
            try:
                got = table.phenotype(pair["gene"], parsed)
            except PhenotypeUnavailable as exc:
                unsupported.append((pair["gene"], pair["diplotype"], str(exc)))
                continue
            if got != pair["phenotype"]:
                mismatches.append(
                    (pair["gene"], pair["diplotype"], pair["phenotype"], got)
                )

        assert not mismatches, f"{len(mismatches)} disagree with CPIC: {mismatches[:5]}"
        assert (
            not unsupported
        ), f"{len(unsupported)} could not be assigned: {unsupported[:5]}"

    def test_the_fixture_covers_the_hard_cases(self, pairs: list[dict[str, str]]) -> None:
        # If the fixture stopped covering these, the test above would
        # keep passing while testing much less.
        assert any("+" in p["diplotype"] for p in pairs), "no tandems"
        assert any("x" in p["diplotype"] for p in pairs), "no copy number"
        assert any("x≥" in p["diplotype"] for p in pairs), "no lower-bounded copies"
        assert any(p["phenotype"] == INDETERMINATE for p in pairs)
        assert any(p["phenotype"].startswith("Likely") for p in pairs)
        assert len({p["gene"] for p in pairs}) == 10


class TestBundledTable:
    def test_declares_its_provenance(self, table: PhenotypeTable) -> None:
        assert "CPIC" in table.source
        assert table.version
        assert table.retrieved
        assert table.coverage_note

    def test_covers_the_star_named_genes(self, table: PhenotypeTable) -> None:
        assert set(table.genes) == {
            "CYP2B6",
            "CYP2C19",
            "CYP2C9",
            "CYP2D6",
            "CYP3A5",
            "NAT2",
            "NUDT15",
            "SLCO1B1",
            "TPMT",
            "UGT1A1",
        }

    def test_records_why_genes_were_excluded(self, table: PhenotypeTable) -> None:
        # DPYD and ABCG2 are CPIC genes a reader would expect to find.
        # Their absence needs a reason attached, or it reads as a gap.
        assert "DPYD" in (table.coverage_note or "")
        assert not table.supports("DPYD")


class TestActivityScoreModel:
    @pytest.mark.parametrize(
        ("diplotype", "expected"),
        [
            ("*1/*1", "Normal Metabolizer"),
            ("*1/*2", "Normal Metabolizer"),
            ("*4/*4", "Poor Metabolizer"),
            ("*3/*4", "Poor Metabolizer"),
            ("*5/*5", "Poor Metabolizer"),
            ("*1/*4", "Intermediate Metabolizer"),
            ("*10/*10", "Intermediate Metabolizer"),
            ("*4/*41", "Intermediate Metabolizer"),
            ("*1/*10", "Normal Metabolizer"),
        ],
    )
    def test_cyp2d6(self, table: PhenotypeTable, diplotype: str, expected: str) -> None:
        assert _pheno(table, "CYP2D6", diplotype) == expected

    def test_duplication_raises_the_score(self, table: PhenotypeTable) -> None:
        assert _pheno(table, "CYP2D6", "*1/*1") == "Normal Metabolizer"
        assert _pheno(table, "CYP2D6", "*1x2/*1") == "Ultrarapid Metabolizer"

    def test_duplication_of_a_null_allele_does_not(self, table: PhenotypeTable) -> None:
        assert _pheno(table, "CYP2D6", "*4x2/*4") == "Poor Metabolizer"

    def test_activity_score_is_available_for_reporting(
        self, table: PhenotypeTable
    ) -> None:
        parsed = parse_diplotype("*1/*10", gene="CYP2D6")
        assert table.activity_score("CYP2D6", parsed) == pytest.approx(1.25)

    def test_unresolved_copy_number_refuses_to_score(self, table: PhenotypeTable) -> None:
        parsed = parse_diplotype("*1xN/*4", gene="CYP2D6")
        with pytest.raises(PhenotypeUnavailable, match="unresolved"):
            table.phenotype("CYP2D6", parsed)


class TestLowerBoundedCopyNumber:
    """``*1x≥3`` states at least three copies, not exactly three."""

    def test_settled_when_more_copies_cannot_change_the_band(
        self, table: PhenotypeTable
    ) -> None:
        # Three or more copies of a normal-function allele is already in
        # the top, open-ended band. More copies keep it there, so the
        # phenotype is settled even though the count is not.
        assert _pheno(table, "CYP2D6", "*1x≥3/*4") == "Ultrarapid Metabolizer"
        assert _pheno(table, "CYP2D6", "*1x≥3/*1x≥3") == "Ultrarapid Metabolizer"

    def test_settled_when_the_bounded_allele_has_no_activity(
        self, table: PhenotypeTable
    ) -> None:
        # No number of copies of a no-function allele changes the score,
        # so the bound costs nothing and the score is exact.
        assert _pheno(table, "CYP2D6", "*4x≥3/*4") == "Poor Metabolizer"
        assert _pheno(table, "CYP2D6", "*4x≥3/*1") == "Intermediate Metabolizer"

    def test_unsettled_when_more_copies_would_cross_a_band(
        self, table: PhenotypeTable
    ) -> None:
        # *10 is decreased function at 0.25. Three copies gives 0.75 and
        # five gives 1.25, which are different phenotypes, so "at least
        # three" does not settle it.
        parsed = parse_diplotype("*10x≥3/*5", gene="CYP2D6")
        with pytest.raises(PhenotypeUnavailable, match="at least"):
            table.phenotype("CYP2D6", parsed)

    def test_at_least_one_is_not_a_bound(self, table: PhenotypeTable) -> None:
        assert _pheno(table, "CYP2D6", "*1x≥1/*4") == _pheno(table, "CYP2D6", "*1/*4")


class TestNamedTandemAlleles:
    """A tandem can be one named allele rather than two to combine."""

    def test_ugt1a1_tandem_is_a_named_allele(self, table: PhenotypeTable) -> None:
        # *80+*28 is a single CPIC allele with decreased function. Read
        # as two alleles it would have no category rule at all.
        assert _pheno(table, "UGT1A1", "*1/*80+*28") == "Intermediate Metabolizer"
        assert _pheno(table, "UGT1A1", "*80+*28/*80+*28") == "Poor Metabolizer"

    def test_cyp2d6_tandem_uses_its_stated_activity(self, table: PhenotypeTable) -> None:
        # CPIC states an activity of 0.25 for the whole arrangement.
        parsed = parse_diplotype("*36+*10/*1", gene="CYP2D6")
        assert table.activity_score("CYP2D6", parsed) == pytest.approx(1.25)
        assert _pheno(table, "CYP2D6", "*36+*10/*1") == "Normal Metabolizer"

    def test_unnamed_tandem_has_no_category_rule(self, table: PhenotypeTable) -> None:
        parsed = parse_diplotype("*6+*27/*1", gene="UGT1A1")
        with pytest.raises(PhenotypeUnavailable, match="tandem"):
            table.phenotype("UGT1A1", parsed)


class TestFunctionCategoryModel:
    @pytest.mark.parametrize(
        ("diplotype", "expected"),
        [
            ("*1/*1", "Normal Metabolizer"),
            ("*1/*2", "Intermediate Metabolizer"),
            ("*2/*2", "Poor Metabolizer"),
            ("*2/*3", "Poor Metabolizer"),
            ("*1/*17", "Rapid Metabolizer"),
            ("*17/*17", "Ultrarapid Metabolizer"),
            ("*2/*17", "Intermediate Metabolizer"),
        ],
    )
    def test_cyp2c19(self, table: PhenotypeTable, diplotype: str, expected: str) -> None:
        assert _pheno(table, "CYP2C19", diplotype) == expected

    def test_increased_plus_no_function_is_intermediate_not_normal(
        self, table: PhenotypeTable
    ) -> None:
        # The intuitive answer is that they cancel out to normal. CPIC
        # says intermediate.
        assert _pheno(table, "CYP2C19", "*2/*17") == "Intermediate Metabolizer"

    def test_legacy_letter_suballele_resolves(self, table: PhenotypeTable) -> None:
        assert _pheno(table, "TPMT", "*1/*3A") == "Intermediate Metabolizer"
        assert _pheno(table, "TPMT", "*3A/*3A") == "Poor Metabolizer"


class TestIndeterminate:
    """An allele with no established function gives a result, not an error."""

    def test_indeterminate_for_an_activity_score_gene(
        self, table: PhenotypeTable
    ) -> None:
        # CPIC lists *102 but assigns it no activity value, one of 111
        # such CYP2D6 alleles. The answer is Indeterminate, which is a
        # result. Raising instead would move thousands of real calls
        # into the unsupported bucket.
        assert _pheno(table, "CYP2D6", "*1/*102") == INDETERMINATE
        assert _pheno(table, "CYP2D6", "*102/*102") == INDETERMINATE
        # And *100 does have a value, so it is not Indeterminate.
        assert _pheno(table, "CYP2D6", "*1/*100") == "Intermediate Metabolizer"

    def test_uncertain_function_is_indeterminate_for_a_category_gene(
        self, table: PhenotypeTable
    ) -> None:
        # CYP2C19 *12 has uncertain function, and CPIC pairs any
        # uncertain allele to Indeterminate rather than guessing.
        assert _pheno(table, "CYP2C19", "*1/*12") == INDETERMINATE

    def test_an_allele_absent_from_the_table_still_raises(
        self, table: PhenotypeTable
    ) -> None:
        # The distinction that matters: CPIC knows *100 and declines to
        # assign it a function, but has never heard of *4321. The first
        # is an answer, the second is a gap.
        parsed = parse_diplotype("*1/*4321", gene="CYP2D6")
        with pytest.raises(PhenotypeUnavailable, match="4321"):
            table.phenotype("CYP2D6", parsed)


class TestSuballeleFallback:
    def test_numeric_suballele_falls_back_to_core(self, table: PhenotypeTable) -> None:
        assert _pheno(table, "CYP2C19", "*1/*2.002") == _pheno(table, "CYP2C19", "*1/*2")


class TestFailureModes:
    def test_unknown_gene(self, table: PhenotypeTable) -> None:
        parsed = parse_diplotype("*1/*2", gene="GSTM1")
        with pytest.raises(PhenotypeUnavailable, match="no phenotype model"):
            table.phenotype("GSTM1", parsed)

    def test_supports_reports_coverage_without_raising(
        self, table: PhenotypeTable
    ) -> None:
        assert table.supports("CYP2D6")
        assert table.supports("cyp2d6")
        assert not table.supports("GSTM1")

    def test_custom_table_loads(self, tmp_path: Path) -> None:
        payload = """
        {
          "source": "test", "version": "1", "retrieved": "2026-12-30",
          "genes": {
            "XYZ1": {
              "model": "function_category",
              "alleles": {"*1": "Normal function", "*2": "No function"},
              "category_rules": {
                "Normal function|Normal function": "Normal",
                "No function|Normal function": "Intermediate",
                "No function|No function": "Poor"
              }
            }
          }
        }
        """
        path = tmp_path / "custom.json"
        path.write_text(payload, encoding="utf-8")
        custom = PhenotypeTable.from_path(path)
        assert custom.genes == ("XYZ1",)
        assert _pheno(custom, "XYZ1", "*1/*2") == "Intermediate"

    def test_unknown_model_name_is_reported(self, tmp_path: Path) -> None:
        path = tmp_path / "bad.json"
        path.write_text(
            '{"source":"t","version":"1","retrieved":"x",'
            '"genes":{"XYZ1":{"model":"magic","alleles":{"*1":1}}}}',
            encoding="utf-8",
        )
        bad = PhenotypeTable.from_path(path)
        parsed = parse_diplotype("*1/*1", gene="XYZ1")
        with pytest.raises(PhenotypeUnavailable, match="unknown phenotype model"):
            bad.phenotype("XYZ1", parsed)
