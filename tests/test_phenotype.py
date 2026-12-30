from __future__ import annotations

import pytest

from diplobench.nomenclature import parse_diplotype
from diplobench.phenotype import PhenotypeTable, PhenotypeUnavailable, load_default_table


@pytest.fixture(scope="module")
def table() -> PhenotypeTable:
    return load_default_table()


def _pheno(table: PhenotypeTable, gene: str, diplotype: str) -> str:
    parsed = parse_diplotype(diplotype, gene=gene)
    assert parsed is not None
    return table.phenotype(gene, parsed)


class TestBundledTable:
    def test_declares_its_provenance(self, table: PhenotypeTable) -> None:
        assert table.source
        assert table.version
        assert table.retrieved
        assert table.coverage_note

    def test_coverage_note_says_it_is_reduced(self, table: PhenotypeTable) -> None:
        # The table ships deliberately incomplete. If that warning is
        # ever dropped, someone will report figures from it.
        assert "reduced" in table.coverage_note.lower()

    def test_covers_the_expected_genes(self, table: PhenotypeTable) -> None:
        assert set(table.genes) == {
            "CYP2C19",
            "CYP2C9",
            "CYP2D6",
            "DPYD",
            "TPMT",
            "UGT1A1",
        }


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
        ],
    )
    def test_cyp2d6_bands(
        self, table: PhenotypeTable, diplotype: str, expected: str
    ) -> None:
        assert _pheno(table, "CYP2D6", diplotype) == expected

    def test_duplication_raises_the_score(self, table: PhenotypeTable) -> None:
        # The clinical reason copy number matters: two normal-function
        # copies on one chromosome plus one on the other is ultrarapid.
        assert _pheno(table, "CYP2D6", "*1/*1") == "Normal Metabolizer"
        assert _pheno(table, "CYP2D6", "*1x2/*1") == "Ultrarapid Metabolizer"

    def test_duplication_of_a_null_allele_does_not(self, table: PhenotypeTable) -> None:
        assert _pheno(table, "CYP2D6", "*4x2/*4") == "Poor Metabolizer"

    def test_activity_score_is_available_for_reporting(
        self, table: PhenotypeTable
    ) -> None:
        parsed = parse_diplotype("*1/*10", gene="CYP2D6")
        assert table.activity_score("CYP2D6", parsed) == pytest.approx(1.25)

    def test_band_boundary_is_inclusive_as_specified(self, table: PhenotypeTable) -> None:
        # 1.25 is the lower edge of the normal band and must land there,
        # not in intermediate. *1/*10 scores exactly 1.25.
        assert _pheno(table, "CYP2D6", "*1/*10") == "Normal Metabolizer"
        # 1.0 is below it.
        assert _pheno(table, "CYP2D6", "*1/*4") == "Intermediate Metabolizer"

    def test_unresolved_copy_number_refuses_to_score(self, table: PhenotypeTable) -> None:
        parsed = parse_diplotype("*1xN/*4", gene="CYP2D6")
        with pytest.raises(PhenotypeUnavailable, match="unresolved"):
            table.phenotype("CYP2D6", parsed)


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
        # Worth pinning: the intuitive answer is that they cancel out to
        # normal, and CPIC says intermediate.
        assert _pheno(table, "CYP2C19", "*2/*17") == "Intermediate Metabolizer"

    def test_legacy_letter_suballele_resolves(self, table: PhenotypeTable) -> None:
        # TPMT *3A is listed under its own key, not as a suballele of *3.
        assert _pheno(table, "TPMT", "*1/*3A") == "Intermediate Metabolizer"
        assert _pheno(table, "TPMT", "*3A/*3A") == "Poor Metabolizer"

    def test_tandem_haplotype_has_no_category_rule(self, table: PhenotypeTable) -> None:
        parsed = parse_diplotype("*36+*10/*1", gene="CYP2C19")
        with pytest.raises(PhenotypeUnavailable, match="tandem"):
            table.phenotype("CYP2C19", parsed)


class TestSuballeleFallback:
    def test_numeric_suballele_falls_back_to_core(self, table: PhenotypeTable) -> None:
        # PharmVar suballeles share their core allele's function unless
        # stated otherwise, so falling back is correct.
        assert _pheno(table, "CYP2C19", "*1/*2.002") == _pheno(table, "CYP2C19", "*1/*2")


class TestFailureModes:
    def test_unknown_gene(self, table: PhenotypeTable) -> None:
        parsed = parse_diplotype("*1/*2", gene="NUDT15")
        with pytest.raises(PhenotypeUnavailable, match="no phenotype model"):
            table.phenotype("NUDT15", parsed)

    def test_unknown_allele_does_not_default_to_normal(
        self, table: PhenotypeTable
    ) -> None:
        parsed = parse_diplotype("*1/*4321", gene="CYP2D6")
        with pytest.raises(PhenotypeUnavailable, match="4321"):
            table.phenotype("CYP2D6", parsed)

    def test_supports_reports_coverage_without_raising(
        self, table: PhenotypeTable
    ) -> None:
        assert table.supports("CYP2D6")
        assert table.supports("cyp2d6")
        assert not table.supports("SLCO1B1")

    def test_custom_table_loads(self, tmp_path) -> None:
        payload = """
        {
          "source": "test", "version": "1", "retrieved": "2026-12-30",
          "genes": {
            "XYZ1": {
              "model": "function_category",
              "alleles": {"*1": "normal_function", "*2": "no_function"},
              "category_rules": {
                "normal_function|normal_function": "Normal",
                "no_function|normal_function": "Intermediate",
                "no_function|no_function": "Poor"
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

    def test_unknown_model_name_is_reported(self, tmp_path) -> None:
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
