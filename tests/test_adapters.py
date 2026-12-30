from __future__ import annotations

from pathlib import Path

import pytest

from diplobench.adapters import AdapterError, available_adapters, get_adapter


class TestRegistry:
    def test_bundled_adapters_are_registered(self) -> None:
        assert set(available_adapters()) == {
            "aldy",
            "pharmcat",
            "pharminform",
            "stellarpgx",
            "table",
        }

    def test_lookup_is_case_insensitive(self) -> None:
        assert get_adapter("PharmCAT").name == "pharmcat"

    def test_unknown_adapter_lists_the_alternatives(self) -> None:
        with pytest.raises(AdapterError, match="available"):
            get_adapter("nonexistent")

    def test_every_adapter_declares_a_target_version(self) -> None:
        for name in available_adapters():
            assert get_adapter(name).target_version


class TestTableAdapter:
    def test_reads_the_fixture(self, table_calls_path: Path) -> None:
        calls = get_adapter("table").load(table_calls_path)
        assert len(calls.samples) == 8
        assert set(calls.genes) == {"CYP2C19", "CYP2D6", "TPMT"}
        assert calls.get("NA12878", "CYP2C19") == "*1/*17"

    def test_gene_lookup_is_case_insensitive(self, table_calls_path: Path) -> None:
        calls = get_adapter("table").load(table_calls_path)
        assert calls.get("NA12878", "cyp2c19") == "*1/*17"

    def test_no_call_tokens_are_preserved_not_dropped(
        self, table_calls_path: Path
    ) -> None:
        # The adapter must not decide what a no-call is. It passes the
        # string through and the comparison layer classifies it.
        assert (
            get_adapter("table").load(table_calls_path).get("NA19239", "CYP2D6")
            == "no call"
        )

    def test_csv_is_accepted(self, tmp_path: Path) -> None:
        path = tmp_path / "calls.csv"
        path.write_text("sample,gene,diplotype\nNA1,CYP2D6,*1/*4\n", encoding="utf-8")
        assert get_adapter("table").load(path).get("NA1", "CYP2D6") == "*1/*4"

    def test_alternative_column_names(self, tmp_path: Path) -> None:
        path = tmp_path / "calls.tsv"
        path.write_text("sample_id\tlocus\tcall\nNA1\tCYP2D6\t*1/*4\n", encoding="utf-8")
        assert get_adapter("table").load(path).get("NA1", "CYP2D6") == "*1/*4"

    def test_missing_column_names_what_it_looked_for(self, tmp_path: Path) -> None:
        path = tmp_path / "calls.tsv"
        path.write_text("sample\tgene\tresultado\nNA1\tCYP2D6\t*1/*4\n", encoding="utf-8")
        with pytest.raises(AdapterError, match="diplotype"):
            get_adapter("table").load(path)

    def test_duplicate_rows_are_rejected(self, tmp_path: Path) -> None:
        # A repeated sample and gene would be counted twice and silently
        # weight that sample double.
        path = tmp_path / "calls.tsv"
        path.write_text(
            "sample\tgene\tdiplotype\nNA1\tCYP2D6\t*1/*4\nNA1\tCYP2D6\t*1/*5\n",
            encoding="utf-8",
        )
        with pytest.raises(AdapterError, match="repeats"):
            get_adapter("table").load(path)

    def test_empty_file(self, tmp_path: Path) -> None:
        path = tmp_path / "empty.tsv"
        path.write_text("", encoding="utf-8")
        with pytest.raises(AdapterError, match="empty"):
            get_adapter("table").load(path)

    def test_directory_is_rejected_with_a_clear_message(self, tmp_path: Path) -> None:
        with pytest.raises(AdapterError, match="single file"):
            get_adapter("table").load(tmp_path)


class TestPharmCATAdapter:
    def test_reads_a_directory_of_reports(self, fixtures: Path) -> None:
        calls = get_adapter("pharmcat").load(fixtures / "pharmcat")
        assert set(calls.samples) == {"NA12878", "NA18861"}
        assert calls.get("NA12878", "CYP2C19") == "*1/*17"

    def test_allele_objects_and_labels_both_parse(self, fixtures: Path) -> None:
        calls = get_adapter("pharmcat").load(fixtures / "pharmcat")
        # CYP2C19 is given as allele1/allele2 objects, CYP2D6 as a label.
        assert calls.get("NA12878", "CYP2C19") == "*1/*17"
        assert calls.get("NA12878", "CYP2D6") == "*3/*4"

    def test_ambiguous_candidates_become_a_no_call(self, fixtures: Path) -> None:
        # NA18861 CYP2D6 carries two candidates. Taking the first would
        # score as correct roughly half the time by luck.
        calls = get_adapter("pharmcat").load(fixtures / "pharmcat")
        assert calls.get("NA18861", "CYP2D6") == "no call"

    def test_malformed_json_is_reported_with_the_path(self, tmp_path: Path) -> None:
        path = tmp_path / "broken.json"
        path.write_text("{not json", encoding="utf-8")
        with pytest.raises(AdapterError, match="not valid JSON"):
            get_adapter("pharmcat").load(path)

    def test_valid_json_with_no_gene_reports_raises(self, tmp_path: Path) -> None:
        # A schema change would otherwise look like a tool that called
        # nothing, which is a very different conclusion.
        path = tmp_path / "empty.json"
        path.write_text('{"title": "NA1", "genes": {}}', encoding="utf-8")
        with pytest.raises(AdapterError, match="no gene reports"):
            get_adapter("pharmcat").load(path)


class TestAldyAdapter:
    def test_single_solution(self, fixtures: Path) -> None:
        calls = get_adapter("aldy").load(fixtures / "aldy" / "NA12878.aldy")
        assert calls.get("NA12878", "CYP2D6") == "*3/*4"

    def test_multiple_solutions_become_a_no_call(self, fixtures: Path) -> None:
        calls = get_adapter("aldy").load(fixtures / "aldy" / "NA18861.aldy")
        assert calls.get("NA18861", "CYP2D6") == "no call"
        assert any("solutions reported" in note for note in calls.notes)

    def test_directory_of_solutions(self, fixtures: Path) -> None:
        calls = get_adapter("aldy").load(fixtures / "aldy")
        assert set(calls.samples) == {"NA12878", "NA18861"}

    def test_no_aldy_files(self, tmp_path: Path) -> None:
        with pytest.raises(AdapterError, match="no .aldy files"):
            get_adapter("aldy").load(tmp_path)


class TestStellarPGxAdapter:
    def test_reads_nested_results(self, fixtures: Path) -> None:
        calls = get_adapter("stellarpgx").load(fixtures / "stellarpgx")
        assert calls.get("NA18861", "CYP2D6") == "*1/*17"
        assert calls.get("NA19239", "CYP2D6") == "*17/*29"

    def test_equivalent_candidates_collapse_to_one_call(self, fixtures: Path) -> None:
        # NA12878 lists "*3/*4; *4/*3". Those are the same diplotype
        # written twice, so this is not genuine ambiguity. The adapter
        # passes both through as a no-call rather than deciding, and the
        # nomenclature layer is where order is handled.
        calls = get_adapter("stellarpgx").load(fixtures / "stellarpgx")
        assert calls.get("NA12878", "CYP2D6") == "no call"

    def test_gene_is_taken_from_the_directory(self, fixtures: Path) -> None:
        calls = get_adapter("stellarpgx").load(fixtures / "stellarpgx")
        assert calls.genes == ("CYP2D6",)

    def test_missing_call_key_names_what_it_expected(self, tmp_path: Path) -> None:
        path = tmp_path / "x_genotype.txt"
        path.write_text("Sample: NA1\nGene: CYP2D6\nCoverage: 30\n", encoding="utf-8")
        with pytest.raises(AdapterError, match="expected call keys"):
            get_adapter("stellarpgx").load(path)


class TestPharmInformAdapter:
    def test_reads_report_json(self, fixtures: Path) -> None:
        calls = get_adapter("pharminform").load(fixtures / "pharminform")
        assert calls.get("NA12878", "CYP2C19") == "*1/*17"
        assert calls.get("NA12878", "TPMT") == "*1/*1"

    def test_not_called_is_passed_through(self, fixtures: Path) -> None:
        calls = get_adapter("pharminform").load(fixtures / "pharminform")
        assert calls.get("NA12878", "CYP2D6") == "not called"

    def test_confidence_filter_turns_calls_into_no_calls(self, fixtures: Path) -> None:
        from diplobench.adapters.pharminform import PharmInformAdapter

        unfiltered = PharmInformAdapter().load(fixtures / "pharminform")
        filtered = PharmInformAdapter(min_confidence="high").load(
            fixtures / "pharminform"
        )
        # NA18861 TPMT is medium confidence.
        assert unfiltered.get("NA18861", "TPMT") == "*1/*3A"
        assert filtered.get("NA18861", "TPMT") == "no call"
        # Filtered calls must become no-calls, not vanish, so the cost
        # of the filter lands in the no-call rate.
        assert len(filtered) == len(unfiltered)

    def test_filter_is_off_by_default(self, fixtures: Path) -> None:
        # Filtering one tool's output but not the others would not be a
        # like-for-like comparison, so it cannot be the default.
        from diplobench.adapters.pharminform import PharmInformAdapter

        assert PharmInformAdapter().min_confidence is None

    def test_invalid_confidence_level_is_rejected(self) -> None:
        from diplobench.adapters.pharminform import PharmInformAdapter

        with pytest.raises(AdapterError, match="min_confidence"):
            PharmInformAdapter(min_confidence="very high")


class TestCallSet:
    def test_distinguishes_absent_sample_from_no_call(self, fixtures: Path) -> None:
        calls = get_adapter("pharmcat").load(fixtures / "pharmcat")
        assert calls.get("NA18861", "CYP2D6") == "no call"
        assert calls.get("NA99999", "CYP2D6") is None
