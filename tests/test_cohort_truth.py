from __future__ import annotations

import json
from pathlib import Path

import pytest

from diplobench.cohort import Cohort, CohortError
from diplobench.truth import Provenance, TruthSet, TruthSetError, file_checksum


class TestCohort:
    def test_reads_a_panel_with_a_header(self, panel_path: Path) -> None:
        cohort = Cohort.from_panel(panel_path)
        assert len(cohort) == 8
        assert cohort.get("NA18861").super_population == "AFR"
        assert cohort.get("NA18861").population == "YRI"

    def test_reads_a_panel_without_a_header(self, tmp_path: Path) -> None:
        path = tmp_path / "noheader.panel"
        path.write_text("NA1 YRI AFR male\nNA2 CEU EUR female\n", encoding="utf-8")
        cohort = Cohort.from_panel(path)
        assert len(cohort) == 2
        assert cohort.get("NA1").population == "YRI"

    def test_stratum_keys(self, panel_path: Path) -> None:
        cohort = Cohort.from_panel(panel_path)
        assert cohort.stratum_key("super_population")["NA18861"] == "AFR"
        assert cohort.stratum_key("population")["NA18861"] == "YRI"
        assert cohort.stratum_key("superpop")["NA18861"] == "AFR"

    def test_counts(self, panel_path: Path) -> None:
        cohort = Cohort.from_panel(panel_path)
        assert cohort.counts("super_population") == {"AFR": 4, "EAS": 2, "EUR": 2}

    def test_unknown_stratification_level(self, panel_path: Path) -> None:
        cohort = Cohort.from_panel(panel_path)
        with pytest.raises(CohortError, match="unknown stratification level"):
            cohort.stratum_key("eye_colour")

    def test_duplicate_samples_are_rejected(self, tmp_path: Path) -> None:
        path = tmp_path / "dup.panel"
        path.write_text("NA1 YRI AFR male\nNA1 CEU EUR female\n", encoding="utf-8")
        with pytest.raises(CohortError, match="duplicate sample"):
            Cohort.from_panel(path)

    def test_short_line_is_rejected_with_its_line_number(self, tmp_path: Path) -> None:
        path = tmp_path / "short.panel"
        path.write_text("NA1 YRI AFR male\nNA2\n", encoding="utf-8")
        with pytest.raises(CohortError, match=":2"):
            Cohort.from_panel(path)

    def test_csv_panel(self, tmp_path: Path) -> None:
        path = tmp_path / "panel.csv"
        path.write_text("sample,pop,super_pop,sex\nNA1,YRI,AFR,male\n", encoding="utf-8")
        cohort = Cohort.from_table(path)
        assert cohort.get("NA1").super_population == "AFR"

    def test_restriction(self, panel_path: Path) -> None:
        cohort = Cohort.from_panel(panel_path)
        subset = cohort.restricted_to({"NA18861", "NA12878"})
        assert len(subset) == 2
        assert "NA19239" not in subset

    def test_empty_panel(self, tmp_path: Path) -> None:
        path = tmp_path / "empty.panel"
        path.write_text("", encoding="utf-8")
        with pytest.raises(CohortError, match="empty"):
            Cohort.from_panel(path)


class TestTruthSet:
    def test_loads_the_fixture(self, truth_path: Path) -> None:
        truth = TruthSet.from_json(truth_path)
        assert len(truth.samples) == 8
        assert truth.get("NA12878", "CYP2C19") == "*1/*17"
        assert set(truth.genes) == {"CYP2C19", "CYP2D6", "TPMT"}

    def test_provenance_is_carried(self, truth_path: Path) -> None:
        truth = TruthSet.from_json(truth_path)
        assert "GeT-RM" in truth.provenance.source
        assert truth.provenance.retrieved == "2026-12-30"
        assert truth.provenance.limitations

    def test_checksum_is_computed_when_absent(self, truth_path: Path) -> None:
        # A path is not an identity. The file that produced a figure has
        # to be identifiable later.
        truth = TruthSet.from_json(truth_path)
        assert truth.provenance.checksum
        assert truth.provenance.checksum.startswith("sha256:")
        assert truth.provenance.checksum == file_checksum(truth_path)

    def test_provenance_is_mandatory(self, tmp_path: Path) -> None:
        path = tmp_path / "noprov.json"
        path.write_text('{"calls": {"NA1": {"CYP2D6": "*1/*4"}}}', encoding="utf-8")
        with pytest.raises(TruthSetError, match="provenance"):
            TruthSet.from_json(path)

    def test_incomplete_provenance_names_the_missing_fields(self, tmp_path: Path) -> None:
        path = tmp_path / "partial.json"
        path.write_text(
            json.dumps(
                {
                    "provenance": {"source": "somewhere"},
                    "calls": {"NA1": {"CYP2D6": "*1/*4"}},
                }
            ),
            encoding="utf-8",
        )
        with pytest.raises(TruthSetError, match="version"):
            TruthSet.from_json(path)

    def test_unparseable_consensus_fails_at_load_not_mid_run(
        self, tmp_path: Path
    ) -> None:
        # Validation is eager so a broken truth set fails before the
        # expensive work rather than part-way through it.
        path = tmp_path / "bad.json"
        path.write_text(
            json.dumps(
                {
                    "provenance": {
                        "source": "s",
                        "version": "1",
                        "retrieved": "2026-12-30",
                    },
                    "calls": {"NA1": {"CYP2D6": "gibberish"}},
                }
            ),
            encoding="utf-8",
        )
        with pytest.raises(TruthSetError, match="unparseable"):
            TruthSet.from_json(path)

    def test_coverage_excludes_no_calls(self, tmp_path: Path) -> None:
        path = tmp_path / "partial_coverage.json"
        path.write_text(
            json.dumps(
                {
                    "provenance": {
                        "source": "s",
                        "version": "1",
                        "retrieved": "2026-12-30",
                    },
                    "calls": {
                        "NA1": {"CYP2D6": "*1/*4", "TPMT": "*1/*1"},
                        "NA2": {"CYP2D6": "no call", "TPMT": "*1/*1"},
                    },
                }
            ),
            encoding="utf-8",
        )
        truth = TruthSet.from_json(path)
        assert truth.coverage() == {"CYP2D6": 1, "TPMT": 2}

    def test_pairs_can_be_filtered_by_gene(self, truth_path: Path) -> None:
        truth = TruthSet.from_json(truth_path)
        pairs = list(truth.pairs(gene="CYP2D6"))
        assert len(pairs) == 8
        assert all(gene == "CYP2D6" for _, gene, _ in pairs)

    def test_malformed_json(self, tmp_path: Path) -> None:
        path = tmp_path / "broken.json"
        path.write_text("{", encoding="utf-8")
        with pytest.raises(TruthSetError, match="not valid JSON"):
            TruthSet.from_json(path)

    def test_from_table(self, table_calls_path: Path) -> None:
        provenance = Provenance(source="test", version="1", retrieved="2026-12-30")
        truth = TruthSet.from_table(table_calls_path, provenance)
        assert truth.get("NA12878", "CYP2C19") == "*1/*17"


class TestChecksum:
    def test_stable_for_identical_content(self, tmp_path: Path) -> None:
        a, b = tmp_path / "a", tmp_path / "b"
        a.write_bytes(b"identical")
        b.write_bytes(b"identical")
        assert file_checksum(a) == file_checksum(b)

    def test_changes_with_content(self, tmp_path: Path) -> None:
        path = tmp_path / "x"
        path.write_bytes(b"one")
        first = file_checksum(path)
        path.write_bytes(b"two")
        assert file_checksum(path) != first
