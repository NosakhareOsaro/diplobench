"""The bundled GeT-RM truth set.

These check the shipped file rather than the generator. A truth set that
stops loading, or that quietly loses its exclusions, would be found here
before it was found by a benchmark run reporting a smaller denominator
without saying why.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from diplobench.nomenclature import parse_diplotype
from diplobench.truth import TruthSet

TRUTH_PATH = Path(__file__).resolve().parent.parent / "data" / "truth" / "getrm_v4.json"

pytestmark = pytest.mark.skipif(
    not TRUTH_PATH.exists(), reason="bundled GeT-RM truth set is not present"
)


@pytest.fixture(scope="module")
def payload() -> dict:
    with open(TRUTH_PATH, encoding="utf-8") as handle:
        return json.load(handle)


@pytest.fixture(scope="module")
def truth() -> TruthSet:
    return TruthSet.from_json(TRUTH_PATH)


class TestLoads:
    def test_loads_through_the_real_loader(self, truth: TruthSet) -> None:
        assert len(truth) > 1000
        assert len(truth.samples) > 250

    def test_every_consensus_call_parses(self, truth: TruthSet) -> None:
        # from_json already enforces this; asserting it here means a
        # change to the loader cannot quietly stop enforcing it.
        assert truth.validate() == []

    def test_covers_the_expected_genes(self, truth: TruthSet) -> None:
        assert set(truth.genes) == {
            "CYP2C19",
            "CYP2C9",
            "CYP2D6",
            "NUDT15",
            "TPMT",
            "UGT1A1",
        }

    def test_dpyd_is_absent(self, truth: TruthSet) -> None:
        # CPIC no longer names DPYD alleles with star nomenclature, and
        # the source gives them as HGVS changes. Including them would
        # put unparseable strings into the comparison.
        assert "DPYD" not in truth.genes


class TestProvenance:
    def test_required_fields_are_present(self, truth: TruthSet) -> None:
        p = truth.provenance
        assert p.source and p.version == "V4" and p.retrieved
        assert p.checksum is not None

    def test_states_that_it_is_not_a_gold_standard(self, truth: TruthSet) -> None:
        joined = " ".join(truth.provenance.limitations).lower()
        assert "not automatically wrong" in joined

    def test_states_the_transcription_risk(self, truth: TruthSet) -> None:
        # The consensus was transcribed from published PDF and HTML
        # rather than parsed from a machine-readable release. A reader
        # of a figure built on it has to be told that.
        joined = " ".join(truth.provenance.limitations).lower()
        assert "transcription error is possible" in joined

    def test_source_files_are_checksummed(self, payload: dict) -> None:
        files = payload["provenance"]["source_files"]
        assert len(files) == 3
        assert all(len(meta["sha256"]) == 64 for meta in files.values())

    def test_coverage_note_matches_the_calls_in_the_file(self, payload: dict) -> None:
        # The note is what a report prints. It is generated from the
        # resolved calls, not from the inputs, because the same sample
        # and gene can appear in two sources.
        total = sum(len(genes) for genes in payload["calls"].values())
        note = payload["provenance"]["coverage_note"]
        assert f"{len(payload['calls'])} samples" in note
        assert f"{total} consensus calls" in note


class TestExclusions:
    def test_ambiguous_entries_were_excluded_not_resolved(self, payload: dict) -> None:
        reasons = payload["excluded_entries"]["by_reason"]
        assert reasons["alternative diplotype in parentheses, ambiguous"] > 0
        assert payload["excluded_entries"]["total"] > 0

    def test_every_exclusion_records_its_source_value_and_reason(
        self, payload: dict
    ) -> None:
        entries = payload["excluded_entries"]["entries"]
        assert len(entries) == payload["excluded_entries"]["total"]
        assert all(e["source_value"] and e["reason"] for e in entries)

    def test_no_excluded_entry_is_also_a_call(self, payload: dict) -> None:
        # An entry cannot be both dropped and used. If it were, the
        # exclusion counts would overstate what was discarded.
        for entry in payload["excluded_entries"]["entries"]:
            held = payload["calls"].get(entry["sample"], {}).get(entry["gene"])
            if held is None:
                continue
            # The pair may legitimately be present from the other
            # source; what must not happen is the excluded string
            # itself being what was kept.
            assert held != entry["source_value"]


class TestNotation:
    def test_bracketed_tandems_were_rewritten(self, payload: dict) -> None:
        rules = payload["notation_rules_applied"]
        assert any("bracketed tandem unwrapped" in rule for rule in rules)

    def test_no_call_retains_source_bracket_notation(self, payload: dict) -> None:
        for genes in payload["calls"].values():
            for diplotype in genes.values():
                assert "(" not in diplotype and ")" not in diplotype

    def test_rewritten_tandems_still_parse_as_tandems(self, payload: dict) -> None:
        tandems = [
            d for genes in payload["calls"].values() for d in genes.values() if "+" in d
        ]
        assert tandems, "expected at least one tandem in the set"
        for diplotype in tandems:
            parsed = parse_diplotype(diplotype)
            assert any(len(h.units) > 1 for h in parsed.haplotypes)


class TestSourcePrecedence:
    def test_overrides_are_recorded_with_both_values(self, payload: dict) -> None:
        for override in payload["source_overrides"]:
            assert override["kept"] != override["discarded"]
            assert override["kept_source"] != override["discarded_source"]
            held = payload["calls"][override["sample"]][override["gene"]]
            assert held == override["kept"]
