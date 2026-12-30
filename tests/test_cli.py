from __future__ import annotations

import json
from pathlib import Path

import pytest

from diplobench.cli import EXIT_OK, EXIT_THRESHOLD, EXIT_USAGE, main


@pytest.fixture
def base_args(truth_path: Path, panel_path: Path, table_calls_path: Path, tmp_path: Path):
    return [
        "run",
        "--truth",
        str(truth_path),
        "--panel",
        str(panel_path),
        "--calls",
        f"table={table_calls_path}",
        "--out",
        str(tmp_path / "out"),
    ]


class TestRun:
    def test_writes_three_files(self, base_args, tmp_path: Path) -> None:
        assert main(base_args) == EXIT_OK
        out = tmp_path / "out"
        assert (out / "report.md").exists()
        assert (out / "results.json").exists()
        assert (out / "manifest.json").exists()

    def test_results_json_is_valid(self, base_args, tmp_path: Path) -> None:
        main(base_args)
        payload = json.loads((tmp_path / "out" / "results.json").read_text())
        assert payload["truth"]["provenance"]["source"]
        assert payload["results"]

    def test_manifest_checksums_every_input(self, base_args, tmp_path: Path) -> None:
        main(base_args)
        manifest = json.loads((tmp_path / "out" / "manifest.json").read_text())
        roles = manifest["inputs"]
        assert "truth" in roles
        assert "panel" in roles
        assert any(role.startswith("calls[") for role in roles)
        assert roles["truth"]["checksum"].startswith("sha256:")

    def test_manifest_records_the_command_and_parameters(
        self, base_args, tmp_path: Path
    ) -> None:
        main(base_args)
        manifest = json.loads((tmp_path / "out" / "manifest.json").read_text())
        assert manifest["command"]
        assert manifest["parameters"]["levels"]
        assert manifest["tool"]["name"] == "diplobench"

    def test_comparisons_omitted_unless_requested(
        self, base_args, tmp_path: Path
    ) -> None:
        main(base_args)
        payload = json.loads((tmp_path / "out" / "results.json").read_text())
        assert "comparisons" not in payload["results"][0]

        main([*base_args, "--include-comparisons"])
        payload = json.loads((tmp_path / "out" / "results.json").read_text())
        assert payload["results"][0]["comparisons"]

    def test_gene_and_level_restriction(self, base_args, tmp_path: Path) -> None:
        assert main([*base_args, "--gene", "CYP2C19", "--level", "core"]) == EXIT_OK
        payload = json.loads((tmp_path / "out" / "results.json").read_text())
        assert payload["genes"] == ["CYP2C19"]
        assert len(payload["results"]) == 1


class TestThresholds:
    def test_passes_when_met(self, base_args) -> None:
        assert (
            main(
                [
                    *base_args,
                    "--gene",
                    "CYP2C19",
                    "--level",
                    "core",
                    "--min-concordance",
                    "0.5",
                ]
            )
            == EXIT_OK
        )

    def test_fails_when_not_met(self, base_args) -> None:
        assert (
            main(
                [
                    *base_args,
                    "--gene",
                    "CYP2D6",
                    "--level",
                    "core",
                    "--min-concordance",
                    "0.95",
                ]
            )
            == EXIT_THRESHOLD
        )

    def test_threshold_uses_the_lower_bound_not_the_point_estimate(
        self, base_args
    ) -> None:
        # CYP2C19 is 8/8, a point estimate of 1.0, but the lower bound
        # at n=8 is about 0.68. A threshold of 0.9 must fail, otherwise
        # a tiny sample passes on luck.
        assert (
            main(
                [
                    *base_args,
                    "--gene",
                    "CYP2C19",
                    "--level",
                    "core",
                    "--min-concordance",
                    "0.9",
                ]
            )
            == EXIT_THRESHOLD
        )

    def test_report_is_still_written_when_a_threshold_fails(
        self, base_args, tmp_path: Path
    ) -> None:
        main([*base_args, "--gene", "CYP2D6", "--min-concordance", "0.99"])
        assert (tmp_path / "out" / "report.md").exists()

    def test_no_call_rate_threshold(self, base_args) -> None:
        assert (
            main(
                [
                    *base_args,
                    "--gene",
                    "CYP2D6",
                    "--level",
                    "core",
                    "--max-no-call-rate",
                    "0.1",
                ]
            )
            == EXIT_THRESHOLD
        )
        assert (
            main(
                [
                    *base_args,
                    "--gene",
                    "CYP2D6",
                    "--level",
                    "core",
                    "--max-no-call-rate",
                    "0.5",
                ]
            )
            == EXIT_OK
        )


class TestUsageErrors:
    def test_missing_truth_file(self, tmp_path: Path, table_calls_path: Path) -> None:
        assert (
            main(
                [
                    "run",
                    "--truth",
                    str(tmp_path / "absent.json"),
                    "--calls",
                    f"table={table_calls_path}",
                    "--out",
                    str(tmp_path / "out"),
                ]
            )
            == EXIT_USAGE
        )

    def test_calls_without_an_adapter_prefix(
        self, truth_path: Path, table_calls_path: Path, tmp_path: Path
    ) -> None:
        assert (
            main(
                [
                    "run",
                    "--truth",
                    str(truth_path),
                    "--calls",
                    str(table_calls_path),
                    "--out",
                    str(tmp_path / "out"),
                ]
            )
            == EXIT_USAGE
        )

    def test_unknown_adapter(
        self, truth_path: Path, table_calls_path: Path, tmp_path: Path
    ) -> None:
        assert (
            main(
                [
                    "run",
                    "--truth",
                    str(truth_path),
                    "--calls",
                    f"nope={table_calls_path}",
                    "--out",
                    str(tmp_path / "out"),
                ]
            )
            == EXIT_USAGE
        )

    def test_missing_calls_path(self, truth_path: Path, tmp_path: Path) -> None:
        assert (
            main(
                [
                    "run",
                    "--truth",
                    str(truth_path),
                    "--calls",
                    f"table={tmp_path / 'absent.tsv'}",
                    "--out",
                    str(tmp_path / "out"),
                ]
            )
            == EXIT_USAGE
        )


class TestOtherCommands:
    def test_adapters(self, capsys) -> None:
        assert main(["adapters"]) == EXIT_OK
        out = capsys.readouterr().out
        assert "pharmcat" in out
        assert "targets" in out

    def test_validate_truth(self, truth_path: Path, capsys) -> None:
        assert main(["validate-truth", str(truth_path)]) == EXIT_OK
        out = capsys.readouterr().out
        assert "GeT-RM" in out
        assert "sha256:" in out
        assert "coverage per gene" in out

    def test_validate_truth_rejects_a_broken_file(self, tmp_path: Path) -> None:
        path = tmp_path / "bad.json"
        path.write_text("{}", encoding="utf-8")
        assert main(["validate-truth", str(path)]) == EXIT_USAGE

    def test_parse(self, capsys) -> None:
        assert main(["parse", "*36+*10/*2"]) == EXIT_OK
        out = capsys.readouterr().out
        assert "*2/*36+*10" in out
        assert "total copies" in out

    def test_parse_reports_unresolved_copy_number(self, capsys) -> None:
        main(["parse", "*1xN/*4"])
        assert "unresolved" in capsys.readouterr().out

    def test_parse_rejects_junk(self, capsys) -> None:
        assert main(["parse", "nonsense"]) == EXIT_USAGE

    def test_parse_accepts_a_no_call(self, capsys) -> None:
        assert main(["parse", "./."]) == EXIT_OK
        assert "no call" in capsys.readouterr().out

    def test_phenotype_describes_the_table(self, capsys) -> None:
        assert main(["phenotype"]) == EXIT_OK
        out = capsys.readouterr().out
        assert "CYP2D6" in out
        assert "CPIC" in out
        # The coverage note has to reach the operator, not just the file.
        assert "Regenerate" in out

    def test_phenotype_maps_one_diplotype(self, capsys) -> None:
        assert (
            main(["phenotype", "--gene", "CYP2D6", "--diplotype", "*1x2/*1"]) == EXIT_OK
        )
        out = capsys.readouterr().out
        assert "Ultrarapid Metabolizer" in out
        assert "activity" in out

    def test_phenotype_requires_both_arguments(self, capsys) -> None:
        assert main(["phenotype", "--gene", "CYP2D6"]) == EXIT_USAGE

    def test_phenotype_reports_an_unsupported_gene(self, capsys) -> None:
        assert (
            main(["phenotype", "--gene", "GSTM1", "--diplotype", "*1/*2"]) == EXIT_USAGE
        )


class TestVersion:
    def test_version_flag(self, capsys) -> None:
        with pytest.raises(SystemExit) as exit_info:
            main(["--version"])
        assert exit_info.value.code == 0
        assert "diplobench" in capsys.readouterr().out
