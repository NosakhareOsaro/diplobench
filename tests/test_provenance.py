from __future__ import annotations

import json
import subprocess
from pathlib import Path

from diplobench.provenance import Manifest, environment_summary, git_revision


class TestGitRevision:
    def test_none_outside_a_repository(self, tmp_path: Path) -> None:
        assert git_revision(tmp_path) is None

    def test_reports_a_clean_revision(self, tmp_path: Path) -> None:
        repo = tmp_path / "repo"
        repo.mkdir()
        env = {
            "GIT_AUTHOR_NAME": "t",
            "GIT_AUTHOR_EMAIL": "t@example.invalid",
            "GIT_COMMITTER_NAME": "t",
            "GIT_COMMITTER_EMAIL": "t@example.invalid",
            "PATH": "/usr/bin:/bin:/usr/local/bin",
            "HOME": str(tmp_path),
        }
        subprocess.run(["git", "init", "-q"], cwd=repo, check=True, env=env)
        (repo / "a.txt").write_text("one", encoding="utf-8")
        subprocess.run(["git", "add", "."], cwd=repo, check=True, env=env)
        subprocess.run(["git", "commit", "-qm", "first"], cwd=repo, check=True, env=env)

        revision = git_revision(repo)
        assert revision is not None
        assert len(revision) == 40
        assert not revision.endswith("-dirty")

    def test_marks_a_dirty_tree(self, tmp_path: Path) -> None:
        # A clean hash recorded against a modified tree is a false
        # record, which is worse than no record.
        repo = tmp_path / "repo"
        repo.mkdir()
        env = {
            "GIT_AUTHOR_NAME": "t",
            "GIT_AUTHOR_EMAIL": "t@example.invalid",
            "GIT_COMMITTER_NAME": "t",
            "GIT_COMMITTER_EMAIL": "t@example.invalid",
            "PATH": "/usr/bin:/bin:/usr/local/bin",
            "HOME": str(tmp_path),
        }
        subprocess.run(["git", "init", "-q"], cwd=repo, check=True, env=env)
        (repo / "a.txt").write_text("one", encoding="utf-8")
        subprocess.run(["git", "add", "."], cwd=repo, check=True, env=env)
        subprocess.run(["git", "commit", "-qm", "first"], cwd=repo, check=True, env=env)
        (repo / "a.txt").write_text("changed", encoding="utf-8")

        revision = git_revision(repo)
        assert revision is not None
        assert revision.endswith("-dirty")


class TestEnvironmentSummary:
    def test_records_the_interpreter(self) -> None:
        summary = environment_summary()
        assert summary["python"]
        assert summary["implementation"]
        assert summary["platform"]

    def test_does_not_leak_the_hostname(self) -> None:
        # A manifest is meant to be shared alongside the report, so it
        # records that a hostname exists rather than what it is.
        summary = environment_summary()
        assert isinstance(summary["hostname_set"], bool)
        assert "hostname" not in summary


class TestManifest:
    def test_records_a_file_with_its_checksum(self, tmp_path: Path) -> None:
        path = tmp_path / "input.tsv"
        path.write_text("contents", encoding="utf-8")

        manifest = Manifest()
        manifest.record_input("truth", path)

        entry = manifest.inputs["truth"]
        assert entry["present"] is True
        assert entry["kind"] == "file"
        assert entry["checksum"].startswith("sha256:")
        assert entry["bytes"] == len("contents")

    def test_records_a_directory_file_by_file(self, tmp_path: Path) -> None:
        # One changed file inside a results directory has to be visible,
        # so a single checksum of the directory name would not do.
        root = tmp_path / "results"
        (root / "nested").mkdir(parents=True)
        (root / "a.json").write_text("{}", encoding="utf-8")
        (root / "nested" / "b.json").write_text("{}", encoding="utf-8")

        manifest = Manifest()
        manifest.record_input("calls", root)

        entry = manifest.inputs["calls"]
        assert entry["kind"] == "directory"
        assert entry["n_files"] == 2
        recorded = [f["path"] for f in entry["files"]]
        assert recorded == sorted(recorded)
        assert all(f["checksum"].startswith("sha256:") for f in entry["files"])

    def test_a_missing_input_is_recorded_as_absent(self, tmp_path: Path) -> None:
        manifest = Manifest()
        manifest.record_input("panel", tmp_path / "absent.panel")
        assert manifest.inputs["panel"]["present"] is False

    def test_serialises_to_json(self, tmp_path: Path) -> None:
        path = tmp_path / "input.tsv"
        path.write_text("x", encoding="utf-8")

        manifest = Manifest(git_revision="abc123")
        manifest.record_input("truth", path)
        manifest.record_parameter("levels", ["core"])

        payload = json.loads(json.dumps(manifest.as_dict()))
        assert payload["tool"]["name"] == "diplobench"
        assert payload["git_revision"] == "abc123"
        assert payload["parameters"]["levels"] == ["core"]
        assert payload["command"]
