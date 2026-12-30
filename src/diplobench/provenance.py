"""Run manifests.

Every run writes a manifest recording what was compared and in what
environment. The point is narrow: six months later, when a number in a
report is queried, the manifest should answer which inputs produced it
without relying on anyone's memory of how the command was invoked.

Input files are checksummed rather than just named. A path is not an
identity: the truth set at ``data/truth/getrm.json`` today is not
necessarily the one that produced last month's figures.
"""

from __future__ import annotations

import os
import platform
import subprocess
import sys
from dataclasses import dataclass, field
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

from .truth import file_checksum

__all__ = ["Manifest", "git_revision", "environment_summary"]


def git_revision(path: str | Path | None = None) -> str | None:
    """Current git revision of ``path``, or None outside a repository.

    Appends ``-dirty`` when the working tree has uncommitted changes,
    because a clean hash against a dirty tree is a false record.
    """
    cwd = str(path) if path else None
    try:
        revision = subprocess.run(
            ["git", "rev-parse", "HEAD"],
            cwd=cwd,
            capture_output=True,
            text=True,
            timeout=10,
            check=False,
        )
        if revision.returncode != 0:
            return None
        head = revision.stdout.strip()

        status = subprocess.run(
            ["git", "status", "--porcelain"],
            cwd=cwd,
            capture_output=True,
            text=True,
            timeout=10,
            check=False,
        )
        if status.returncode == 0 and status.stdout.strip():
            return f"{head}-dirty"
        return head
    except (OSError, subprocess.SubprocessError):
        return None


def environment_summary() -> dict[str, Any]:
    return {
        "python": sys.version.split()[0],
        "implementation": platform.python_implementation(),
        "platform": platform.platform(),
        "machine": platform.machine(),
        "hostname_set": bool(os.environ.get("HOSTNAME") or platform.node()),
    }


@dataclass(slots=True)
class Manifest:
    """What a run compared, and in what environment."""

    tool_name: str = "diplobench"
    tool_version: str = "0.1.0"
    started: str = field(
        default_factory=lambda: datetime.now(UTC).isoformat(timespec="seconds")
    )
    command: list[str] = field(default_factory=lambda: list(sys.argv))
    git_revision: str | None = None
    environment: dict[str, Any] = field(default_factory=environment_summary)
    inputs: dict[str, dict[str, Any]] = field(default_factory=dict)
    parameters: dict[str, Any] = field(default_factory=dict)
    external_tool_versions: dict[str, str | None] = field(default_factory=dict)

    def record_input(self, role: str, path: str | Path) -> None:
        """Checksum an input file and record it under ``role``.

        A directory is recorded with a per-file checksum list, sorted,
        so that adding or changing one file in a results directory is
        visible in the manifest.
        """
        path = Path(path)
        if not path.exists():
            self.inputs[role] = {"path": str(path), "present": False}
            return

        if path.is_dir():
            files = sorted(p for p in path.rglob("*") if p.is_file())
            self.inputs[role] = {
                "path": str(path),
                "present": True,
                "kind": "directory",
                "n_files": len(files),
                "files": [
                    {
                        "path": str(p.relative_to(path)),
                        "checksum": file_checksum(p),
                        "bytes": p.stat().st_size,
                    }
                    for p in files
                ],
            }
            return

        self.inputs[role] = {
            "path": str(path),
            "present": True,
            "kind": "file",
            "checksum": file_checksum(path),
            "bytes": path.stat().st_size,
        }

    def record_parameter(self, name: str, value: Any) -> None:
        self.parameters[name] = value

    def as_dict(self) -> dict[str, Any]:
        return {
            "tool": {"name": self.tool_name, "version": self.tool_version},
            "started_utc": self.started,
            "command": list(self.command),
            "git_revision": self.git_revision,
            "environment": dict(self.environment),
            "inputs": dict(self.inputs),
            "parameters": dict(self.parameters),
            "external_tool_versions": dict(self.external_tool_versions),
        }
