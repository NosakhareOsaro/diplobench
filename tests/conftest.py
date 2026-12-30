from __future__ import annotations

from pathlib import Path

import pytest

FIXTURES = Path(__file__).parent / "fixtures"


@pytest.fixture(scope="session")
def fixtures() -> Path:
    return FIXTURES


@pytest.fixture
def truth_path(fixtures: Path) -> Path:
    return fixtures / "truth_getrm_mini.json"


@pytest.fixture
def panel_path(fixtures: Path) -> Path:
    return fixtures / "panel.txt"


@pytest.fixture
def table_calls_path(fixtures: Path) -> Path:
    return fixtures / "calls_table.tsv"
