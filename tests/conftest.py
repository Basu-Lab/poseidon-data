"""Shared pytest fixtures for poseidon-data unit tests."""

from pathlib import Path

import pytest

from poseidon_data.utils.layout import RunLayout


@pytest.fixture
def tmp_run_dir(tmp_path: Path) -> Path:
    """Create a temporary run directory with standard stage folders."""
    run_dir = tmp_path / "2026-11-10"
    for stage in ("raw", "raw_compiled", "preprocessed", "filtered", "merged", "gis"):
        (run_dir / stage).mkdir(parents=True, exist_ok=True)
    return run_dir


@pytest.fixture
def run_layout(tmp_run_dir: Path) -> RunLayout:
    """Return a RunLayout pointing to a fresh temporary run directory."""
    return RunLayout(tmp_run_dir)
