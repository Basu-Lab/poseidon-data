"""Tests for Phase 1 foundations: module renames, config, paths, layout, and logger."""

import importlib
import logging
from pathlib import Path

import pytest

from poseidon_data.utils import config, paths
from poseidon_data.utils.layout import SOURCE_PRIORITY, RunLayout
from poseidon_data.utils.logger import ReportLogger


class TestRenamedModules:
    def test_colocation_modules_are_importable(self) -> None:
        basin_mod = importlib.import_module("poseidon_data.basin_colocation")
        river_mod = importlib.import_module("poseidon_data.river_colocation")
        assert hasattr(basin_mod, "main")
        assert hasattr(river_mod, "main")

    def test_no_hyphenated_colocation_files_remain(self) -> None:
        pkg_dir = Path(importlib.import_module("poseidon_data").__file__).parent
        assert not (pkg_dir / "basin_co-location.py").exists()
        assert not (pkg_dir / "river_co-location.py").exists()


class TestConfigAndPaths:
    def test_study_window_and_spatial_constants(self) -> None:
        assert config.YEAR_START == 1980
        assert config.YEAR_END == 2025
        assert config.DATE_START == "1980-01-01"
        assert config.DATE_END == "2025-12-31"
        assert config.EPSG_CANADA == "EPSG:3978"
        assert config.EPSG_WGS84 == "EPSG:4326"
        assert config.MAX_COLOCATION_DISTANCE_M == 5000
        assert config.MIN_BASIN_OVERLAP_PCT == 95.0

    def test_get_env_path_resolution(self, monkeypatch: pytest.MonkeyPatch) -> None:
        monkeypatch.setenv("TEST_POSEIDON_PATH", " /tmp/streamflow.nc ")
        assert paths.get_env_path("TEST_POSEIDON_PATH") == Path("/tmp/streamflow.nc")

        monkeypatch.setenv("TEST_POSEIDON_PATH", "   ")
        assert paths.get_env_path("TEST_POSEIDON_PATH") is None
        assert paths.get_env_path("TEST_POSEIDON_PATH", "/tmp/default.nc") == Path(
            "/tmp/default.nc"
        )

        monkeypatch.delenv("TEST_POSEIDON_PATH", raising=False)
        assert paths.get_env_path("TEST_POSEIDON_PATH") is None
        assert paths.get_env_path("TEST_POSEIDON_PATH", Path("/tmp/fallback")) == Path(
            "/tmp/fallback"
        )


class TestRunLayout:
    def test_stage_properties(self, run_layout: RunLayout, tmp_run_dir: Path) -> None:
        resolved = tmp_run_dir.resolve()
        assert run_layout.run_dir == resolved
        assert run_layout.raw == resolved / "raw"
        assert run_layout.raw_compiled == resolved / "raw_compiled"
        assert run_layout.preprocessed == resolved / "preprocessed"
        assert run_layout.filtered == resolved / "filtered"
        assert run_layout.merged == resolved / "merged"
        assert run_layout.gis == resolved / "gis"
        assert run_layout.timeseries == resolved / "timeseries"
        assert run_layout.results == resolved / "results"
        assert run_layout.results_no_expansion == resolved / "results_no-expansion"
        assert run_layout.publication == resolved / "publication"
        assert run_layout.wq_geojson == resolved / "gis" / "station-locations_wq.geojson"
        assert run_layout.colocation_map_final == resolved / "gis" / "colocation-map_final.json"

    def test_from_stage_dir_infers_run_root(self, tmp_run_dir: Path) -> None:
        resolved = tmp_run_dir.resolve()

        # From run root directly
        assert RunLayout.from_stage_dir(tmp_run_dir).run_dir == resolved

        # From standard stage dirs
        assert RunLayout.from_stage_dir(tmp_run_dir / "filtered").run_dir == resolved
        assert RunLayout.from_stage_dir(tmp_run_dir / "gis").run_dir == resolved

        # From a file inside a stage dir
        obs_file = tmp_run_dir / "raw_compiled" / "observations_nitrate.csv"
        obs_file.write_text("Id\n1\n", encoding="utf-8")
        assert RunLayout.from_stage_dir(obs_file).run_dir == resolved

        # From a solute subdirectory under timeseries/ or results/
        solute_dir = tmp_run_dir / "timeseries" / "nitrate"
        solute_dir.mkdir(parents=True)
        assert RunLayout.from_stage_dir(solute_dir).run_dir == resolved

    def test_source_lookup_priority(self, run_layout: RunLayout) -> None:
        assert SOURCE_PRIORITY == ("preprocessed", "raw_compiled", "raw")

        raw_loc = run_layout.raw / "locations_nitrate.csv"
        compiled_loc = run_layout.raw_compiled / "locations_nitrate.csv"
        pre_loc = run_layout.preprocessed / "locations_nitrate.csv"

        # Only raw exists
        raw_loc.write_text("Id\n1\n", encoding="utf-8")
        assert run_layout.find_locations_file("nitrate") == raw_loc

        # raw_compiled beats raw
        compiled_loc.write_text("Id\n2\n", encoding="utf-8")
        assert run_layout.find_locations_file("nitrate") == compiled_loc

        # preprocessed beats raw_compiled and raw
        pre_loc.write_text("Id\n3\n", encoding="utf-8")
        assert run_layout.find_locations_file("nitrate") == pre_loc

        # preferred_dir takes precedence when supplied
        assert (
            run_layout.find_locations_file("nitrate", preferred_dir=run_layout.raw)
            == raw_loc
        )

        # Missing stem returns None
        assert run_layout.find_locations_file("orthophosphate") is None

    def test_best_raw_dir(self, tmp_path: Path) -> None:
        empty_run = RunLayout(tmp_path / "empty")
        assert empty_run.best_raw_dir() is None

        empty_run.raw.mkdir(parents=True)
        assert empty_run.best_raw_dir() == empty_run.raw

        empty_run.raw_compiled.mkdir(parents=True)
        assert empty_run.best_raw_dir() == empty_run.raw_compiled


class TestReportLogger:
    def test_separate_directories_do_not_collide(self, tmp_path: Path) -> None:
        dir_a = tmp_path / "step_a"
        dir_b = tmp_path / "step_b"

        with (
            ReportLogger(dir_a, console=False) as log_a,
            ReportLogger(dir_b, console=False) as log_b,
        ):
            assert log_a.logger is not log_b.logger
            assert log_a.logger.propagate is False
            assert log_b.logger.propagate is False
            log_a.info("message-only-in-a")
            log_b.warning("message-only-in-b")

        text_a = (dir_a / "report.log").read_text(encoding="utf-8")
        text_b = (dir_b / "report.log").read_text(encoding="utf-8")
        assert "message-only-in-a" in text_a
        assert "message-only-in-b" not in text_a
        assert "message-only-in-b" in text_b
        assert "message-only-in-a" not in text_b

    def test_reopening_same_log_does_not_duplicate_handlers(self, tmp_path: Path) -> None:
        log_dir = tmp_path / "dup_test"
        log1 = ReportLogger(log_dir, console=False)
        log2 = ReportLogger(log_dir, console=False)
        try:
            assert len(log1.logger.handlers) == 1
            log2.info("once-only")
        finally:
            log1.close()

        lines = (log_dir / "report.log").read_text(encoding="utf-8").splitlines()
        assert len(lines) == 1
        assert "once-only" in lines[0]

    def test_context_manager_closes_and_detaches_handlers(self, tmp_path: Path) -> None:
        log_dir = tmp_path / "ctx_test"
        with ReportLogger(log_dir, console=False) as log:
            logger_name = log.logger.name
            assert len(log.logger.handlers) == 1
            log.error("boom")

        assert len(logging.getLogger(logger_name).handlers) == 0
