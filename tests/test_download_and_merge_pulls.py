"""Tests for Phase 2: pull discovery, state-based download.py, and DOI-level merge_pulls.py."""

import subprocess
import sys
from pathlib import Path
from typing import Any

import pandas as pd
import pytest
from requests.exceptions import HTTPError, Timeout

from poseidon_data import download, merge_pulls
from poseidon_data.utils.logger import ReportLogger
from poseidon_data.utils.pulls import (
    discover_raw_pulls,
    find_pull_file,
    load_manifest,
    save_manifest_atomic,
)


class TestPullDiscovery:
    def test_discover_raw_pulls_skips_invalid_and_empty_dirs(self, tmp_path: Path) -> None:
        # Invalid/ignored folders
        (tmp_path / "consolidated" / "2026-11-10" / "raw").mkdir(parents=True)
        (tmp_path / "2026-05-20" / "merged").mkdir(parents=True)
        (tmp_path / "2026-05-22").mkdir(parents=True)
        empty_raw = tmp_path / "2026-06-01" / "raw"
        empty_raw.mkdir(parents=True)
        (empty_raw / "report.log").write_text("started and aborted\n", encoding="utf-8")

        # Valid legacy and modern pulls
        p1 = tmp_path / "2024-01-17" / "raw"
        p1.mkdir(parents=True)
        (p1 / "Observations_for_variable_Nitrate.csv").write_text(
            "Id,DOI\n1,d1\n", encoding="utf-8"
        )

        p2 = tmp_path / "2026-11-06" / "raw"
        p2.mkdir(parents=True)
        (p2 / "metadata_nitrate.csv").write_text("DOI,Version\nd1,2.0\n", encoding="utf-8")

        found = discover_raw_pulls(tmp_path)
        assert found == [p1, p2]
        assert find_pull_file(p1, "observations", "nitrate", "Nitrate") == (
            p1 / "Observations_for_variable_Nitrate.csv"
        )
        assert find_pull_file(p2, "metadata", "nitrate", "Nitrate") == (
            p2 / "metadata_nitrate.csv"
        )

    def test_manifest_atomic_round_trip(self, tmp_path: Path) -> None:
        raw_dir = tmp_path / "2026-12-14" / "raw"
        payload = {"schema_version": 1, "run_date": "2026-12-14", "variables": {}}
        save_manifest_atomic(raw_dir, payload)
        assert load_manifest(raw_dir) == payload
        assert not (raw_dir / ".manifest.json.tmp").exists()


class TestDownloadStateAndChunking:
    def test_schema_safe_csv_writer_aligns_reordered_columns(self, tmp_path: Path) -> None:
        out = tmp_path / "obs.csv"
        writer = download.SchemaSafeCSVWriter(out)
        writer.write(pd.DataFrame([{"Id": 1, "DOI": "d1", "ResultValue": 0.5}]))
        # Second chunk has columns in a different order and a missing column
        writer.write(pd.DataFrame([{"ResultValue": 1.2, "Id": 2, "DOI": "d2"}]))

        df = pd.read_csv(out)
        assert list(df.columns) == ["Id", "DOI", "ResultValue"]
        assert df["Id"].tolist() == [1, 2]
        assert df["DOI"].tolist() == ["d1", "d2"]
        assert df["ResultValue"].tolist() == [0.5, 1.2]

    def test_select_dois_detects_new_updated_retry_unchanged_retired(self) -> None:
        local_state = {
            "doi/unchanged": {
                "version": "1.0.0",
                "published_timestamp": "2026-01-10T00:00:00Z",
                "status": "ok",
            },
            "doi/ver-bump": {
                "version": "1.0.0",
                "published_timestamp": "2026-01-10T00:00:00Z",
                "status": "ok",
            },
            "doi/delayed-pub": {
                "version": "1.0.0",
                "published_timestamp": "2026-01-10T00:00:00Z",
                "status": "ok",
            },
            "doi/failed-prev": {
                "version": "1.0.0",
                "published_timestamp": "2026-01-10T00:00:00Z",
                "status": "partial",
            },
            "doi/retired": {
                "version": "1.0.0",
                "published_timestamp": "2025-01-01T00:00:00Z",
                "status": "ok",
            },
        }
        df_live = pd.DataFrame(
            [
                {
                    "DOI": "doi/unchanged",
                    "Version": "1.0.0",
                    "PublishedTimestamp": "2026-01-10T00:00:00Z",
                },
                {
                    "DOI": "doi/ver-bump",
                    "Version": "2.0.0",
                    "PublishedTimestamp": "2026-01-10T00:00:00Z",
                },
                {
                    "DOI": "doi/delayed-pub",
                    "Version": "1.0.0",
                    "PublishedTimestamp": "2026-04-29T12:00:00Z",
                },
                {
                    "DOI": "doi/failed-prev",
                    "Version": "1.0.0",
                    "PublishedTimestamp": "2026-01-10T00:00:00Z",
                },
                {
                    "DOI": "doi/brand-new",
                    "Version": "1.0.0",
                    "PublishedTimestamp": "2026-05-01T00:00:00Z",
                },
            ]
        )

        diff = download.select_dois_to_download(df_live, local_state)
        assert diff.to_download == [
            "doi/ver-bump",
            "doi/delayed-pub",
            "doi/failed-prev",
            "doi/brand-new",
        ]
        assert diff.reasons == {
            "doi/ver-bump": "updated",
            "doi/delayed-pub": "updated",
            "doi/failed-prev": "retry",
            "doi/brand-new": "new",
        }
        assert diff.unchanged == ["doi/unchanged"]
        assert diff.retired == ["doi/retired"]

    def test_download_doi_steps_down_top_then_falls_back_to_years(self, tmp_path: Path) -> None:
        calls: list[tuple[int, str]] = []

        def fake_fetch(params: dict[str, Any]):
            top = params["$top"]
            filt = params["$filter"]
            calls.append((top, filt))

            # Location 101 succeeds immediately at top=5000
            if "LocationId eq 101" in filt:
                return [{"Id": 1, "DOI": "d1", "LocationId": 101, "ResultValue": 0.4}]

            # Location 102 hits 413 at top=5000, succeeds when stepped down to top=1000
            if "LocationId eq 102" in filt:
                if top > 1000:
                    raise HTTPError("413 Request Entity Too Large")
                return [{"Id": 2, "DOI": "d1", "LocationId": 102, "ResultValue": 0.8}]

            # Location 103 fails all location-level page sizes, succeeds year-by-year except 2021
            if "LocationId eq 103" in filt:
                if "ActivityStartYear" not in filt:
                    raise Timeout("Request timed out")
                if "ActivityStartYear eq 2020" in filt:
                    return [{"Id": 3, "DOI": "d1", "LocationId": 103, "ResultValue": 1.1}]
                if "ActivityStartYear eq 2021" in filt:
                    raise HTTPError("413 Request Entity Too Large")
                return []

            return []

        staging = tmp_path / "staging" / "d1.csv"
        with ReportLogger(tmp_path / "logs", console=False) as logger:
            num_rows, failed = download.download_doi_observations(
                variable="Nitrate",
                doi="d1",
                location_ids=[101, 102, 103],
                staging_path=staging,
                start_year=2020,
                end_year=2021,
                logger=logger,
                fetch_obs=fake_fetch,
                retry_backoff=0.0,
            )

        assert num_rows == 3
        df = pd.read_csv(staging)
        assert sorted(df["Id"].tolist()) == [1, 2, 3]
        assert len(failed) == 1
        assert failed[0]["location_id"] == "103"
        assert failed[0]["year"] == 2021

    def test_run_download_incremental_and_resume(self, tmp_path: Path) -> None:
        # Run 1 (2026-10-01): full pull of d1 (v1) and d2 (v1)
        meta_v1 = [
            {"DOI": "d1", "Version": "1.0", "PublishedTimestamp": "2026-01-01T00:00:00Z"},
            {"DOI": "d2", "Version": "1.0", "PublishedTimestamp": "2026-01-01T00:00:00Z"},
        ]
        locs_v1 = [
            {"Id": 10, "DOI": "d1", "MonitoringLocationType": "River/Stream"},
            {"Id": 20, "DOI": "d2", "MonitoringLocationType": "Lake/Pond"},
        ]
        obs_v1 = {
            10: [{"Id": 1, "DOI": "d1", "LocationId": 10, "ActivityStartDate": "2020-05-01"}],
            20: [{"Id": 2, "DOI": "d2", "LocationId": 20, "ActivityStartDate": "2026-02-01"}],
        }

        def fetch_obs_from(mapping):
            def _fetch(params):
                for loc_id, rows in mapping.items():
                    if f"LocationId eq {loc_id}" in params["$filter"]:
                        return rows
                return []
            return _fetch

        m1 = download.run_download(
            data_dir=tmp_path,
            run_date="2026-10-01",
            variables=["Nitrate"],
            full_pull=True,
            fetch_metadata=lambda p: meta_v1,
            fetch_locations=lambda p: locs_v1,
            fetch_observations=fetch_obs_from(obs_v1),
            show_progress=False,
        )
        assert m1["variables"]["nitrate"]["status"] == "complete"
        assert set(m1["variables"]["nitrate"]["dois"]) == {"d1", "d2"}

        # Run 2 (2026-11-01): incremental — d1 updated to v2, d2 retired, d3 new
        meta_v2 = [
            {"DOI": "d1", "Version": "2.0", "PublishedTimestamp": "2026-10-15T00:00:00Z"},
            {"DOI": "d3", "Version": "1.0", "PublishedTimestamp": "2026-10-20T00:00:00Z"},
        ]
        locs_v2 = [
            {"Id": 10, "DOI": "d1", "MonitoringLocationType": "River/Stream"},
            {"Id": 30, "DOI": "d3", "MonitoringLocationType": "River/Stream"},
        ]
        obs_v2 = {
            10: [{"Id": 901, "DOI": "d1", "LocationId": 10, "ActivityStartDate": "2020-05-01"}],
            30: [{"Id": 902, "DOI": "d3", "LocationId": 30, "ActivityStartDate": "2024-06-01"}],
        }

        # Simulate failure on d3 first, then resume!
        fail_d3 = {"should_fail": True}

        def fetch_obs_v2(params):
            if "LocationId eq 30" in params["$filter"] and fail_d3["should_fail"]:
                raise Timeout("network blip")
            return fetch_obs_from(obs_v2)(params)

        m2_part = download.run_download(
            data_dir=tmp_path,
            run_date="2026-11-01",
            variables=["Nitrate"],
            start_year=2024,
            end_year=2024,
            fetch_metadata=lambda p: meta_v2,
            fetch_locations=lambda p: locs_v2,
            fetch_observations=fetch_obs_v2,
            retry_backoff=0.0,
            show_progress=False,
        )
        assert m2_part["variables"]["nitrate"]["status"] == "incomplete"
        assert m2_part["variables"]["nitrate"]["dois"]["d1"]["status"] == "ok"
        assert m2_part["variables"]["nitrate"]["dois"]["d3"]["status"] == "failed"
        assert m2_part["variables"]["nitrate"]["retired_dois"] == ["d2"]

        # Resume same day: d1 must NOT be re-downloaded, d3 must succeed cleanly
        called_filters: list[str] = []
        fail_d3["should_fail"] = False

        def fetch_obs_resume(params):
            called_filters.append(params["$filter"])
            return fetch_obs_from(obs_v2)(params)

        m2_done = download.run_download(
            data_dir=tmp_path,
            run_date="2026-11-01",
            variables=["Nitrate"],
            resume=True,
            fetch_metadata=lambda p: meta_v2,
            fetch_locations=lambda p: locs_v2,
            fetch_observations=fetch_obs_resume,
            show_progress=False,
        )
        assert m2_done["variables"]["nitrate"]["status"] == "complete"
        assert all("d1" not in f for f in called_filters)
        assert any("d3" in f for f in called_filters)

        df_obs2 = pd.read_csv(tmp_path / "2026-11-01" / "raw" / "observations_nitrate.csv")
        assert sorted(df_obs2["Id"].tolist()) == [901, 902]

        # Re-running same day WITHOUT --resume must overwrite, not append duplicates
        download.run_download(
            data_dir=tmp_path,
            run_date="2026-11-01",
            variables=["Nitrate"],
            full_pull=True,
            resume=False,
            fetch_metadata=lambda p: meta_v2,
            fetch_locations=lambda p: locs_v2,
            fetch_observations=fetch_obs_from(obs_v2),
            retry_backoff=0.0,
            show_progress=False,
        )
        df_obs2_fresh = pd.read_csv(tmp_path / "2026-11-01" / "raw" / "observations_nitrate.csv")
        assert sorted(df_obs2_fresh["Id"].tolist()) == [901, 902]

    def test_missing_api_key_exits_nonzero(self, monkeypatch: pytest.MonkeyPatch) -> None:
        monkeypatch.delenv("API_KEY", raising=False)
        monkeypatch.setattr(sys, "argv", ["1-download"])
        with pytest.raises(SystemExit) as exc:
            download.main()
        assert exc.value.code == 1


class TestMergePullsDOILevelReplacement:
    def test_updated_doi_with_regenerated_ids_produces_zero_duplicates(
        self, tmp_path: Path
    ) -> None:
        # Pull 1 (legacy filenames, no metadata CSV — mimics 2024-01-17)
        p1 = tmp_path / "2024-01-17" / "raw"
        p1.mkdir(parents=True)
        pd.DataFrame(
            [
                {"Id": 101, "DOI": "10.25976/updated", "LocationId": 1, "ResultValue": 0.50},
                {"Id": 102, "DOI": "10.25976/updated", "LocationId": 1, "ResultValue": 0.60},
                {"Id": 201, "DOI": "10.25976/retired", "LocationId": 2, "ResultValue": 0.10},
                {"Id": 301, "DOI": "10.25976/carried", "LocationId": 3, "ResultValue": 0.25},
            ]
        ).to_csv(p1 / "Observations_for_variable_Nitrate.csv", index=False)
        pd.DataFrame(
            [
                {"Id": 1, "DOI": "10.25976/updated", "Name": "Old Creek"},
                {"Id": 2, "DOI": "10.25976/retired", "Name": "Retired River"},
                {"Id": 3, "DOI": "10.25976/carried", "Name": "Steady Stream"},
            ]
        ).to_csv(p1 / "Locations_for_variable_Nitrate.csv", index=False)

        # Pull 2 (modern filenames + manifest): updated DOI has brand-new Ids (0 overlap!)
        # Also includes a failed DOI that must NOT overwrite Pull 1's carried DOI.
        p2 = tmp_path / "2026-11-06" / "raw"
        p2.mkdir(parents=True)
        pd.DataFrame(
            [
                {"Id": 901, "DOI": "10.25976/updated", "LocationId": 1, "ResultValue": 0.50},
                {"Id": 902, "DOI": "10.25976/updated", "LocationId": 1, "ResultValue": 0.60},
                {"Id": 903, "DOI": "10.25976/updated", "LocationId": 1, "ResultValue": 0.70},
                # Duplicate Id within same pull:
                {"Id": 903, "DOI": "10.25976/updated", "LocationId": 1, "ResultValue": 0.70},
                # Marked failed in manifest — must not overwrite Pull 1:
                {"Id": 999, "DOI": "10.25976/carried", "LocationId": 3, "ResultValue": 9.99},
                {"Id": 950, "DOI": "10.25976/new-doi", "LocationId": 4, "ResultValue": 1.20},
            ]
        ).to_csv(p2 / "observations_nitrate.csv", index=False)
        pd.DataFrame(
            [
                {"Id": 1, "DOI": "10.25976/updated", "Name": "Updated Creek"},
                {"Id": 4, "DOI": "10.25976/new-doi", "Name": "New Brook"},
            ]
        ).to_csv(p2 / "locations_nitrate.csv", index=False)
        pd.DataFrame(
            [
                {"DOI": "10.25976/updated", "DatasetName": "Updated DS", "Version": "2.0"},
                {"DOI": "10.25976/new-doi", "DatasetName": "New DS", "Version": "1.0"},
            ]
        ).to_csv(p2 / "metadata_nitrate.csv", index=False)

        save_manifest_atomic(
            p2,
            {
                "schema_version": 1,
                "run_date": "2026-11-06",
                "mode": "incremental",
                "variables": {
                    "nitrate": {
                        "variable": "Nitrate",
                        "status": "incomplete",
                        "retired_dois": ["10.25976/retired"],
                        "dois": {
                            "10.25976/updated": {"status": "ok", "num_obs": 3},
                            "10.25976/carried": {"status": "failed", "num_obs": 0},
                            "10.25976/new-doi": {"status": "ok", "num_obs": 1},
                        },
                    }
                },
            },
        )

        summary = merge_pulls.consolidate_historical_pulls(
            tmp_path, "2026-12-14", variables=["nitrate"]
        )

        out_dir = tmp_path / "consolidated" / "2026-12-14" / "raw_compiled"
        df_obs = pd.read_csv(out_dir / "observations_nitrate.csv")
        df_loc = pd.read_csv(out_dir / "locations_nitrate.csv")
        df_meta = pd.read_csv(out_dir / "metadata_nitrate.csv")

        # Updated DOI has ONLY its 3 new rows (101 & 102 completely gone, 903 deduped within pull)
        # Carried DOI kept from Pull 1 (301), NOT failed Pull 2 row (999)
        # Retired DOI retained from Pull 1 (201)
        # New DOI included from Pull 2 (950)
        assert sorted(df_obs["Id"].tolist()) == [201, 301, 901, 902, 903, 950]
        assert set(df_obs.loc[df_obs["DOI"] == "10.25976/updated", "DownloadDate"]) == {
            "2026-11-06"
        }
        assert set(df_obs.loc[df_obs["DOI"] == "10.25976/carried", "DownloadDate"]) == {
            "2024-01-17"
        }
        assert set(df_obs.loc[df_obs["DOI"] == "10.25976/retired", "DownloadDate"]) == {
            "2024-01-17"
        }

        # Locations and metadata consolidated cleanly
        assert sorted(df_loc["Id"].tolist()) == [1, 2, 3, 4]
        assert df_loc.loc[df_loc["Id"] == 1, "Name"].iloc[0] == "Updated Creek"
        assert sorted(df_meta["DOI"].tolist()) == ["10.25976/new-doi", "10.25976/updated"]

        # Summary lifecycle breakdown
        nitrate_summary = summary["nitrate"]
        assert nitrate_summary["updated_dois"] == ["10.25976/updated"]
        assert nitrate_summary["new_in_latest"] == ["10.25976/new-doi"]
        assert nitrate_summary["carried_forward"] == ["10.25976/carried", "10.25976/retired"]
        assert nitrate_summary["retired_retained"] == ["10.25976/retired"]
        assert (out_dir / "report.log").is_file()

    def test_merge_pulls_exits_nonzero_when_no_raw_dirs(self, tmp_path: Path) -> None:
        result = subprocess.run(
            [sys.executable, "-m", "poseidon_data.merge_pulls", str(tmp_path)],
            capture_output=True,
            text=True,
            check=False,
        )
        assert result.returncode == 1
