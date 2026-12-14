"""Tests for Phase 7: build_publication.py integrity checks and unified poseidon CLI."""

import json
from pathlib import Path

import geopandas as gpd
import pandas as pd
import pytest
from shapely.geometry import Point

from poseidon_data import build_publication, cli, run_wrtds
from poseidon_data.utils.config import EPSG_WGS84


def _make_hydat(path: Path) -> Path:
    gdf = gpd.GeoDataFrame(
        [
            {
                "StationNum": "01AA001",
                "NameNom": "Natural River",
                "Status": "Active",
                "regulated": False,
                "regulated_status": "natural",
            },
            {
                "StationNum": "01AA999",
                "NameNom": "Regulated River",
                "Status": "Active",
                "regulated": True,
                "regulated_status": "regulated",
            },
        ],
        geometry=[Point(-75.0, 45.0), Point(-75.1, 45.1)],
        crs=EPSG_WGS84,
    )
    gdf.to_file(path, driver="GeoJSON")
    return path


def _seed_project(tmp_path: Path, *, include_bad_date: bool = False, q_id: str = "01AA001") -> Path:
    run_dir = tmp_path / "2026-12-14"
    for stage in ("raw", "merged", "gis", "results/nitrate"):
        (run_dir / stage).mkdir(parents=True, exist_ok=True)

    # Metadata in standalone raw/ WITHOUT DownloadDate (tests bug fix!)
    pd.DataFrame(
        [
            {"DOI": "10.25976/ds-1", "DatasetName": "Test Dataset 1", "Version": "1.0.0"},
            {"DOI": "10.25976/unused", "DatasetName": "Unused Dataset", "Version": "1.0.0"},
        ]
    ).to_csv(run_dir / "raw" / "metadata_nitrate.csv", index=False)

    # Merged JSON with embedded daily provenance (Phase 4 format)
    data_obs = {
        "2020-05-01": {
            "val": 0.5,
            "remark": "",
            "num_samples": 2,
            "detection_limit_mg_L": 0.01,
            "combination_method": "nitrate + nitrite",
            "dois": ["10.25976/ds-1"],
        }
    }
    if include_bad_date:
        data_obs["2026-02-01"] = {
            "val": 0.7,
            "remark": "",
            "num_samples": 1,
            "detection_limit_mg_L": 0.01,
            "combination_method": "nitrate only",
            "dois": ["10.25976/ds-1"],
        }

    (run_dir / "merged" / "daily-concentration_nitrate.json").write_text(
        json.dumps(
            {
                "100": {
                    "location_id": "100",
                    "name": "River 100",
                    "latitude": 45.0,
                    "longitude": -75.0,
                    "crs": "WGS84",
                    "species": "nitrate",
                    "data_obs_median": 0.5,
                    "data_obs": data_obs,
                }
            }
        ),
        encoding="utf-8",
    )

    (run_dir / "gis" / "colocation-map_final.json").write_text(
        json.dumps({"100": q_id}), encoding="utf-8"
    )

    # WRTDS daily results for station 100 (2020 valid, 2021 rejected year)
    dates = pd.date_range("2020-01-01", "2021-12-31", freq="D")
    df_daily = pd.DataFrame(
        {"Q": 10.0, "ConcKalman": 0.5, "Load": 432.0},
        index=dates,
    )
    df_daily.index.name = "Date"
    df_daily.to_csv(run_dir / "results" / "nitrate" / "100.csv", date_format="%Y-%m-%d")

    run_wrtds.write_summary(
        run_dir / "results" / "summary_nitrate.json",
        {
            "100": {
                "location_id": "100",
                "Q_station_id": q_id,
                "status": "accepted",
                "status_note": "",
                "years_rejected": "2021",
                "annual_load_kg": {"2020": 158112.0},
                "years_incomplete": {"2020": 0},
                "annual_days_missing_flow": {"2020": 0},
            },
            "200": {
                "location_id": "200",
                "Q_station_id": q_id,
                "status": "rejected",
                "status_note": "|flux bias| = 20% > 10%",
                "years_rejected": "",
                "annual_load_kg": {},
                "years_incomplete": {},
                "annual_days_missing_flow": {},
            },
        },
    )
    return run_dir


class TestBuildPublication:
    def test_clean_publication_build_and_integrity_pass(self, tmp_path: Path) -> None:
        hydat_path = _make_hydat(tmp_path / "HYDAT.geojson")
        run_dir = _seed_project(tmp_path)

        report = build_publication.build_publication(
            run_dir,
            hydat_path=hydat_path,
            overwrite=True,
            show_progress=False,
        )
        assert report.ok
        pub_dir = run_dir / "publication"

        # Monthly loads exclude rejected year 2021 and rejected station 200
        df_monthly = pd.read_csv(pub_dir / "results" / "monthly_loads.csv")
        assert set(df_monthly["station_id"].astype(str)) == {"100"}
        assert set(df_monthly["year"]) == {2020}

        # Observations read provenance directly from merged/
        df_obs = pd.read_csv(pub_dir / "observations.csv")
        assert len(df_obs) == 1
        assert df_obs["combination_method"].iloc[0] == "nitrate + nitrite"
        assert int(df_obs["num_samples"].iloc[0]) == 2

        # Sources lists only contributing DOI (not unused DOI) and works without DownloadDate
        df_src = pd.read_csv(pub_dir / "sources.csv")
        assert df_src["DOI"].tolist() == ["10.25976/ds-1"]

        # Locations pairs WQ 100 with Q 01AA001
        df_loc = pd.read_csv(pub_dir / "locations.csv")
        assert df_loc["wq_station_id"].astype(str).tolist() == ["100"]
        assert df_loc["q_station_id"].tolist() == ["01AA001"]

    def test_integrity_fails_on_out_of_range_date(self, tmp_path: Path) -> None:
        hydat_path = _make_hydat(tmp_path / "HYDAT.geojson")
        run_dir = _seed_project(tmp_path, include_bad_date=True)

        with pytest.raises(ValueError, match="integrity check failed"):
            build_publication.build_publication(
                run_dir, hydat_path=hydat_path, overwrite=True, show_progress=False
            )

    def test_integrity_fails_on_regulated_hydat_gauge(self, tmp_path: Path) -> None:
        hydat_path = _make_hydat(tmp_path / "HYDAT.geojson")
        run_dir = _seed_project(tmp_path, q_id="01AA999")

        with pytest.raises(ValueError, match="integrity check failed"):
            build_publication.build_publication(
                run_dir, hydat_path=hydat_path, overwrite=True, show_progress=False
            )

        # With warn_only=True, returns failing report without raising
        report = build_publication.build_publication(
            run_dir,
            hydat_path=hydat_path,
            overwrite=True,
            warn_only=True,
            show_progress=False,
        )
        assert not report.ok
        assert any("regulated or unknown" in err for err in report.errors)

    def test_empty_merged_does_not_crash(self, tmp_path: Path) -> None:
        run_dir = tmp_path / "empty_run"
        (run_dir / "results").mkdir(parents=True)
        (run_dir / "merged").mkdir(parents=True)

        report = build_publication.build_publication(
            run_dir, hydat_path=None, overwrite=True, show_progress=False
        )
        assert report.ok
        assert len(pd.read_csv(run_dir / "publication" / "observations.csv")) == 0


class TestUnifiedCLI:
    def test_help_and_unknown_subcommand(self, capsys) -> None:
        cli.main(["--help"])
        out = capsys.readouterr().out
        for cmd in (
            "download",
            "merge-pulls",
            "preprocess",
            "filter",
            "merge",
            "harmonize-colocation",
            "run-wq",
            "run-loads",
        ):
            assert cmd in out

        with pytest.raises(SystemExit) as exc:
            cli.main(["not-a-real-command"])
        assert exc.value.code == 2

    def test_subcommand_help_dispatch_for_all_stages(self) -> None:
        for cmd in cli.STAGE_COMMANDS:
            with pytest.raises(SystemExit) as exc:
                cli.main([cmd, "--help"])
            assert exc.value.code == 0

    def test_run_wq_convenience_pipeline_end_to_end(self, tmp_path: Path) -> None:
        run_dir = tmp_path / "2026-12-14"
        raw_dir = run_dir / "raw"
        raw_dir.mkdir(parents=True)

        # Create 35 valid river observations in 2020-2021 for TP (plus 1 filtered TP moved to OP)
        dates = pd.date_range("2020-01-01", periods=35, freq="10D").strftime("%Y-%m-%d")
        tp_rows = [
            {
                "Id": i,
                "DOI": "10.25976/test",
                "LocationId": "100",
                "ActivityStartDate": d,
                "CharacteristicName": "Total Phosphorus, mixed forms",
                "MethodSpeciation": "as P",
                "ResultSampleFraction": "Unfiltered",
                "ResultValue": 0.05 + 0.001 * i,
                "ResultUnit": "mg/L",
                "ResultValueType": "Actual",
                "ResultDetectionCondition": "",
                "ResultDetectionQuantitationLimitMeasure": 0.005,
                "ResultDetectionQuantitationLimitUnit": "mg/L",
                "ResultStatusID": "Accepted",
            }
            for i, d in enumerate(dates, start=1)
        ]
        pd.DataFrame(tp_rows).to_csv(
            raw_dir / "observations_total-phosphorus-mixed-forms.csv", index=False
        )
        pd.DataFrame(tp_rows[:1]).assign(
            CharacteristicName="Orthophosphate", ResultSampleFraction="Filtered"
        ).to_csv(raw_dir / "observations_orthophosphate.csv", index=False)

        loc_df = pd.DataFrame(
            [
                {
                    "Id": "100",
                    "Name": "Test Creek",
                    "Latitude": 45.0,
                    "Longitude": -75.0,
                    "HorizontalCoordinateReferenceSystem": "WGS84",
                    "MonitoringLocationType": "River/Stream",
                }
            ]
        )
        loc_df.to_csv(raw_dir / "locations_total-phosphorus-mixed-forms.csv", index=False)
        loc_df.to_csv(raw_dir / "locations_orthophosphate.csv", index=False)

        cli.main(["run-wq", str(run_dir)])

        tp_name = "observations_total-phosphorus-mixed-forms.csv"
        assert (run_dir / "preprocessed" / tp_name).is_file()
        assert (run_dir / "filtered" / tp_name).is_file()
        assert (run_dir / "merged" / "daily-concentration_total-phosphorus.json").is_file()
        assert (run_dir / "gis" / "station-locations_wq.geojson").is_file()
