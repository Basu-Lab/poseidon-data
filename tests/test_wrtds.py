"""Tests for Phase 6: create_timeseries.py, run_wrtds.py, and benchmark_egret.py."""

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import xarray as xr

from poseidon_data import benchmark_egret, create_timeseries, run_wrtds


class TestCreateTimeseries:
    def test_batch_mode_caches_q_and_cleans_stale_csvs(self, tmp_path: Path) -> None:
        run_dir = tmp_path / "2026-12-14"
        merged_dir = run_dir / "merged"
        gis_dir = run_dir / "gis"
        ts_nitrate = run_dir / "timeseries" / "nitrate"
        for d in (merged_dir, gis_dir, ts_nitrate):
            d.mkdir(parents=True)

        # Pre-seed stale CSV in timeseries/nitrate
        stale_csv = ts_nitrate / "99999.csv"
        stale_csv.write_text("Date,Q,Conc,Uncen\n", encoding="utf-8")

        # Two WQ stations (100, 101) share the same HYDAT Q gauge (01AA001); 102 is not colocated
        (gis_dir / "colocation-map_final.json").write_text(
            json.dumps({"100": "01AA001", "101": "01AA001"}), encoding="utf-8"
        )

        merged_payload = {
            "100": {
                "location_id": "100",
                "data_obs": {
                    "2020-01-01": {"val": 0.5, "remark": ""},
                    "2020-01-02": {"val": 0.1, "remark": "<"},
                },
            },
            "101": {
                "location_id": "101",
                "data_obs": {"2020-01-01": {"val": 1.2, "remark": ""}},
            },
            "102": {
                "location_id": "102",
                "data_obs": {"2020-01-01": {"val": 0.8, "remark": ""}},
            },
        }
        (merged_dir / "daily-concentration_nitrate.json").write_text(
            json.dumps(merged_payload), encoding="utf-8"
        )
        (merged_dir / "daily-concentration_orthophosphate.json").write_text(
            json.dumps({"100": merged_payload["100"]}), encoding="utf-8"
        )

        # Synthetic NetCDF streamflow dataset
        q_nc = tmp_path / "streamflow.nc"
        dates = pd.date_range("2020-01-01", periods=5, freq="D")
        ds = xr.Dataset(
            {"q_cms": (("gauge_id", "time"), np.array([[10.0, 12.0, 11.0, 9.0, 8.0]]))},
            coords={"gauge_id": ["01AA001"], "time": dates},
        )
        ds.to_netcdf(q_nc)

        counts = create_timeseries.create_timeseries(
            merged_dir,
            q_dataset_path=q_nc,
            only_colocated=True,
            clean=True,
            show_progress=False,
        )
        assert counts == {"nitrate": 2, "orthophosphate": 1}
        assert not stale_csv.exists()
        assert not (ts_nitrate / "102.csv").exists()

        df_100 = pd.read_csv(ts_nitrate / "100.csv")
        assert list(df_100.columns) == ["Date", "Q", "Conc", "Uncen"]
        assert len(df_100) == 5
        assert bool(df_100.loc[df_100["Date"] == "2020-01-01", "Uncen"].iloc[0]) is True
        assert bool(df_100.loc[df_100["Date"] == "2020-01-02", "Uncen"].iloc[0]) is False
        assert df_100.loc[df_100["Date"] == "2020-01-01", "Q"].iloc[0] == pytest.approx(10.0)


class TestWRTDSLoadsAndDiagnostics:
    def test_monthly_and_annual_loads_scaling_and_missing_days(self) -> None:
        # Build 2020 (leap year, 366 days):
        # - Jan (31 days): 20 valid load days (10.0 kg/day) -> scaled = 310.0
        # - Feb (29 days): 10 valid load days (<= 10 threshold) -> OMITTED!
        # - Mar..Dec (10 months): all valid -> total 11 valid months (> 9) -> annual load!
        dates = pd.date_range("2020-01-01", "2020-12-31", freq="D")
        df = pd.DataFrame(
            {"Q": 1.0, "Load": 10.0, "ConcKalman": 0.1, "ConcObs": np.nan},
            index=dates,
        )
        # Jan: 11 days missing Load, 5 of those missing Q too
        df.loc["2020-01-01":"2020-01-05", ["Q", "Load"]] = np.nan
        df.loc["2020-01-06":"2020-01-11", "Load"] = np.nan
        # Feb: leave exactly 10 days with Load (must be omitted because requires strictly > 10)
        df.loc["2020-02-11":"2020-02-29", "Load"] = np.nan

        monthly = run_wrtds.compute_monthly_loads(df)
        assert 2 not in monthly["month"].values
        assert len(monthly) == 11

        jan = monthly.loc[monthly["month"] == 1].iloc[0]
        assert jan["load_kg"] == pytest.approx(310.0)
        assert jan["days_missing_pred"] == 11
        assert jan["days_missing_flow"] == 5
        assert jan["days_missing_pred"] >= jan["days_missing_flow"]

        annual_load, years_inc, annual_miss_flow = run_wrtds.compute_annual_loads(df, [])
        assert list(annual_load.keys()) == ["2020"]
        assert years_inc["2020"] == 11 + 19  # 11 Jan + 19 Feb days without Load
        assert annual_miss_flow["2020"] == 5

        # Rejecting 2020 yields empty dicts
        assert run_wrtds.compute_annual_loads(df, [2020]) == ({}, {}, {})

    def test_years_above_max_obs(self) -> None:
        dates = pd.date_range("2020-01-01", "2021-12-31", freq="D")
        df = pd.DataFrame({"ConcKalman": 2.0, "ConcObs": np.nan}, index=dates)
        # 2020 max obs = 1.5 <= mean ConcKalman (2.0) -> REJECTED
        df.loc["2020-06-01", "ConcObs"] = 1.5
        # 2021 max obs = 5.0 > mean ConcKalman (2.0) -> KEPT
        df.loc["2021-06-01", "ConcObs"] = 5.0

        assert run_wrtds.years_above_max_obs(df) == [2020]

    def test_diagnostics_fit_status_and_empty_summary_write(self, tmp_path: Path) -> None:
        dates = pd.date_range("2020-01-01", periods=5, freq="D")
        df_wq = pd.DataFrame(
            {"Conc": [1.0, 2.0, 3.0, 4.0, 5.0], "Q": [10.0, 10.0, 10.0, 10.0, 10.0]},
            index=dates,
        )
        df_daily = pd.DataFrame(
            {
                "LogQ": np.log(df_wq["Q"]),
                "yHat": np.log(df_wq["Conc"]),
                "ConcHat": df_wq["Conc"],
                "ConcKalman": df_wq["Conc"],
            },
            index=dates,
        )
        metrics = run_wrtds.calculate_diagnostics(df_wq, df_daily)
        assert metrics["d_fluxbias"] == pytest.approx(0.0)
        assert metrics["rmse_base"] == pytest.approx(0.0)
        assert metrics["r2_conc_base"] == pytest.approx(1.0)
        assert metrics["r2_flux_base"] == pytest.approx(1.0)
        assert run_wrtds.fit_status(metrics) == ("accepted", "")

        status, note = run_wrtds.fit_status({"d_fluxbias": -15.2})
        assert status == "rejected"
        assert "15.20%" in note

        # Empty summary write must not crash
        empty_json = tmp_path / "summary_nitrate.json"
        run_wrtds.write_summary(empty_json, {})
        assert json.loads(empty_json.read_text(encoding="utf-8")) == {}
        df_empty = pd.read_csv(empty_json.with_suffix(".csv"))
        assert df_empty.empty
        assert "location_id" in df_empty.columns

        # Non-empty summary drops annual_* and cache fields from CSV
        run_wrtds.write_summary(
            empty_json,
            {
                "100": {
                    "location_id": "100",
                    "status": "accepted",
                    "annual_load_kg": {"2020": 100.0},
                    "years_incomplete": {"2020": 0},
                    "annual_days_missing_flow": {"2020": 0},
                    "cache_version": run_wrtds.CACHE_VERSION,
                    "input_sha256": "abc123",
                }
            },
        )
        df_csv = pd.read_csv(empty_json.with_suffix(".csv"))
        for hidden in ("annual_load_kg", "years_incomplete", "cache_version", "input_sha256"):
            assert hidden not in df_csv.columns


class TestWRTDSCacheAndPruning:
    def test_cache_invalidation_and_orphan_pruning(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        run_dir = tmp_path / "2026-12-14"
        ts_dir = run_dir / "timeseries" / "nitrate"
        gis_dir = run_dir / "gis"
        merged_dir = run_dir / "merged"
        for d in (ts_dir, gis_dir, merged_dir):
            d.mkdir(parents=True)

        (gis_dir / "colocation-map_final.json").write_text(
            json.dumps({"100": "Q1", "200": "Q2"}), encoding="utf-8"
        )
        (merged_dir / "daily-concentration_nitrate.json").write_text(
            json.dumps({"100": {"location_id": "100", "name": "River 100"}}),
            encoding="utf-8",
        )

        # Build valid 40-day synthetic station CSV
        dates = pd.date_range("2020-01-01", periods=40, freq="D")
        st_csv = ts_dir / "100.csv"
        pd.DataFrame(
            {
                "Date": dates.strftime("%Y-%m-%d"),
                "Q": np.linspace(5.0, 15.0, 40),
                "Conc": np.linspace(0.5, 1.5, 40),
                "Uncen": True,
            }
        ).to_csv(st_csv, index=False)

        fit_calls: list[int] = []

        def fake_fit_models(df_wq, df_q, allow_expansion=True):
            fit_calls.append(1)
            idx = df_q.index
            conc = pd.Series(1.0, index=idx)
            out = pd.DataFrame(
                {
                    "DecYear": 2020.0 + np.arange(len(idx)) / 366.0,
                    "Q": df_q["Q"],
                    "LogQ": np.log(df_q["Q"]),
                    "ConcObs": df_wq["Conc"],
                    "Uncen": df_wq["Uncen"],
                    "yHat": np.log(conc),
                    "SE": 0.1,
                    "ConcHat": conc,
                    "ConcKalman": conc,
                },
                index=idx,
            )
            return out[run_wrtds.OUTPUT_COLUMNS]

        monkeypatch.setattr(run_wrtds, "fit_models", fake_fit_models)

        # Seed an orphaned station 200 in results/
        out_solute = run_dir / "results" / "nitrate"
        out_solute.mkdir(parents=True)
        (out_solute / "200.csv").write_text("stale\n", encoding="utf-8")
        run_wrtds.write_summary(
            run_dir / "results" / "summary_nitrate.json",
            {"200": {"location_id": "200", "status": "accepted"}},
        )

        # Run 1: fits station 100 and prunes orphaned station 200
        summary1 = run_wrtds.run_solute(
            ts_dir, files_ts=[st_csv], show_progress=False
        )
        assert len(fit_calls) == 1
        assert list(summary1.keys()) == ["100"]
        assert not (out_solute / "200.csv").exists()
        assert summary1["100"]["cache_version"] == run_wrtds.CACHE_VERSION

        # Run 2 (unchanged CSV): hits cache -> 0 new fit calls!
        run_wrtds.run_solute(ts_dir, files_ts=[st_csv], show_progress=False)
        assert len(fit_calls) == 1

        # Modify input CSV -> SHA-256 changes -> automatic cache invalidation!
        df_mod = pd.read_csv(st_csv)
        df_mod.loc[0, "Conc"] = 1.234
        df_mod.to_csv(st_csv, index=False)
        run_wrtds.run_solute(ts_dir, files_ts=[st_csv], show_progress=False)
        assert len(fit_calls) == 2

        # Run 4 with force=True -> re-fits even when hash matches!
        run_wrtds.run_solute(ts_dir, files_ts=[st_csv], force=True, show_progress=False)
        assert len(fit_calls) == 3

        # Resolve targets from timeseries/ root and run_dir
        assert len(run_wrtds.resolve_solute_targets(run_dir / "timeseries")) == 1
        assert len(run_wrtds.resolve_solute_targets(run_dir)) == 1


class TestBenchmarkEgretMetrics:
    def test_comparison_metrics_and_shared_config(self) -> None:
        assert benchmark_egret.DEFAULT_WRTDS_CONFIG == run_wrtds.DEFAULT_WRTDS_CONFIG
        dates = pd.date_range("2020-01-01", periods=4, freq="D")
        df_wq = pd.DataFrame({"Conc": [1.0, 2.0, 3.0, 4.0]}, index=dates)
        log_q = np.log([10.0, 20.0, 30.0, 40.0])
        ln_c = np.log(df_wq["Conc"].to_numpy())
        daily_py = pd.DataFrame(
            {"LogQ_py": log_q, "yHat_py": ln_c, "ConcKalman_py": df_wq["Conc"]},
            index=dates,
        )
        daily_r = pd.DataFrame(
            {"LogQ_r": log_q, "yHat_r": ln_c, "ConcKalman_r": df_wq["Conc"]},
            index=dates,
        )
        metrics = benchmark_egret.compute_comparison_metrics(df_wq, daily_py, daily_r)
        assert metrics["r2_conc_base_py"] == pytest.approx(1.0)
        assert metrics["r2_conc_base_diff"] == pytest.approx(0.0)
        assert metrics["r2_flux_kalman_diff"] == pytest.approx(0.0)
