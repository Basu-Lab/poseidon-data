"""
Run WRTDS and WRTDS-K on a specific solute timeseries directory.
Computes daily loads and diagnostics (Flux Bias, SD Ratio, RMSE, R2).

Usage
-----
    uv run run_wrtds.py <path_to_timeseries_solute_dir>

Example
-------
    uv run run_wrtds.py data/2026-08-11_2/timeseries/nitrate
"""

import argparse
import json
import sys
import warnings
from contextlib import contextmanager
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd
import tqdm as tqdm_module
from tqdm import tqdm
from wrtds_py import WRTDS, WRTDSK

warnings.filterwarnings("ignore", category=UserWarning, module="wrtds_py")

SECONDS_PER_DAY_KG_CONV = 86.4  # (1000 L/m^3) * (1 kg / 10^6 mg) * 86400 s/day


@contextmanager
def silence_inner_tqdm():
    """Silences internal tqdm bars called inside third-party libraries."""
    original_init = tqdm_module.tqdm.__init__

    def silent_init(self, *args, **kwargs):
        kwargs["disable"] = True
        original_init(self, *args, **kwargs)

    with patch.object(tqdm_module.tqdm, "__init__", silent_init):
        yield


def load_csv(file_path: Path) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Loads CSV, returns df_q, df_wq, and original df for sampling statistics."""
    df = pd.read_csv(file_path, index_col="Date", parse_dates=["Date"])

    df_q = df[["Q"]].dropna(subset=["Q"]).copy()
    df_wq = df.dropna(subset=["Conc", "Uncen", "Q"])[["Conc", "Uncen", "Q"]].copy()

    min_observations = 30
    if len(df_wq) < min_observations:
        raise ValueError(
            f"insufficient concurrent WQ-Q observations (found {len(df_wq)}, required >= {min_observations})"
        )

    df_wq["Uncen"] = df_wq["Uncen"].astype(int)
    return df_q, df_wq, df


def append_to_report(report_file_path: Path, solute: str, message: str) -> None:
    """Appends a single skipped station record to report.txt."""
    with report_file_path.open("a", encoding="utf-8") as f:
        f.write(f"[{solute}] {message}\n")


def append_to_summary_json(
    summary_file_path: Path, gauge_id: str, record: dict
) -> None:
    """Reads, updates, and atomically rewrites the summary JSON after each successful station."""
    current_summary = {}
    if summary_file_path.exists():
        try:
            with summary_file_path.open("r", encoding="utf-8") as f:
                current_summary = json.load(f)
        except Exception:
            pass

    current_summary[gauge_id] = record

    with summary_file_path.open("w", encoding="utf-8") as f:
        json.dump(current_summary, f, indent=4)


def calculate_diagnostics(df_wq: pd.DataFrame, df_kalman: pd.DataFrame) -> dict:
    """Computes Flux Bias, SD Ratio, RMSE, and R2."""
    default_metrics = {
        "d_fluxbias": None,
        "d_ratio": None,
        "rmse_base": None,
        "r2_base": None,
        "rmse_kalman": None,
        "r2_kalman": None,
    }

    obs = df_wq[["Conc", "Q"]].rename(columns={"Conc": "C_obs", "Q": "Q_obs"})

    if "ConcHat" not in df_kalman.columns or "ConcKalman" not in df_kalman.columns:
        return default_metrics

    preds = df_kalman[["ConcHat", "ConcKalman"]].rename(
        columns={"ConcHat": "C_sim_base", "ConcKalman": "C_sim_kalman"}
    )

    merged = obs.join(preds).dropna()

    if len(merged) < 2:
        return default_metrics

    # --- 1. Flux Bias (D_fluxbias) ---
    L_sim_WRTDS = np.sum(merged["C_sim_base"] * merged["Q_obs"])
    L_obs = np.sum(merged["C_obs"] * merged["Q_obs"])
    d_fluxbias = (
        ((L_sim_WRTDS - L_obs) / L_sim_WRTDS) * 100.0 if L_sim_WRTDS != 0 else None
    )

    # --- 2. Ratio of Standard Deviations (D_ratio) ---
    std_obs = np.std(obs["C_obs"].dropna(), ddof=1)
    std_kalman = (
        np.std(df_kalman["C_sim_kalman"].dropna(), ddof=1)
        if "C_sim_kalman" in df_kalman.columns
        else np.std(preds["C_sim_kalman"].dropna(), ddof=1)
    )
    d_ratio = (std_obs / std_kalman) if std_kalman != 0 else None

    # --- 3. RMSE and R2 Helper ---
    def get_rmse_r2(o, p):
        res = o - p
        rmse = np.sqrt(np.mean(res**2))
        ss_res = np.sum(res**2)
        ss_tot = np.sum((o - np.mean(o)) ** 2)
        r2 = 1.0 - (ss_res / ss_tot) if ss_tot > 0 else None
        return float(rmse), float(r2) if r2 is not None else None

    rmse_base, r2_base = get_rmse_r2(
        merged["C_obs"].to_numpy(), merged["C_sim_base"].to_numpy()
    )
    rmse_kalman, r2_kalman = get_rmse_r2(
        merged["C_obs"].to_numpy(), merged["C_sim_kalman"].to_numpy()
    )

    return {
        "d_fluxbias": round(float(d_fluxbias), 4) if d_fluxbias is not None else None,
        "d_ratio": round(float(d_ratio), 4) if d_ratio is not None else None,
        "rmse_base": round(rmse_base, 4) if rmse_base is not None else None,
        "r2_base": round(r2_base, 4) if r2_base is not None else None,
        "rmse_kalman": round(rmse_kalman, 4) if rmse_kalman is not None else None,
        "r2_kalman": round(r2_kalman, 4) if r2_kalman is not None else None,
    }


def check_annual_mean_below_max_obs(df_kalman: pd.DataFrame) -> list[int]:
    """Returns years (with observations) where mean ConcKalman >= max observed Conc."""
    annual = df_kalman.groupby(df_kalman.index.year).agg(
        mean_kalman=("ConcKalman", "mean"), max_obs=("ConcObs", "max")
    )
    annual = annual.dropna(subset=["max_obs"])
    return [int(y) for y in annual.index[annual["mean_kalman"] >= annual["max_obs"]]]


def process_station(
    file_path: Path, out_csv_path: Path, metadata_dict: dict, gauge_id: str
) -> tuple[dict, bool]:
    """Handles the core loading, fitting, filtering, and metric calculation for a single station."""

    df_q, df_wq, df_raw = load_csv(file_path)
    df_q.index = pd.to_datetime(df_q.index).normalize()
    df_wq.index = pd.to_datetime(df_wq.index).normalize()
    df_wq = df_wq.loc[df_wq.index.isin(df_q.index)]
    df_q = df_q.loc[df_wq.index.min() : df_wq.index.max()]

    # Fit and Filter
    with silence_inner_tqdm():
        model = WRTDS(
            window_time=7.0,
            window_discharge=2.0,
            window_season=0.5,
            min_num_obs=30,
            min_num_uncen=30,
        )
        model.fit(df_wq, df_q)
        df_base = model.predict(df_q)

        kalman = WRTDSK(
            base_model=model,
            rho=0.9,
            niter=100,
            seed=42,
        )
        df_kalman = kalman.filter(df_wq, df_q)

    # Attach columns of other DataFrames to df_kalman for saving
    df_kalman["ConcObs"] = df_wq["Conc"]
    df_kalman["Uncen"] = df_wq["Uncen"]
    df_kalman["ConcHat"] = df_base["ConcHat"]

    # Sort the columns of df_kalman before saving
    col_order = [
        "DecYear",
        "Q",
        "LogQ",
        "ConcObs",
        "Uncen",
        "yHat",
        "SE",
        "ConcHat",
        "ConcKalman",
    ]
    df_kalman = df_kalman[col_order]

    # Generate sampling statistics and trim timeline
    conc_series = df_raw["Conc"].dropna()
    if not conc_series.empty:
        years = conc_series.index.year
        min_year, max_year = int(years.min()), int(years.max())
        record_range = f"{min_year}-{max_year}"
        median_obs_per_year = float(conc_series.groupby(years).count().median())
        df_kalman = df_kalman.loc[f"{min_year}-01-01" : f"{max_year}-12-31"]
    else:
        record_range = "N/A"
        median_obs_per_year = 0.0

    # Compute Daily Loads
    df_kalman["Load"] = (
        df_kalman["Q"] * df_kalman["ConcKalman"] * SECONDS_PER_DAY_KG_CONV
    )

    annual_loads = df_kalman["Load"].resample("YE").sum()
    annual_loads_dict = {
        str(year): round(val, 3)
        for year, val in zip(annual_loads.index.year, annual_loads)
    }

    # Save to disk
    df_kalman.to_csv(out_csv_path, date_format="%Y-%m-%d")

    # Diagnostics
    metrics = calculate_diagnostics(df_wq, df_kalman)

    # Informational only: not part of is_poor_fit
    years_mean_above_max_obs = check_annual_mean_below_max_obs(df_kalman)

    d_flux = metrics.get("d_fluxbias")
    d_rat = metrics.get("d_ratio")

    # Updated Poor Fit Logic: rat < 0.5 or rat > 1.5
    is_poor_fit = False
    if d_flux is not None and abs(d_flux) > 10.0:
        is_poor_fit = True
    if d_rat is not None and (d_rat < 0.5 or d_rat > 1.5):
        is_poor_fit = True

    # Assemble Record
    st_meta = metadata_dict.get(gauge_id, {})
    station_record = {
        "location_id": st_meta.get("location_id", gauge_id),
        "name": st_meta.get("name", "Unknown"),
        "latitude": st_meta.get("latitude"),
        "longitude": st_meta.get("longitude"),
        "crs": st_meta.get("crs"),
        "years_record": record_range,
        "median_obs_per_year": median_obs_per_year,
        "d_fluxbias": metrics["d_fluxbias"],
        "d_ratio": metrics["d_ratio"],
        "rmse_base": metrics["rmse_base"],
        "r2_base": metrics["r2_base"],
        "rmse_kalman": metrics["rmse_kalman"],
        "r2_kalman": metrics["r2_kalman"],
        "years_mean_above_max_obs": years_mean_above_max_obs,
        "annual_load_kg": annual_loads_dict,
    }

    return station_record, is_poor_fit


def log_mean_above_max_obs(
    report_file_path: Path, solute: str, gauge_id: str, station_record: dict
) -> None:
    """Logs years where the annual mean ConcKalman is not below the max observation."""
    years = station_record.get("years_mean_above_max_obs")
    if years:
        append_to_report(
            report_file_path,
            solute,
            f"Station {gauge_id} (Warning): annual mean ConcKalman >= max observed Conc "
            f"in years {', '.join(map(str, years))}",
        )


def main():
    parser = argparse.ArgumentParser(
        description="Run WRTDS and WRTDS-K on a specific solute timeseries directory."
    )
    parser.add_argument("ts_dir", type=Path, help="Path to timeseries directory.")
    args = parser.parse_args()

    ts_dir: Path = args.ts_dir
    if not ts_dir.is_dir():
        print(f"Error: Directory '{ts_dir}' does not exist.")
        sys.exit(1)

    solute = ts_dir.name
    path_project = ts_dir.parent.parent
    path_results_base = path_project / "results"
    path_merged = path_project / "merged"

    path_results_base.mkdir(parents=True, exist_ok=True)
    report_file_path = path_results_base / "report.txt"

    if not report_file_path.exists():
        with report_file_path.open("w", encoding="utf-8") as f:
            f.write(
                "=" * 60
                + "\nWRTDS-Kalman Processing: Skipped Stations Report\n"
                + "=" * 60
                + "\n\n"
            )

    files_ts = sorted(ts_dir.glob("*.csv"))[:10]
    if not files_ts:
        print(f"No CSV files found in '{ts_dir}'. Exiting.")
        sys.exit(0)

    out_solute_dir = path_results_base / solute
    out_solute_dir.mkdir(parents=True, exist_ok=True)

    metadata_dict = {}
    metadata_file = path_merged / f"daily-concentration_{solute}.json"
    if metadata_file.exists():
        with metadata_file.open("r", encoding="utf-8") as f:
            metadata_dict = json.load(f)

    summary_path = path_results_base / f"summary_{solute}.json"
    existing_summary_ids = set()
    if summary_path.exists():
        try:
            with summary_path.open("r", encoding="utf-8") as f:
                existing_summary_ids = set(json.load(f).keys())
        except Exception:
            pass

    total_stations = len(files_ts)
    discarded_count = 0
    poor_fit_count = 0

    pbar = tqdm(
        files_ts,
        desc=f"Processing {solute:<16}",
        unit="station",
        ascii=True,
        dynamic_ncols=True,
    )

    for file_path in pbar:
        gauge_id = file_path.stem
        out_csv_path = out_solute_dir / f"{gauge_id}.csv"

        try:
            # Skip heavy processing if CSV exists
            if out_csv_path.exists() and out_csv_path.stat().st_size > 0:
                if gauge_id not in existing_summary_ids:
                    # File exists but isn't in JSON, reconstruct the record
                    station_record, is_poor_fit = process_station(
                        file_path, out_csv_path, metadata_dict, gauge_id
                    )
                    append_to_summary_json(summary_path, gauge_id, station_record)
                    log_mean_above_max_obs(
                        report_file_path, solute, gauge_id, station_record
                    )
                    existing_summary_ids.add(gauge_id)
                    if is_poor_fit:
                        poor_fit_count += 1
                else:
                    # File exists and IS in JSON, just tally the poor fit count
                    with summary_path.open("r", encoding="utf-8") as f:
                        cached_metrics = json.load(f).get(gauge_id, {})
                        d_flux = cached_metrics.get("d_fluxbias")
                        d_rat = cached_metrics.get("d_ratio")
                        if (d_flux is not None and abs(d_flux) > 10.0) or (
                            d_rat is not None and (d_rat < 0.5 or d_rat > 1.5)
                        ):
                            poor_fit_count += 1
                continue

            # Full processing pipeline
            station_record, is_poor_fit = process_station(
                file_path, out_csv_path, metadata_dict, gauge_id
            )
            append_to_summary_json(summary_path, gauge_id, station_record)
            log_mean_above_max_obs(report_file_path, solute, gauge_id, station_record)
            existing_summary_ids.add(gauge_id)
            if is_poor_fit:
                poor_fit_count += 1

        except ValueError as e:
            discarded_count += 1
            append_to_report(report_file_path, solute, f"Station {gauge_id}: {e}")
        except Exception as e:
            discarded_count += 1
            append_to_report(
                report_file_path, solute, f"Station {gauge_id} (Unexpected error): {e}"
            )

    summary_report = (
        f"\n{'-' * 60}\n"
        f"RUN SUMMARY FOR: {solute.upper()}\n"
        f"{'-' * 60}\n"
        f"{'Total stations (CSV files)':<50}: {total_stations}\n"
        f"{'Discarded due to errors':<50}: {discarded_count}\n"
        f"{'Poor fit (|bias| > 10% or ratio outside 0.5-1.5)':<50}: {poor_fit_count}\n"
        f"{'Valid / Reliable stations':<50}: {total_stations - discarded_count - poor_fit_count}\n"
        f"{'-' * 60}\n"
    )

    with report_file_path.open("a", encoding="utf-8") as f:
        f.write(summary_report)

    print(summary_report)


if __name__ == "__main__":
    main()
