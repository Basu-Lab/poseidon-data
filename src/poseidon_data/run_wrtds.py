"""
Run WRTDS and WRTDS-K on a specific solute timeseries directory.
Computes daily loads and diagnostics (Flux Bias, SD Ratio, RMSE, R2).

Usage
-----
    uv run python src/poseidon_data/run_wrtds.py <path_to_timeseries_solute_dir>
    uv run python src/poseidon_data/run_wrtds.py <path_to_timeseries_solute_dir>/<station_id>.csv
    uv run python src/poseidon_data/run_wrtds.py <path_to_timeseries_solute_dir> --no-expansion

Stations with cached results are skipped when a directory is passed. A single station CSV
is always re-fitted, and its record in summary_<solute>.json and results CSV are overwritten.

By default the WRTDS windows are expanded at grid nodes with too few observations. With
--no-expansion they are kept fixed (such nodes are NaN) and the outputs are written to
results_no-expansion/ instead of results/, so the cached default results are not reused.

Example
-------
    uv run python src/poseidon_data/run_wrtds.py data/consolidated/2026-10-07/timeseries/nitrate
    uv run python src/poseidon_data/run_wrtds.py data/consolidated/2026-10-07/timeseries/nitrate/12345.csv
"""

import argparse
import json
import sys
import time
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
MIN_OBSERVATIONS = 30

RESULTS_DIR = "results"
RESULTS_DIR_NO_EXPANSION = "results_no-expansion"

# Poor-fit thresholds
MAX_ABS_FLUX_BIAS = 10.0  # percent
D_RATIO_RANGE = (0.5, 1.5)

OUTPUT_COLUMNS = [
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


# =============================================================================
# I/O helpers
# =============================================================================


@contextmanager
def silence_inner_tqdm():
    """Silences internal tqdm bars called inside third-party libraries."""
    original_init = tqdm_module.tqdm.__init__

    def silent_init(self, *args, **kwargs):
        kwargs["disable"] = True
        original_init(self, *args, **kwargs)

    with patch.object(tqdm_module.tqdm, "__init__", silent_init):
        yield


def read_json(path: Path) -> dict:
    """Reads a JSON file, returning an empty dict if missing or unreadable."""
    if not path.exists():
        return {}
    try:
        with path.open("r", encoding="utf-8") as f:
            return json.load(f)
    except Exception:
        return {}


def write_json(path: Path, data: dict) -> None:
    with path.open("w", encoding="utf-8") as f:
        json.dump(data, f, indent=4)


def append_to_report(report_file_path: Path, solute: str, message: str) -> None:
    with report_file_path.open("a", encoding="utf-8") as f:
        f.write(f"[{solute}] {message}\n")


def load_station(file_path: Path) -> tuple[pd.DataFrame, pd.DataFrame, pd.Series]:
    """
    Loads a station CSV and returns:
    - df_q:  daily discharge, restricted to the period with WQ samples
    - df_wq: WQ samples with concurrent discharge
    - conc:  all raw concentration observations (for sampling statistics)
    """
    df = pd.read_csv(file_path, index_col="Date", parse_dates=["Date"])
    df.index = pd.to_datetime(df.index).normalize()

    df_q = df[["Q"]].dropna()
    df_wq = df[["Conc", "Uncen", "Q"]].dropna()

    if len(df_wq) < MIN_OBSERVATIONS:
        raise ValueError(
            f"insufficient concurrent WQ-Q observations "
            f"(found {len(df_wq)}, required >= {MIN_OBSERVATIONS})"
        )

    df_wq["Uncen"] = df_wq["Uncen"].astype(int)
    df_q = df_q.loc[df_wq.index.min() : df_wq.index.max()]
    return df_q, df_wq, df["Conc"].dropna()


# =============================================================================
# Model fitting
# =============================================================================


def build_wrtds(allow_expansion: bool = True) -> WRTDS:
    """Returns an unfitted WRTDS model with the pipeline's window settings."""
    return WRTDS(
        window_time=7.0,
        window_discharge=2.0,
        window_season=0.5,
        min_num_obs=MIN_OBSERVATIONS,
        min_num_uncen=MIN_OBSERVATIONS,
        allow_expansion=allow_expansion,
    )


def fit_models(
    df_wq: pd.DataFrame, df_q: pd.DataFrame, allow_expansion: bool = True
) -> pd.DataFrame:
    """Fits WRTDS and WRTDS-K; returns daily predictions with observations attached."""
    with silence_inner_tqdm():
        model = build_wrtds(allow_expansion)
        model.fit(df_wq, df_q)
        df_base = model.predict(df_q)

        kalman = WRTDSK(base_model=model, rho=0.9, niter=100, seed=42)
        df_daily = kalman.filter(df_wq, df_q)

    df_daily["ConcObs"] = df_wq["Conc"]
    df_daily["Uncen"] = df_wq["Uncen"]
    df_daily["ConcHat"] = df_base["ConcHat"]
    return df_daily[OUTPUT_COLUMNS]


# =============================================================================
# Metrics and diagnostics
# =============================================================================


def _round(value: float | None, digits: int = 4) -> float | None:
    return round(float(value), digits) if value is not None else None


def _rmse_r2(obs: np.ndarray, sim: np.ndarray) -> tuple[float, float | None]:
    res = obs - sim
    rmse = np.sqrt(np.mean(res**2))
    ss_tot = np.sum((obs - np.mean(obs)) ** 2)
    r2 = 1.0 - np.sum(res**2) / ss_tot if ss_tot > 0 else None
    return rmse, r2


def calculate_diagnostics(df_wq: pd.DataFrame, df_daily: pd.DataFrame) -> dict:
    """Computes Flux Bias, SD Ratio, RMSE, and R2 against the WQ observations."""
    merged = df_wq[["Conc", "Q"]].join(df_daily[["ConcHat", "ConcKalman"]]).dropna()
    if len(merged) < 2:
        return dict.fromkeys(
            [
                "d_fluxbias",
                "d_ratio",
                "rmse_base",
                "r2_base",
                "rmse_kalman",
                "r2_kalman",
            ]
        )

    c_obs = merged["Conc"].to_numpy()

    # Flux bias of the base WRTDS model (percent)
    load_sim = np.sum(merged["ConcHat"] * merged["Q"])
    load_obs = np.sum(merged["Conc"] * merged["Q"])
    d_fluxbias = (load_sim - load_obs) / load_sim * 100.0 if load_sim != 0 else None

    # Ratio of standard deviations: all observations vs. all daily WRTDS-K values
    std_obs = np.std(df_wq["Conc"], ddof=1)
    std_kalman = np.std(df_daily["ConcKalman"].dropna(), ddof=1)
    d_ratio = std_obs / std_kalman if std_kalman != 0 else None

    rmse_base, r2_base = _rmse_r2(c_obs, merged["ConcHat"].to_numpy())
    rmse_kalman, r2_kalman = _rmse_r2(c_obs, merged["ConcKalman"].to_numpy())

    return {
        "d_fluxbias": _round(d_fluxbias),
        "d_ratio": _round(d_ratio),
        "rmse_base": _round(rmse_base),
        "r2_base": _round(r2_base),
        "rmse_kalman": _round(rmse_kalman),
        "r2_kalman": _round(r2_kalman),
    }


def is_poor_fit(metrics: dict) -> bool:
    d_flux = metrics.get("d_fluxbias")
    d_rat = metrics.get("d_ratio")
    lo, hi = D_RATIO_RANGE
    bad_flux = d_flux is not None and abs(d_flux) > MAX_ABS_FLUX_BIAS
    bad_ratio = d_rat is not None and not (lo <= d_rat <= hi)
    return bad_flux or bad_ratio


def years_mean_above_max_obs(df_daily: pd.DataFrame) -> str:
    """Comma-separated years (with observations) where mean ConcKalman >= max observed Conc."""
    annual = df_daily.groupby(df_daily.index.year).agg(
        mean_kalman=("ConcKalman", "mean"), max_obs=("ConcObs", "max")
    )
    annual = annual.dropna(subset=["max_obs"])
    return ",".join(str(y) for y in annual.index[annual["mean_kalman"] >= annual["max_obs"]])


# =============================================================================
# Station pipeline
# =============================================================================


def process_station(
    file_path: Path,
    out_csv_path: Path,
    st_meta: dict,
    q_station_id: str | None,
    allow_expansion: bool = True,
) -> dict:
    """Loads, fits, computes loads and diagnostics for one station; returns its record."""
    # 1. Load
    df_q, df_wq, conc_raw = load_station(file_path)

    # 2. Fit models
    df_daily = fit_models(df_wq, df_q, allow_expansion)

    # 3. Trim to full calendar years of the sampling record
    years = conc_raw.index.year
    min_year, max_year = int(years.min()), int(years.max())
    df_daily = df_daily.loc[f"{min_year}-01-01" : f"{max_year}-12-31"].copy()

    # 4. Daily and annual loads
    df_daily["Load"] = df_daily["Q"] * df_daily["ConcKalman"] * SECONDS_PER_DAY_KG_CONV
    annual_loads = df_daily["Load"].resample("YE").sum()

    df_daily.to_csv(out_csv_path, date_format="%Y-%m-%d")

    # 5. Diagnostics & Status Check
    metrics = calculate_diagnostics(df_wq, df_daily)
    status = "rejected" if is_poor_fit(metrics) else "accepted"

    return {
        "location_id": st_meta.get("location_id", file_path.stem),
        "name": st_meta.get("name", "Unknown"),
        "latitude": st_meta.get("latitude"),
        "longitude": st_meta.get("longitude"),
        "crs": st_meta.get("crs"),
        "Q_station_id": q_station_id,
        "years_record": f"{min_year}-{max_year}",
        "median_obs_per_year": float(conc_raw.groupby(years).count().median()),
        **metrics,
        "status": status,
        # Informational only: not part of is_poor_fit
        "years_mean_above_max_obs": years_mean_above_max_obs(df_daily),
        "annual_load_kg": {
            str(ts.year): round(val, 3) for ts, val in annual_loads.items()
        },
    }


# =============================================================================
# Main
# =============================================================================


def main():
    parser = argparse.ArgumentParser(
        description="Run WRTDS and WRTDS-K on a specific solute timeseries directory."
    )
    parser.add_argument(
        "ts_path",
        type=Path,
        help="Path to a timeseries solute directory, or to a single station CSV in one "
        "(always re-fitted, overwriting its cached results).",
    )
    parser.add_argument(
        "--no-expansion",
        action="store_true",
        help="Keep the WRTDS windows fixed instead of expanding them at grid nodes with "
        f"too few observations. Outputs go to '{RESULTS_DIR_NO_EXPANSION}/'.",
    )
    args = parser.parse_args()
    allow_expansion = not args.no_expansion

    ts_path: Path = args.ts_path
    single_station = ts_path.is_file() and ts_path.suffix == ".csv"
    if single_station:
        ts_dir = ts_path.parent
        files_ts = [ts_path]
    elif ts_path.is_dir():
        ts_dir = ts_path
        files_ts = sorted(ts_dir.glob("*.csv"))
        if not files_ts:
            print(f"No CSV files found in '{ts_dir}'. Exiting.")
            sys.exit(0)
    else:
        print(f"Error: '{ts_path}' is not a directory or a station CSV file.")
        sys.exit(1)

    # Paths
    solute = ts_dir.name
    path_project = ts_dir.parent.parent
    path_results = path_project / (
        RESULTS_DIR if allow_expansion else RESULTS_DIR_NO_EXPANSION
    )
    out_solute_dir = path_results / solute
    out_solute_dir.mkdir(parents=True, exist_ok=True)

    report_path = path_results / "report.txt"
    summary_path = path_results / f"summary_{solute}.json"
    metadata_path = path_project / "merged" / f"daily-concentration_{solute}.json"
    colocation_path = path_project / "gis" / "colocation-map_final.json"

    if not report_path.exists():
        banner = "=" * 60
        report_path.write_text(
            f"{banner}\nWRTDS-Kalman Processing: Skipped Stations Report\n{banner}\n\n",
            encoding="utf-8",
        )

    metadata = read_json(metadata_path)
    summary = read_json(summary_path)

    colocation_map = read_json(colocation_path)
    if not colocation_map:
        print(f"Error: Co-location map '{colocation_path}' is missing or empty.")
        sys.exit(1)

    # Ensure existing cached records also contain the status and Q station fields
    updated = False
    for gauge_id, record in summary.items():
        if "status" not in record:
            record["status"] = "rejected" if is_poor_fit(record) else "accepted"
            updated = True
        q_station_id = colocation_map.get(gauge_id)
        if record.get("Q_station_id", object()) != q_station_id:
            record["Q_station_id"] = q_station_id
            updated = True
    if updated:
        write_json(summary_path, summary)

    discarded_count = 0
    poor_fit_count = 0

    start_time = time.perf_counter()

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

        # Reuse cached results if both the output CSV and summary record exist
        # (a single station passed explicitly is always re-fitted)
        is_cached = (
            not single_station
            and out_csv_path.exists()
            and out_csv_path.stat().st_size > 0
            and gauge_id in summary
        )
        if is_cached:
            poor_fit_count += is_poor_fit(summary[gauge_id])
            continue

        try:
            record = process_station(
                file_path,
                out_csv_path,
                metadata.get(gauge_id, {}),
                colocation_map.get(gauge_id),
                allow_expansion,
            )
        except Exception as e:
            discarded_count += 1
            label = "" if isinstance(e, ValueError) else " (Unexpected error)"
            message = f"Station {gauge_id}{label}: {e}"
            append_to_report(report_path, solute, message)
            if single_station:
                print(f"{message}\nExisting results for {gauge_id} (if any) were kept.")
            continue

        summary[gauge_id] = record
        write_json(summary_path, summary)
        poor_fit_count += is_poor_fit(record)

        if record["years_mean_above_max_obs"]:
            append_to_report(
                report_path,
                solute,
                f"Station {gauge_id} (Warning): annual mean ConcKalman >= "
                f"max observed Conc in years {record['years_mean_above_max_obs']}",
            )

    elapsed_time = time.perf_counter() - start_time

    total_stations = len(files_ts)
    valid_count = total_stations - discarded_count - poor_fit_count
    summary_report = (
        f"\n{'-' * 60}\n"
        f"RUN SUMMARY FOR: {solute.upper()}"
        f"{'' if allow_expansion else ' (no window expansion)'}\n"
        f"{'-' * 60}\n"
        f"{'Total stations (CSV files)':<50}: {total_stations}\n"
        f"{'Discarded due to errors':<50}: {discarded_count}\n"
        f"{'Poor fit (|bias| > 10% or ratio outside 0.5-1.5)':<50}: {poor_fit_count}\n"
        f"{'Valid / Reliable stations':<50}: {valid_count}\n"
        f"{'Total fitting time':<50}: {int(elapsed_time)} s\n"
        f"{'-' * 60}\n"
    )

    with report_path.open("a", encoding="utf-8") as f:
        f.write(summary_report)

    print(summary_report)


if __name__ == "__main__":
    main()
