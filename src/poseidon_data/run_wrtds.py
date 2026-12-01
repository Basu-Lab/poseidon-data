"""
Run WRTDS and WRTDS-K on a specific solute timeseries directory.
Computes daily loads and diagnostics (Flux Bias, SD Ratio, RMSE, R2).

Usage
-----
    uv run python src/poseidon_data/run_wrtds.py <path_to_timeseries_solute_dir>
    uv run python src/poseidon_data/run_wrtds.py <path_to_timeseries_solute_dir>/<station_id>.csv
    uv run python src/poseidon_data/run_wrtds.py <path_to_timeseries_solute_dir> --no-expansion
    uv run python src/poseidon_data/run_wrtds.py <path_to_timeseries_solute_dir> --workers 8

Stations are fitted in parallel with --workers (one process per station). Workers only
fit; the main process writes the summary, the report and the progress bar, so logs stay
in one place.

Stations with cached results are skipped when a directory is passed. A single station CSV
is always re-fitted, and its record in summary_<solute>.json and results CSV are overwritten.

A station is discarded (error) when the fit has no predictions at the observation dates, so
the flux bias is undefined; its stale results, if any, are removed. A fit is rejected when
|flux bias| > 10%; the SD ratio (d_ratio) is reported as a metric only. `years_record` spans
the years of the WQ samples with concurrent Q. Years where the annual mean ConcKalman >= the
maximum observed Conc are listed in `years_rejected` and get no monthly or annual load.
Monthly loads are computed only for months with > 10 days of valid load predictions (and
streamflow), scaled to the full month (`mean(Load) * days_in_month`). Annual loads are
computed only for non-rejected years with > 9 valid months, scaled to 12 months
(`mean(monthly_load) * 12`). Per-year missing-day counts are stored as dicts with the same
year keys as `annual_load_kg`: `years_incomplete` (days without a load prediction, including
days missing flow) and `annual_days_missing_flow` (days without streamflow). The summary is
written as JSON and, without the per-year dicts, as summary_<solute>.csv.

By default the WRTDS windows are expanded at grid nodes with too few observations. With
--no-expansion they are kept fixed (such nodes are NaN) and the outputs are written to
results_no-expansion/ instead of results/, so the cached default results are not reused.

Example
-------
    uv run python src/poseidon_data/run_wrtds.py data/consolidated/2026-10-07/timeseries/nitrate
    uv run python src/poseidon_data/run_wrtds.py data/consolidated/2026-10-07/timeseries/nitrate/12345.csv
"""

import argparse
import calendar
import json
import sys
import time
import warnings
from collections.abc import Iterator
from concurrent.futures import ProcessPoolExecutor, as_completed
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
MIN_DAYS_PER_MONTH = 10  # strictly > 10 days with valid load prediction
MIN_MONTHS_PER_YEAR = 9  # strictly > 9 valid months for an annual load

RESULTS_DIR = "results"
RESULTS_DIR_NO_EXPANSION = "results_no-expansion"

# Poor-fit threshold
MAX_ABS_FLUX_BIAS = 10.0  # percent

# Per-year dict fields written to summary JSON only (dropped from summary CSV)
SUMMARY_JSON_ONLY_FIELDS = {"years_incomplete"}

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


def write_summary(json_path: Path, summary: dict) -> None:
    """Writes the summary JSON and the same records, without per-year dict fields, as CSV.

    Records are sorted by station ID, so the output does not depend on the order in
    which parallel fits finish.
    """
    summary = dict(sorted(summary.items()))
    write_json(json_path, summary)
    df = pd.DataFrame.from_dict(summary, orient="index")
    df = df.drop(
        columns=[
            c
            for c in df.columns
            if c.startswith("annual_") or c in SUMMARY_JSON_ONLY_FIELDS
        ]
    )
    df.to_csv(json_path.with_suffix(".csv"), index=False)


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
    if value is None or not np.isfinite(value):
        return None
    return round(float(value), digits)


def _rmse(obs: np.ndarray, sim: np.ndarray) -> float:
    return float(np.sqrt(np.mean((obs - sim) ** 2)))


def _r2(obs: np.ndarray, sim: np.ndarray) -> float | None:
    ss_tot = float(np.sum((obs - np.mean(obs)) ** 2))
    if ss_tot <= 0:
        return None
    return float(1.0 - np.sum((obs - sim) ** 2) / ss_tot)


def calculate_diagnostics(df_wq: pd.DataFrame, df_daily: pd.DataFrame) -> dict:
    """Computes Flux Bias, SD Ratio, linear RMSE, and log-space R2 (conc & flux)."""
    merged = (
        df_wq[["Conc", "Q"]]
        .join(df_daily[["LogQ", "yHat", "ConcHat", "ConcKalman"]])
        .dropna()
    )
    if len(merged) < 2:
        return dict.fromkeys(
            [
                "d_fluxbias",
                "d_ratio",
                "rmse_base",
                "r2_conc_base",
                "r2_flux_base",
                "rmse_kalman",
                "r2_conc_kalman",
                "r2_flux_kalman",
            ]
        )

    c_obs = merged["Conc"].to_numpy()
    c_base = merged["ConcHat"].to_numpy()
    c_kalman = merged["ConcKalman"].to_numpy()
    q_obs = merged["Q"].to_numpy()

    # Flux bias of the base WRTDS model (percent)
    load_sim = np.sum(c_base * q_obs)
    load_obs = np.sum(c_obs * q_obs)
    d_fluxbias = (load_sim - load_obs) / load_sim * 100.0 if load_sim != 0 else None

    # Ratio of standard deviations: all observations vs. all daily WRTDS-K values
    std_obs = np.std(df_wq["Conc"], ddof=1)
    std_kalman = np.std(df_daily["ConcKalman"].dropna(), ddof=1)
    d_ratio = std_obs / std_kalman if std_kalman != 0 else None

    # Linear-space concentration RMSE (mg/L)
    rmse_base = _rmse(c_obs, c_base)
    rmse_kalman = _rmse(c_obs, c_kalman)

    # Log-space R2 on concentration and flux (matching EGRET's convention:
    # base WRTDS uses yHat; constant unit conversion factor cancels in log space)
    log_q = merged["LogQ"].to_numpy()
    y_hat = merged["yHat"].to_numpy()

    r2_conc_base = r2_flux_base = None
    pos_obs = c_obs > 0
    if np.count_nonzero(pos_obs) >= 2:
        ln_c_obs = np.log(c_obs[pos_obs])
        ln_f_obs = ln_c_obs + log_q[pos_obs]
        r2_conc_base = _r2(ln_c_obs, y_hat[pos_obs])
        r2_flux_base = _r2(ln_f_obs, y_hat[pos_obs] + log_q[pos_obs])

    r2_conc_kalman = r2_flux_kalman = None
    pos_kal = pos_obs & (c_kalman > 0)
    if np.count_nonzero(pos_kal) >= 2:
        ln_c_obs_k = np.log(c_obs[pos_kal])
        ln_f_obs_k = ln_c_obs_k + log_q[pos_kal]
        ln_c_kalman = np.log(c_kalman[pos_kal])
        r2_conc_kalman = _r2(ln_c_obs_k, ln_c_kalman)
        r2_flux_kalman = _r2(ln_f_obs_k, ln_c_kalman + log_q[pos_kal])

    return {
        "d_fluxbias": _round(d_fluxbias),
        "d_ratio": _round(d_ratio),
        "rmse_base": _round(rmse_base),
        "r2_conc_base": _round(r2_conc_base),
        "r2_flux_base": _round(r2_flux_base),
        "rmse_kalman": _round(rmse_kalman),
        "r2_conc_kalman": _round(r2_conc_kalman),
        "r2_flux_kalman": _round(r2_flux_kalman),
    }


def is_poor_fit(metrics: dict) -> bool:
    d_flux = metrics.get("d_fluxbias")
    return d_flux is not None and abs(d_flux) > MAX_ABS_FLUX_BIAS


def fit_status(metrics: dict) -> tuple[str, str]:
    """Returns the fit status and a short note with the reason when it is rejected."""
    if not is_poor_fit(metrics):
        return "accepted", ""
    return "rejected", (
        f"|flux bias| = {abs(metrics['d_fluxbias']):.2f}% > {MAX_ABS_FLUX_BIAS:g}%"
    )


def compute_monthly_loads(df_daily: pd.DataFrame) -> pd.DataFrame:
    """Computes scaled monthly loads for months with > MIN_DAYS_PER_MONTH predictions.

    Returns a DataFrame with columns:
    `year`, `month`, `load_kg`, `days_missing_pred`, `days_missing_flow`.
    `days_missing_pred` counts all days in the month without a load prediction
    (including days missing flow, so `days_missing_pred >= days_missing_flow`).
    """
    columns = ["year", "month", "load_kg", "days_missing_pred", "days_missing_flow"]
    if df_daily.empty:
        return pd.DataFrame(columns=columns)

    by_month = [df_daily.index.year, df_daily.index.month]
    monthly = pd.DataFrame(
        {
            "mean_load": df_daily["Load"].groupby(by_month).mean(),
            "n_pred": df_daily["Load"].groupby(by_month).count(),
            "n_flow": df_daily["Q"].groupby(by_month).count(),
        }
    )
    monthly = monthly[monthly["n_pred"] > MIN_DAYS_PER_MONTH]
    if monthly.empty:
        return pd.DataFrame(columns=columns)

    monthly = monthly.rename_axis(["year", "month"]).reset_index()
    days_in_month = np.array(
        [
            calendar.monthrange(int(y), int(m))[1]
            for y, m in zip(monthly["year"], monthly["month"])
        ]
    )
    monthly["load_kg"] = (monthly["mean_load"] * days_in_month).round(3)
    monthly["days_missing_pred"] = (days_in_month - monthly["n_pred"]).astype(int)
    monthly["days_missing_flow"] = (days_in_month - monthly["n_flow"]).astype(int)
    return monthly[columns]


def compute_annual_loads(
    df_daily: pd.DataFrame, rejected_years: list[int]
) -> tuple[dict[str, float], dict[str, int], dict[str, int]]:
    """Computes scaled annual loads and missing-day counts for non-rejected years with > 9 valid months.

    Returns `(annual_load_kg, years_incomplete, annual_days_missing_flow)` with identical
    string year keys. `years_incomplete` counts days in the calendar year without a load
    prediction (including days missing flow), and `annual_days_missing_flow` counts days
    without streamflow.
    """
    valid_daily = df_daily[~df_daily.index.year.isin(rejected_years)]
    monthly = compute_monthly_loads(valid_daily)
    if monthly.empty:
        return {}, {}, {}

    by_year = monthly.groupby("year")["load_kg"].agg(count="count", mean="mean")
    by_year = by_year[by_year["count"] > MIN_MONTHS_PER_YEAR]
    if by_year.empty:
        return {}, {}, {}

    n_pred_year = valid_daily["Load"].notna().groupby(valid_daily.index.year).sum()
    n_flow_year = valid_daily["Q"].notna().groupby(valid_daily.index.year).sum()

    annual_load_kg: dict[str, float] = {}
    years_incomplete: dict[str, int] = {}
    annual_days_missing_flow: dict[str, int] = {}

    for year, row in by_year.iterrows():
        y = int(year)
        days_in_year = 366 if calendar.isleap(y) else 365
        key = str(y)
        annual_load_kg[key] = round(float(row["mean"]) * 12.0, 3)
        years_incomplete[key] = int(days_in_year - n_pred_year.get(y, 0))
        annual_days_missing_flow[key] = int(days_in_year - n_flow_year.get(y, 0))

    return annual_load_kg, years_incomplete, annual_days_missing_flow


def years_above_max_obs(df_daily: pd.DataFrame) -> list[int]:
    """Years (with observations) where mean ConcKalman >= max observed Conc."""
    annual = df_daily.groupby(df_daily.index.year).agg(
        mean_kalman=("ConcKalman", "mean"), max_obs=("ConcObs", "max")
    )
    annual = annual.dropna(subset=["max_obs"])
    return [int(y) for y in annual.index[annual["mean_kalman"] >= annual["max_obs"]]]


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

    # 3. Trim to full calendar years of the samples with concurrent Q
    min_year, max_year = int(df_wq.index.year.min()), int(df_wq.index.year.max())
    df_daily = df_daily.loc[f"{min_year}-01-01" : f"{max_year}-12-31"].copy()

    # 4. Daily and annual loads (scaled from valid months; no load for rejected years or <= 9 months)
    df_daily["Load"] = df_daily["Q"] * df_daily["ConcKalman"] * SECONDS_PER_DAY_KG_CONV
    rejected_years = years_above_max_obs(df_daily)
    annual_load_kg, incomplete_years, annual_days_missing_flow = compute_annual_loads(
        df_daily, rejected_years
    )

    # 5. Diagnostics & Status Check (a fit without predictions cannot be evaluated)
    metrics = calculate_diagnostics(df_wq, df_daily)
    if metrics["d_fluxbias"] is None:
        raise ValueError(
            "no WRTDS predictions at the observation dates (flux bias undefined)"
        )
    status, status_note = fit_status(metrics)

    df_daily.to_csv(out_csv_path, date_format="%Y-%m-%d")

    return {
        "location_id": st_meta.get("location_id", file_path.stem),
        "name": st_meta.get("name", "Unknown"),
        "latitude": st_meta.get("latitude"),
        "longitude": st_meta.get("longitude"),
        "crs": st_meta.get("crs"),
        "Q_station_id": q_station_id,
        "years_record": f"{min_year}-{max_year}",
        "median_obs_per_year": float(conc_raw.groupby(conc_raw.index.year).count().median()),
        "num_obs": len(df_wq),
        "num_uncen": int(df_wq["Uncen"].sum()),
        **metrics,
        "status": status,
        "status_note": status_note,
        "years_rejected": ",".join(str(y) for y in rejected_years),
        "annual_load_kg": annual_load_kg,
        "years_incomplete": incomplete_years,
        "annual_days_missing_flow": annual_days_missing_flow,
    }


def fit_station(file_path: Path, *args) -> tuple[str, dict | None, str | None]:
    """Runs process_station and returns (gauge_id, record, error message).

    Errors are returned instead of raised so that a worker process never writes to the
    console or the report; the main process does all the logging.
    """
    gauge_id = file_path.stem
    try:
        return gauge_id, process_station(file_path, *args), None
    except Exception as e:
        label = "" if isinstance(e, ValueError) else " (Unexpected error)"
        return gauge_id, None, f"Station {gauge_id}{label}: {e}"


def run_stations(tasks: list[tuple], workers: int) -> Iterator[tuple]:
    """Yields fit_station results, in completion order when running in parallel."""
    if workers == 1:
        for task in tasks:
            yield fit_station(*task)
        return

    with ProcessPoolExecutor(max_workers=workers) as executor:
        futures = [executor.submit(fit_station, *task) for task in tasks]
        try:
            for future in as_completed(futures):
                yield future.result()
        except BaseException:
            executor.shutdown(wait=False, cancel_futures=True)
            raise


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
    parser.add_argument(
        "-w",
        "--workers",
        type=int,
        default=1,
        help="Number of stations fitted in parallel (default: 1).",
    )
    args = parser.parse_args()
    allow_expansion = not args.no_expansion
    if args.workers < 1:
        parser.error("--workers must be a positive integer.")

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

    # Keep the status and Q station of cached records up to date
    updated = False
    for gauge_id, record in summary.items():
        status, status_note = fit_status(record)
        if (record.get("status"), record.get("status_note")) != (status, status_note):
            record["status"], record["status_note"] = status, status_note
            updated = True
        q_station_id = colocation_map.get(gauge_id)
        if record.get("Q_station_id", object()) != q_station_id:
            record["Q_station_id"] = q_station_id
            updated = True
    if updated:
        write_summary(summary_path, summary)

    discarded_count = 0
    poor_fit_count = 0

    start_time = time.perf_counter()

    # Reuse cached results if both the output CSV and an up-to-date summary record
    # exist (a single station passed explicitly is always re-fitted)
    tasks = []
    for file_path in files_ts:
        gauge_id = file_path.stem
        out_csv_path = out_solute_dir / f"{gauge_id}.csv"
        is_cached = (
            not single_station
            and out_csv_path.exists()
            and out_csv_path.stat().st_size > 0
            and isinstance(summary.get(gauge_id, {}).get("years_incomplete"), dict)
            and "annual_days_missing_flow" in summary.get(gauge_id, {})
            and "r2_flux_base" in summary.get(gauge_id, {})
            and summary[gauge_id].get("d_fluxbias") is not None
        )
        if is_cached:
            poor_fit_count += is_poor_fit(summary[gauge_id])
            continue
        tasks.append(
            (
                file_path,
                out_csv_path,
                metadata.get(gauge_id, {}),
                colocation_map.get(gauge_id),
                allow_expansion,
            )
        )

    # Workers only fit; the summary, report and progress bar are written here
    pbar = tqdm(
        total=len(files_ts),
        initial=len(files_ts) - len(tasks),
        desc=f"Processing {solute:<16}",
        unit="station",
        ascii=True,
        dynamic_ncols=True,
    )
    for gauge_id, record, error in run_stations(tasks, args.workers):
        pbar.update()
        if error:
            discarded_count += 1
            append_to_report(report_path, solute, error)
            if single_station:
                print(f"{error}\nExisting results for {gauge_id} (if any) were kept.")
            elif summary.pop(gauge_id, None) is not None:
                # Drop stale results of a station that now fails
                (out_solute_dir / f"{gauge_id}.csv").unlink(missing_ok=True)
                write_summary(summary_path, summary)
            continue

        summary[gauge_id] = record
        write_summary(summary_path, summary)
        poor_fit_count += is_poor_fit(record)

        if record["years_rejected"]:
            append_to_report(
                report_path,
                solute,
                f"Station {gauge_id} (Warning): annual mean ConcKalman >= max observed "
                f"Conc, no annual load in years {record['years_rejected']}",
            )
    pbar.close()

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
        f"{'Poor fit (|flux bias| > 10%)':<50}: {poor_fit_count}\n"
        f"{'Valid / Reliable stations':<50}: {valid_count}\n"
        f"{'Total fitting time':<50}: {int(elapsed_time)} s (workers: {args.workers})\n"
        f"{'-' * 60}\n"
    )

    with report_path.open("a", encoding="utf-8") as f:
        f.write(summary_report)

    print(summary_report)


if __name__ == "__main__":
    main()
