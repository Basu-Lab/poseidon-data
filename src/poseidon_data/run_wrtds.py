"""
Run WRTDS and WRTDS-K on solute time series to compute daily/annual loads and diagnostics.

Accepts:
- A ``timeseries/<solute>/`` directory,
- A ``timeseries/`` root (or run directory containing ``timeseries/``) to fit all solutes, or
- A single station CSV ``timeseries/<solute>/<station_id>.csv`` (always re-fitted).

Stations are fitted in parallel with ``--workers`` (one process per station). Workers only
fit; the main process handles summary persistence, reports, and progress display.

Caching uses a ``cache_version`` + SHA-256 fingerprint of each station's input CSV so
upstream data changes automatically invalidate stale fits (pass ``--force`` to re-fit all).
When running on a directory, orphaned summary records and result CSVs for removed stations
are pruned automatically. Summary files are written atomically in batches and on exit.

Metadata:
    Maintainer: Manuel Álvarez Chaves

Usage
-----
    uv run python -m poseidon_data.run_wrtds <timeseries_path> [-w N] [--no-expansion] [--force]
"""

import argparse
import calendar
import hashlib
import json
import os
import sys
import time
import warnings
from collections.abc import Callable, Iterator
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from tqdm import tqdm
from wrtds_py import WRTDS, WRTDSK

from poseidon_data.utils.layout import RunLayout

warnings.filterwarnings("ignore", category=UserWarning, module="wrtds_py")

SECONDS_PER_DAY_KG_CONV: float = 86.4  # (1000 L/m^3) * (1 kg / 10^6 mg) * 86400 s/day
MIN_OBSERVATIONS: int = 30
MIN_DAYS_PER_MONTH: int = 10  # strictly > 10 days with valid load prediction
MIN_MONTHS_PER_YEAR: int = 9  # strictly > 9 valid months for an annual load

RESULTS_DIR: str = "results"
RESULTS_DIR_NO_EXPANSION: str = "results_no-expansion"

# Poor-fit threshold
MAX_ABS_FLUX_BIAS: float = 10.0  # percent

# Cache schema version (bump whenever model settings or output schema change)
CACHE_VERSION: int = 2

# Summary flush cadence (batched atomic writes)
FLUSH_EVERY_N: int = 25
FLUSH_INTERVAL_S: float = 10.0

# Fields written to summary JSON only (excluded from summary CSV)
SUMMARY_JSON_ONLY_FIELDS: frozenset[str] = frozenset(
    {"years_incomplete", "cache_version", "input_sha256"}
)

SUMMARY_CSV_COLUMNS: list[str] = [
    "location_id",
    "name",
    "latitude",
    "longitude",
    "crs",
    "Q_station_id",
    "years_record",
    "median_obs_per_year",
    "num_obs",
    "num_uncen",
    "d_fluxbias",
    "d_ratio",
    "rmse_base",
    "r2_conc_base",
    "r2_flux_base",
    "rmse_kalman",
    "r2_conc_kalman",
    "r2_flux_kalman",
    "status",
    "status_note",
    "years_rejected",
]

OUTPUT_COLUMNS: list[str] = [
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


@dataclass(frozen=True)
class WRTDSConfig:
    """Shared WRTDS / WRTDS-K hyperparameters used by run_wrtds and benchmark_egret."""

    window_time: float = 7.0
    window_discharge: float = 2.0
    window_season: float = 0.5
    min_num_obs: int = MIN_OBSERVATIONS
    min_num_uncen: int = MIN_OBSERVATIONS
    allow_expansion: bool = True
    kalman_rho: float = 0.9
    kalman_niter: int = 100
    kalman_seed: int = 42


DEFAULT_WRTDS_CONFIG = WRTDSConfig()


# =============================================================================
# I/O, Hashing & Parallelism Helpers
# =============================================================================


def compute_file_sha256(path: Path) -> str:
    """Return hex SHA-256 digest of ``path`` for cache invalidation."""
    digest = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_json(path: Path) -> dict[str, Any]:
    """Read a JSON file, returning an empty dict if missing or unreadable."""
    if not path.is_file():
        return {}
    try:
        with path.open("r", encoding="utf-8") as fh:
            return json.load(fh)
    except Exception:
        return {}


def write_json_atomic(path: Path, data: dict[str, Any]) -> None:
    """Atomically write ``data`` as indented JSON via temp file + ``os.replace``."""
    tmp = path.with_suffix(path.suffix + ".tmp")
    with tmp.open("w", encoding="utf-8") as fh:
        json.dump(data, fh, indent=4)
    os.replace(tmp, path)


def write_summary(json_path: Path, summary: dict[str, Any]) -> None:
    """Atomically write ``summary_<solute>.json`` and ``.csv`` (without per-year/cache fields)."""
    sorted_summary = dict(sorted(summary.items()))
    write_json_atomic(json_path, sorted_summary)

    csv_path = json_path.with_suffix(".csv")
    tmp_csv = csv_path.with_suffix(".csv.tmp")
    if not sorted_summary:
        pd.DataFrame(columns=SUMMARY_CSV_COLUMNS).to_csv(tmp_csv, index=False)
    else:
        df = pd.DataFrame.from_dict(sorted_summary, orient="index")
        drop_cols = [
            c
            for c in df.columns
            if c.startswith("annual_") or c in SUMMARY_JSON_ONLY_FIELDS
        ]
        df = df.drop(columns=drop_cols)
        df.to_csv(tmp_csv, index=False)
    os.replace(tmp_csv, csv_path)


def append_to_report(report_file_path: Path, solute: str, message: str) -> None:
    with report_file_path.open("a", encoding="utf-8") as fh:
        fh.write(f"[{solute}] {message}\n")


def run_parallel(
    worker_fn: Callable[..., Any],
    tasks: list[tuple[Any, ...]],
    workers: int,
) -> Iterator[Any]:
    """Execute ``worker_fn(*task)`` sequentially or across ``workers`` processes."""
    if workers == 1:
        for task in tasks:
            yield worker_fn(*task)
        return

    with ProcessPoolExecutor(max_workers=workers) as executor:
        futures = [executor.submit(worker_fn, *task) for task in tasks]
        try:
            for future in as_completed(futures):
                yield future.result()
        except BaseException:
            executor.shutdown(wait=False, cancel_futures=True)
            raise


def load_station(file_path: Path) -> tuple[pd.DataFrame, pd.DataFrame, pd.Series]:
    """Load a station CSV and return ``(df_q, df_wq, conc_raw)``.

    - ``df_q``: daily discharge restricted to the period with concurrent WQ samples.
    - ``df_wq``: WQ samples with concurrent discharge (``Uncen`` as int 0/1).
    - ``conc_raw``: all raw concentration observations (for sampling statistics).
    """
    df = pd.read_csv(file_path, index_col="Date", parse_dates=["Date"])
    df.index = pd.to_datetime(df.index).normalize()

    df_q = df[["Q"]].dropna()
    df_wq = df[["Conc", "Uncen", "Q"]].dropna().copy()

    if len(df_wq) < MIN_OBSERVATIONS:
        raise ValueError(
            f"insufficient concurrent WQ-Q observations "
            f"(found {len(df_wq)}, required >= {MIN_OBSERVATIONS})"
        )

    df_wq["Uncen"] = df_wq["Uncen"].astype(int)
    df_q = df_q.loc[df_wq.index.min() : df_wq.index.max()]
    return df_q, df_wq, df["Conc"].dropna()


def is_record_cached(
    record: dict[str, Any] | None,
    out_csv_path: Path,
    input_sha256: str,
    *,
    force: bool = False,
) -> bool:
    """Return True iff the cached station CSV and summary record are fresh and valid."""
    if force or not record:
        return False
    if not out_csv_path.is_file() or out_csv_path.stat().st_size == 0:
        return False
    return (
        record.get("cache_version") == CACHE_VERSION
        and record.get("input_sha256") == input_sha256
        and isinstance(record.get("years_incomplete"), dict)
        and "annual_days_missing_flow" in record
        and "r2_flux_base" in record
        and record.get("d_fluxbias") is not None
    )


# =============================================================================
# Model Fitting
# =============================================================================


def build_wrtds(
    allow_expansion: bool = True,
    *,
    config: WRTDSConfig = DEFAULT_WRTDS_CONFIG,
) -> WRTDS:
    """Return an unfitted WRTDS model with the pipeline's window settings."""
    return WRTDS(
        window_time=config.window_time,
        window_discharge=config.window_discharge,
        window_season=config.window_season,
        min_num_obs=config.min_num_obs,
        min_num_uncen=config.min_num_uncen,
        allow_expansion=allow_expansion,
    )


def fit_models(
    df_wq: pd.DataFrame,
    df_q: pd.DataFrame,
    allow_expansion: bool = True,
    *,
    config: WRTDSConfig = DEFAULT_WRTDS_CONFIG,
) -> pd.DataFrame:
    """Fit WRTDS and WRTDS-K (silently via ``verbose=False``); return daily predictions."""
    model = build_wrtds(allow_expansion, config=config)
    model.fit(df_wq, df_q, verbose=False)
    df_base = model.predict(df_q)

    kalman = WRTDSK(
        base_model=model,
        rho=config.kalman_rho,
        niter=config.kalman_niter,
        seed=config.kalman_seed,
    )
    df_daily = kalman.filter(df_wq, df_q, verbose=False)

    df_daily["ConcObs"] = df_wq["Conc"]
    df_daily["Uncen"] = df_wq["Uncen"]
    df_daily["ConcHat"] = df_base["ConcHat"]
    return df_daily[OUTPUT_COLUMNS]


# =============================================================================
# Metrics, Diagnostics & Loads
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


def calculate_diagnostics(df_wq: pd.DataFrame, df_daily: pd.DataFrame) -> dict[str, float | None]:
    """Compute Flux Bias, SD Ratio, linear RMSE, and log-space R^2 (conc & flux)."""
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

    # Flux bias of base WRTDS model (percent)
    load_sim = float(np.sum(c_base * q_obs))
    load_obs = float(np.sum(c_obs * q_obs))
    d_fluxbias = (load_sim - load_obs) / load_sim * 100.0 if load_sim != 0 else None

    # Ratio of standard deviations: all observations vs all daily WRTDS-K values
    std_obs = float(np.std(df_wq["Conc"], ddof=1))
    std_kalman = float(np.std(df_daily["ConcKalman"].dropna(), ddof=1))
    d_ratio = std_obs / std_kalman if std_kalman != 0 else None

    # Linear-space concentration RMSE (mg/L)
    rmse_base = _rmse(c_obs, c_base)
    rmse_kalman = _rmse(c_obs, c_kalman)

    # Log-space R^2 on concentration and flux (matching EGRET convention)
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


def is_poor_fit(metrics: dict[str, Any]) -> bool:
    d_flux = metrics.get("d_fluxbias")
    return d_flux is not None and abs(d_flux) > MAX_ABS_FLUX_BIAS


def fit_status(metrics: dict[str, Any]) -> tuple[str, str]:
    """Return ``(status, status_note)`` based on ``|d_fluxbias| > MAX_ABS_FLUX_BIAS``."""
    if not is_poor_fit(metrics):
        return "accepted", ""
    return (
        "rejected",
        f"|flux bias| = {abs(metrics['d_fluxbias']):.2f}% > {MAX_ABS_FLUX_BIAS:g}%",
    )


def compute_monthly_loads(df_daily: pd.DataFrame) -> pd.DataFrame:
    """Compute scaled monthly loads for months with > MIN_DAYS_PER_MONTH predictions."""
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
            for y, m in zip(monthly["year"], monthly["month"], strict=True)
        ]
    )
    monthly["load_kg"] = (monthly["mean_load"] * days_in_month).round(3)
    monthly["days_missing_pred"] = (days_in_month - monthly["n_pred"]).astype(int)
    monthly["days_missing_flow"] = (days_in_month - monthly["n_flow"]).astype(int)
    return monthly[columns]


def compute_annual_loads(
    df_daily: pd.DataFrame, rejected_years: list[int]
) -> tuple[dict[str, float], dict[str, int], dict[str, int]]:
    """Compute scaled annual loads and missing-day counts for non-rejected years (> 9 months)."""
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
    """Years (with observations) where annual mean ConcKalman >= max observed Conc."""
    annual = df_daily.groupby(df_daily.index.year).agg(
        mean_kalman=("ConcKalman", "mean"), max_obs=("ConcObs", "max")
    )
    annual = annual.dropna(subset=["max_obs"])
    return [int(y) for y in annual.index[annual["mean_kalman"] >= annual["max_obs"]]]


# =============================================================================
# Station & Solute Pipelines
# =============================================================================


def process_station(
    file_path: Path,
    out_csv_path: Path,
    st_meta: dict[str, Any],
    q_station_id: str | None,
    allow_expansion: bool = True,
    input_sha256: str | None = None,
) -> dict[str, Any]:
    """Load, fit, compute loads/diagnostics, write daily CSV atomically, and return record."""
    file_hash = input_sha256 or compute_file_sha256(file_path)

    df_q, df_wq, conc_raw = load_station(file_path)
    df_daily = fit_models(df_wq, df_q, allow_expansion)

    min_year, max_year = int(df_wq.index.year.min()), int(df_wq.index.year.max())
    df_daily = df_daily.loc[f"{min_year}-01-01" : f"{max_year}-12-31"].copy()

    df_daily["Load"] = df_daily["Q"] * df_daily["ConcKalman"] * SECONDS_PER_DAY_KG_CONV
    rejected_years = years_above_max_obs(df_daily)
    annual_load_kg, incomplete_years, annual_days_missing_flow = compute_annual_loads(
        df_daily, rejected_years
    )

    metrics = calculate_diagnostics(df_wq, df_daily)
    if metrics["d_fluxbias"] is None:
        raise ValueError("no WRTDS predictions at the observation dates (flux bias undefined)")
    status, status_note = fit_status(metrics)

    tmp_csv = out_csv_path.with_suffix(".csv.tmp")
    df_daily.to_csv(tmp_csv, date_format="%Y-%m-%d")
    os.replace(tmp_csv, out_csv_path)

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
        "cache_version": CACHE_VERSION,
        "input_sha256": file_hash,
    }


def fit_station(file_path: Path, *args: Any) -> tuple[str, dict[str, Any] | None, str | None]:
    """Run ``process_station`` and return ``(gauge_id, record, error_message)``."""
    gauge_id = file_path.stem
    try:
        return gauge_id, process_station(file_path, *args), None
    except Exception as err:
        label = "" if isinstance(err, ValueError) else " (Unexpected error)"
        return gauge_id, None, f"Station {gauge_id}{label}: {err}"


def run_stations(tasks: list[tuple[Any, ...]], workers: int) -> Iterator[Any]:
    """Yield ``fit_station`` results (kept as named wrapper over ``run_parallel``)."""
    return run_parallel(fit_station, tasks, workers)


def run_solute(
    ts_dir: Path,
    *,
    files_ts: list[Path],
    single_station: bool = False,
    allow_expansion: bool = True,
    workers: int = 1,
    force: bool = False,
    show_progress: bool = True,
) -> dict[str, Any]:
    """Fit all requested station CSVs for a single solute and persist summaries."""
    solute = ts_dir.name
    layout = RunLayout.from_stage_dir(ts_dir)
    path_results = layout.results if allow_expansion else layout.results_no_expansion
    out_solute_dir = path_results / solute
    out_solute_dir.mkdir(parents=True, exist_ok=True)

    report_path = path_results / "report.txt"
    summary_path = path_results / f"summary_{solute}.json"
    metadata_path = layout.merged / f"daily-concentration_{solute}.json"
    colocation_path = layout.colocation_map_final

    if not report_path.is_file():
        banner = "=" * 60
        report_path.write_text(
            f"{banner}\nWRTDS-Kalman Processing: Skipped Stations Report\n{banner}\n\n",
            encoding="utf-8",
        )

    metadata = read_json(metadata_path)
    summary = read_json(summary_path)
    colocation_map = read_json(colocation_path)
    if not colocation_map:
        raise FileNotFoundError(
            f"Co-location map '{colocation_path}' is missing or empty."
        )

    summary_dirty = False

    # Prune orphaned records and stale result CSVs when running on a full solute directory
    if not single_station:
        active_ids = {p.stem for p in files_ts}
        orphaned = [gid for gid in list(summary) if gid not in active_ids]
        for gid in orphaned:
            summary.pop(gid, None)
            (out_solute_dir / f"{gid}.csv").unlink(missing_ok=True)
            summary_dirty = True
        for stray_csv in out_solute_dir.glob("*.csv"):
            if stray_csv.stem not in active_ids:
                stray_csv.unlink(missing_ok=True)
        if orphaned:
            print(f"[{solute}] Pruned {len(orphaned):,} orphaned station record(s).")

    # Keep status and Q station IDs synchronized with current thresholds/map
    for gauge_id, record in summary.items():
        status, status_note = fit_status(record)
        if (record.get("status"), record.get("status_note")) != (status, status_note):
            record["status"], record["status_note"] = status, status_note
            summary_dirty = True
        q_station_id = colocation_map.get(gauge_id)
        if record.get("Q_station_id", object()) != q_station_id:
            record["Q_station_id"] = q_station_id
            summary_dirty = True

    if summary_dirty:
        write_summary(summary_path, summary)
        summary_dirty = False

    discarded_count = 0
    poor_fit_count = 0
    start_time = time.perf_counter()

    tasks: list[tuple[Any, ...]] = []
    for file_path in files_ts:
        gauge_id = file_path.stem
        out_csv_path = out_solute_dir / f"{gauge_id}.csv"
        file_hash = compute_file_sha256(file_path)

        if not single_station and is_record_cached(
            summary.get(gauge_id), out_csv_path, file_hash, force=force
        ):
            poor_fit_count += int(is_poor_fit(summary[gauge_id]))
            continue

        tasks.append(
            (
                file_path,
                out_csv_path,
                metadata.get(gauge_id, {}),
                colocation_map.get(gauge_id),
                allow_expansion,
                file_hash,
            )
        )

    pending_writes = 0
    last_flush = time.perf_counter()

    pbar = tqdm(
        total=len(files_ts),
        initial=len(files_ts) - len(tasks),
        desc=f"Processing {solute:<16}",
        unit="station",
        ascii=True,
        dynamic_ncols=True,
        disable=not show_progress,
    )
    try:
        for gauge_id, record, error in run_stations(tasks, workers):
            pbar.update()
            if error:
                discarded_count += 1
                append_to_report(report_path, solute, error)
                if single_station:
                    print(f"{error}\nExisting results for {gauge_id} (if any) were kept.")
                elif summary.pop(gauge_id, None) is not None:
                    (out_solute_dir / f"{gauge_id}.csv").unlink(missing_ok=True)
                    summary_dirty = True
                    pending_writes += 1
                continue

            summary[gauge_id] = record
            summary_dirty = True
            pending_writes += 1
            poor_fit_count += int(is_poor_fit(record))

            if record["years_rejected"]:
                append_to_report(
                    report_path,
                    solute,
                    f"Station {gauge_id} (Warning): annual mean ConcKalman >= max observed "
                    f"Conc, no annual load in years {record['years_rejected']}",
                )

            now = time.perf_counter()
            if pending_writes >= FLUSH_EVERY_N or (now - last_flush) >= FLUSH_INTERVAL_S:
                write_summary(summary_path, summary)
                summary_dirty = False
                pending_writes = 0
                last_flush = now
    finally:
        pbar.close()
        if summary_dirty or not summary_path.is_file():
            write_summary(summary_path, summary)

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
        f"{'Total fitting time':<50}: {int(elapsed_time)} s (workers: {workers})\n"
        f"{'-' * 60}\n"
    )

    with report_path.open("a", encoding="utf-8") as fh:
        fh.write(summary_report)
    print(summary_report)
    return summary


def resolve_solute_targets(ts_path: Path) -> list[tuple[Path, list[Path], bool]]:
    """Resolve a single CSV, solute dir, ``timeseries/`` root, or run dir into fitting targets."""
    resolved = Path(ts_path).resolve()
    if resolved.is_file() and resolved.suffix == ".csv":
        return [(resolved.parent, [resolved], True)]

    if not resolved.is_dir():
        raise FileNotFoundError(f"'{resolved}' is not a directory or a station CSV file.")

    direct_csvs = sorted(resolved.glob("*.csv"))
    if direct_csvs:
        return [(resolved, direct_csvs, False)]

    ts_root = resolved / "timeseries" if (resolved / "timeseries").is_dir() else resolved
    targets: list[tuple[Path, list[Path], bool]] = []
    for subdir in sorted(p for p in ts_root.iterdir() if p.is_dir()):
        csvs = sorted(subdir.glob("*.csv"))
        if csvs:
            targets.append((subdir, csvs, False))

    return targets


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Run WRTDS and WRTDS-K on solute timeseries (CSV, solute dir, or root)."
    )
    parser.add_argument(
        "ts_path",
        type=Path,
        help="Path to a timeseries/<solute> dir, timeseries/ root, run dir, or single station CSV.",
    )
    parser.add_argument(
        "--no-expansion",
        action="store_true",
        help=(
            "Keep WRTDS windows fixed at sparse nodes (writes to "
            f"'{RESULTS_DIR_NO_EXPANSION}/')."
        ),
    )
    parser.add_argument(
        "-w",
        "--workers",
        type=int,
        default=1,
        help="Number of stations fitted in parallel (default: 1).",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Re-fit all stations even when cached results match the input CSV hash.",
    )
    return parser


def main() -> None:
    parser = build_parser()
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be a positive integer.")

    try:
        targets = resolve_solute_targets(args.ts_path)
        if not targets:
            print(f"No station CSV files found under '{args.ts_path}'. Exiting.")
            sys.exit(0)
        for ts_dir, files_ts, is_single in targets:
            run_solute(
                ts_dir,
                files_ts=files_ts,
                single_station=is_single,
                allow_expansion=not args.no_expansion,
                workers=args.workers,
                force=args.force,
            )
    except Exception as err:
        print(f"Error: {err}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
