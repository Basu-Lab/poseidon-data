"""
Benchmark WRTDS and WRTDS-K in Python (`wrtds-py`) against the USGS R package (`EGRET`).

Mirrors `run_wrtds.py`: loads station time series from `timeseries/<solute>/`, fits both
`wrtds-py` (`WRTDS` + `WRTDSK`) and R `EGRET` (`modelEstimation` + `WRTDSKalman`) with
identical window/censoring settings, and compares surface predictions (`ConcHat` vs
`eList$Daily$ConcDay`) and Kalman predictions (`ConcKalman` vs `eList$Daily$GenConc`)
on sample dates and across the full daily record.

Only summary statistics and timing are saved (no per-station prediction CSVs):
`benchmark_<solute>.json`, `benchmark_<solute>.csv`, and `report.txt`.

Requires `Rscript` on PATH with the `EGRET` R package installed.

Usage
-----
    uv run python src/poseidon_data/benchmark_egret.py <path_to_timeseries_solute_dir>
    uv run python src/poseidon_data/benchmark_egret.py <path_to_timeseries_solute_dir>/<station_id>.csv
    uv run python src/poseidon_data/benchmark_egret.py <path_to_timeseries_solute_dir> --sample 20 -w 4
    uv run python src/poseidon_data/benchmark_egret.py <path_to_timeseries_solute_dir> -w 16 -o <out_dir>

Stations already present in `benchmark_<solute>.json` are skipped when a directory is passed,
so interrupted runs can resume cleanly. A single station CSV is always re-fitted.

Example
-------
    uv run python src/poseidon_data/benchmark_egret.py data/consolidated/2026-11-10/timeseries/nitrate --sample 10 -w 4
"""

import argparse
import random
import shutil
import subprocess
import sys
import tempfile
import time
import warnings
from collections.abc import Iterator
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd
from tqdm import tqdm
from wrtds_py import WRTDSK

from poseidon_data.run_wrtds import (
    MIN_OBSERVATIONS,
    build_wrtds,
    load_station,
    read_json,
    silence_inner_tqdm,
    write_json,
)

warnings.filterwarnings("ignore", category=UserWarning, module="wrtds_py")

BENCHMARK_DIR = "benchmark_egret"

# Shared WRTDS / WRTDS-K parameters (matching run_wrtds.py)
WINDOW_Y = 7.0
WINDOW_Q = 2.0
WINDOW_S = 0.5
MIN_NUM_OBS = MIN_OBSERVATIONS
MIN_NUM_UNCEN = MIN_OBSERVATIONS
KALMAN_RHO = 0.9
KALMAN_NITER = 100
KALMAN_SEED = 42

R_FIT_SCRIPT = r"""
args <- commandArgs(trailingOnly = TRUE)
q_csv       <- args[1]
wq_csv      <- args[2]
out_daily   <- args[3]
out_timing  <- args[4]
station_id  <- args[5]
solute      <- args[6]
window_y    <- as.numeric(args[7])
window_q    <- as.numeric(args[8])
window_s    <- as.numeric(args[9])
min_obs     <- as.integer(args[10])
min_uncen   <- as.integer(args[11])
rho         <- as.numeric(args[12])
niter       <- as.integer(args[13])
seed        <- as.integer(args[14])

suppressPackageStartupMessages(library(EGRET))

df_q  <- read.csv(q_csv, stringsAsFactors = FALSE)
df_wq <- read.csv(wq_csv, stringsAsFactors = FALSE)

rawDaily <- data.frame(
  dateTime = as.character(df_q$Date),
  value    = as.numeric(df_q$Q),
  stringsAsFactors = FALSE
)
Daily <- suppressWarnings(suppressMessages(
  populateDaily(rawDaily, qConvert = 1, verbose = FALSE)
))

uncen <- as.integer(df_wq$Uncen)
conc  <- as.numeric(df_wq$Conc)
rawSample <- data.frame(
  dateTime = as.character(df_wq$Date),
  ConcLow  = ifelse(uncen == 1L, conc, 0),
  ConcHigh = conc,
  Uncen    = uncen,
  stringsAsFactors = FALSE
)
Sample <- suppressWarnings(suppressMessages(populateSampleColumns(rawSample)))

data(Choptank_eList, package = "EGRET")
INFO <- Choptank_eList$INFO
INFO$shortName      <- station_id
INFO$paramShortName <- solute

eList <- suppressWarnings(suppressMessages(
  mergeReport(INFO, Daily, Sample, verbose = FALSE)
))

t0 <- proc.time()[["elapsed"]]
eList <- suppressWarnings(suppressMessages(
  modelEstimation(
    eList,
    windowY     = window_y,
    windowQ     = window_q,
    windowS     = window_s,
    minNumObs   = min_obs,
    minNumUncen = min_uncen,
    edgeAdjust  = TRUE,
    verbose     = FALSE
  )
))
t1 <- proc.time()[["elapsed"]]

t2 <- proc.time()[["elapsed"]]
eList <- suppressWarnings(suppressMessages(
  WRTDSKalman(
    eList,
    rho     = rho,
    niter   = niter,
    seed    = seed,
    verbose = FALSE
  )
))
t3 <- proc.time()[["elapsed"]]

daily_out <- data.frame(
  Date         = format(eList$Daily$Date, "%Y-%m-%d"),
  ConcHat_r    = eList$Daily$ConcDay,
  ConcKalman_r = eList$Daily$GenConc,
  stringsAsFactors = FALSE
)
write.csv(daily_out, out_daily, row.names = FALSE)

timing_out <- data.frame(
  time_r_base_s   = t1 - t0,
  time_r_kalman_s = t3 - t2
)
write.csv(timing_out, out_timing, row.names = FALSE)
"""


# =============================================================================
# I/O helpers
# =============================================================================


def write_summary(json_path: Path, summary: dict) -> None:
    """Writes the benchmark summary sorted by station ID as JSON and CSV."""
    summary = dict(sorted(summary.items()))
    write_json(json_path, summary)
    if summary:
        df = pd.DataFrame.from_dict(summary, orient="index")
        df.to_csv(json_path.with_suffix(".csv"), index=False)


def append_to_report(report_file_path: Path, solute: str, message: str) -> None:
    with report_file_path.open("a", encoding="utf-8") as f:
        f.write(f"[{solute}] {message}\n")


def check_r_egret() -> str:
    """Verifies that Rscript and the EGRET package are available; returns EGRET version."""
    if shutil.which("Rscript") is None:
        raise RuntimeError("Rscript was not found on PATH.")
    proc = subprocess.run(
        ["Rscript", "--vanilla", "-e", 'cat(as.character(packageVersion("EGRET")))'],
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0 or not proc.stdout.strip():
        err = proc.stderr.strip() or "EGRET R package is not installed or unreadable."
        raise RuntimeError(f"Failed to load R package EGRET: {err}")
    return proc.stdout.strip()


# =============================================================================
# Model fitting (Python & R)
# =============================================================================


def fit_python(
    df_wq: pd.DataFrame, df_q: pd.DataFrame
) -> tuple[pd.DataFrame, float, float]:
    """Fits wrtds-py WRTDS and WRTDS-K; returns (daily_df, t_base, t_kalman)."""
    with silence_inner_tqdm():
        t0 = time.perf_counter()
        model = build_wrtds(allow_expansion=True)
        model.fit(df_wq, df_q, verbose=False)
        df_base = model.predict(df_q)
        t_base = time.perf_counter() - t0

        t1 = time.perf_counter()
        kalman = WRTDSK(
            base_model=model,
            rho=KALMAN_RHO,
            niter=KALMAN_NITER,
            seed=KALMAN_SEED,
        )
        df_kalman = kalman.filter(df_wq, df_q, verbose=False)
        t_kalman = time.perf_counter() - t1

    daily_out = pd.DataFrame(
        {
            "ConcHat_py": df_base["ConcHat"],
            "ConcKalman_py": df_kalman["ConcKalman"],
        },
        index=df_base.index,
    )
    return daily_out, t_base, t_kalman


def fit_egret_r(
    df_wq: pd.DataFrame, df_q: pd.DataFrame, station_id: str, solute: str
) -> tuple[pd.DataFrame, float, float]:
    """Fits EGRET modelEstimation and WRTDSKalman in R; returns (daily_df, t_base, t_kalman)."""
    with tempfile.TemporaryDirectory(prefix="egret_bench_") as tmp:
        tmp_dir = Path(tmp)
        r_script = tmp_dir / "fit_egret.R"
        q_csv = tmp_dir / "daily.csv"
        wq_csv = tmp_dir / "sample.csv"
        out_daily = tmp_dir / "out_daily.csv"
        out_timing = tmp_dir / "out_timing.csv"

        r_script.write_text(R_FIT_SCRIPT, encoding="utf-8")

        df_q_export = df_q[["Q"]].copy()
        df_q_export.index.name = "Date"
        df_q_export.to_csv(q_csv, date_format="%Y-%m-%d")

        df_wq_export = df_wq[["Conc", "Uncen", "Q"]].copy()
        df_wq_export.index.name = "Date"
        df_wq_export.to_csv(wq_csv, date_format="%Y-%m-%d")

        cmd = [
            "Rscript",
            "--vanilla",
            str(r_script),
            str(q_csv),
            str(wq_csv),
            str(out_daily),
            str(out_timing),
            station_id,
            solute,
            str(WINDOW_Y),
            str(WINDOW_Q),
            str(WINDOW_S),
            str(MIN_NUM_OBS),
            str(MIN_NUM_UNCEN),
            str(KALMAN_RHO),
            str(KALMAN_NITER),
            str(KALMAN_SEED),
        ]
        proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
        if proc.returncode != 0:
            err_lines = [
                line.strip()
                for line in proc.stderr.splitlines()
                if line.strip()
                and line.strip() != "Execution halted"
                and not line.strip().startswith("Calls:")
            ]
            err_idx = [i for i, line in enumerate(err_lines) if line.startswith("Error")]
            if err_idx:
                msg = " ".join(err_lines[err_idx[-1] : err_idx[-1] + 2])
            elif err_lines:
                msg = err_lines[-1]
            else:
                msg = f"Rscript exited with code {proc.returncode}"
            raise RuntimeError(f"EGRET failed: {msg}")

        daily_r = pd.read_csv(out_daily, index_col="Date", parse_dates=["Date"])
        daily_r.index = pd.to_datetime(daily_r.index).normalize()

        timing_df = pd.read_csv(out_timing)
        t_base = float(timing_df.loc[0, "time_r_base_s"])
        t_kalman = float(timing_df.loc[0, "time_r_kalman_s"])

    return daily_r, t_base, t_kalman


# =============================================================================
# Comparison metrics
# =============================================================================


def _round(value: float | None, digits: int = 4) -> float | None:
    if value is None or not np.isfinite(value):
        return None
    return round(float(value), digits)


def _rmse_r2(ref: np.ndarray, sim: np.ndarray) -> tuple[float | None, float | None]:
    if len(ref) < 2:
        return None, None
    res = ref - sim
    rmse = float(np.sqrt(np.mean(res**2)))
    ss_tot = float(np.sum((ref - np.mean(ref)) ** 2))
    r2 = 1.0 - float(np.sum(res**2)) / ss_tot if ss_tot > 0 else None
    return rmse, r2


def _corr(a: np.ndarray, b: np.ndarray) -> float | None:
    if len(a) < 2 or np.std(a) == 0 or np.std(b) == 0:
        return None
    return float(np.corrcoef(a, b)[0, 1])


def _flux_bias(obs: np.ndarray, sim: np.ndarray, q: np.ndarray) -> float | None:
    load_sim = float(np.sum(sim * q))
    if load_sim == 0:
        return None
    load_obs = float(np.sum(obs * q))
    return (load_sim - load_obs) / load_sim * 100.0


def _std_ratio(obs: pd.Series, daily: pd.Series) -> float | None:
    obs_clean = obs.dropna()
    daily_clean = daily.replace([np.inf, -np.inf], np.nan).dropna()
    if len(obs_clean) < 2 or len(daily_clean) < 2:
        return None
    std_daily = float(np.std(daily_clean, ddof=1))
    if std_daily == 0:
        return None
    return float(np.std(obs_clean, ddof=1)) / std_daily


def _rel_mae_pct(ref: np.ndarray, sim: np.ndarray) -> float | None:
    mean_ref = float(np.mean(ref))
    if len(ref) == 0 or mean_ref == 0:
        return None
    return float(np.mean(np.abs(sim - ref)) / mean_ref * 100.0)


def _flux_diff_pct(ref: np.ndarray, sim: np.ndarray, q: np.ndarray) -> float | None:
    ref_flux = float(np.sum(ref * q))
    if ref_flux == 0:
        return None
    sim_flux = float(np.sum(sim * q))
    return (sim_flux / ref_flux - 1.0) * 100.0


def _diff(a: float | None, b: float | None) -> float | None:
    return (a - b) if (a is not None and b is not None) else None


def compute_comparison_metrics(
    df_wq: pd.DataFrame,
    df_q: pd.DataFrame,
    daily_py: pd.DataFrame,
    daily_r: pd.DataFrame,
) -> dict:
    """Compares wrtds-py vs EGRET daily surface (ConcHat/ConcDay) and Kalman (ConcKalman/GenConc)."""
    daily = (
        df_q[["Q"]]
        .join([daily_py, daily_r])
        .replace([np.inf, -np.inf], np.nan)
    )
    sample = (
        df_wq[["Conc", "Q"]]
        .join([daily_py, daily_r])
        .replace([np.inf, -np.inf], np.nan)
    )

    # --- Base WRTDS on sample dates ---
    base_samp = sample[["Conc", "Q", "ConcHat_py", "ConcHat_r"]].dropna()
    obs_b = base_samp["Conc"].to_numpy(dtype=float)
    q_b = base_samp["Q"].to_numpy(dtype=float)
    py_b = base_samp["ConcHat_py"].to_numpy(dtype=float)
    r_b = base_samp["ConcHat_r"].to_numpy(dtype=float)

    rmse_base_py, r2_base_py = _rmse_r2(obs_b, py_b)
    rmse_base_r, r2_base_r = _rmse_r2(obs_b, r_b)
    fb_py = _flux_bias(obs_b, py_b, q_b)
    fb_r = _flux_bias(obs_b, r_b, q_b)
    _, r2_py_vs_r_base_samp = _rmse_r2(r_b, py_b)
    corr_py_vs_r_base_samp = _corr(r_b, py_b)

    # --- Base WRTDS on full daily series ---
    base_day = daily[["Q", "ConcHat_py", "ConcHat_r"]].dropna()
    q_bd = base_day["Q"].to_numpy(dtype=float)
    py_bd = base_day["ConcHat_py"].to_numpy(dtype=float)
    r_bd = base_day["ConcHat_r"].to_numpy(dtype=float)
    _, r2_py_vs_r_base_day = _rmse_r2(r_bd, py_bd)
    corr_py_vs_r_base_day = _corr(r_bd, py_bd)

    # --- WRTDS-K on sample dates ---
    kal_samp = sample[["Conc", "ConcKalman_py", "ConcKalman_r"]].dropna()
    obs_k = kal_samp["Conc"].to_numpy(dtype=float)
    py_k = kal_samp["ConcKalman_py"].to_numpy(dtype=float)
    r_k = kal_samp["ConcKalman_r"].to_numpy(dtype=float)

    rmse_kal_py, r2_kal_py = _rmse_r2(obs_k, py_k)
    rmse_kal_r, r2_kal_r = _rmse_r2(obs_k, r_k)
    _, r2_py_vs_r_kal_samp = _rmse_r2(r_k, py_k)
    corr_py_vs_r_kal_samp = _corr(r_k, py_k)

    # --- WRTDS-K on full daily series ---
    kal_day = daily[["Q", "ConcKalman_py", "ConcKalman_r"]].dropna()
    q_kd = kal_day["Q"].to_numpy(dtype=float)
    py_kd = kal_day["ConcKalman_py"].to_numpy(dtype=float)
    r_kd = kal_day["ConcKalman_r"].to_numpy(dtype=float)
    _, r2_py_vs_r_kal_day = _rmse_r2(r_kd, py_kd)
    corr_py_vs_r_kal_day = _corr(r_kd, py_kd)

    return {
        "n_base_sample_compared": len(base_samp),
        "n_py_sample_na": int(sample["ConcHat_py"].isna().sum()),
        "n_r_sample_na": int(sample["ConcHat_r"].isna().sum()),
        "n_base_daily_compared": len(base_day),
        "n_kalman_sample_compared": len(kal_samp),
        "n_kalman_daily_compared": len(kal_day),
        # Base WRTDS (ConcHat vs Daily$ConcDay)
        "r2_obs_base_py": _round(r2_base_py),
        "r2_obs_base_r": _round(r2_base_r),
        "r2_obs_base_diff": _round(_diff(r2_base_py, r2_base_r)),
        "rmse_obs_base_py": _round(rmse_base_py),
        "rmse_obs_base_r": _round(rmse_base_r),
        "d_fluxbias_py": _round(fb_py),
        "d_fluxbias_r": _round(fb_r),
        "d_fluxbias_diff": _round(_diff(fb_py, fb_r)),
        "d_ratio_base_py": _round(_std_ratio(df_wq["Conc"], daily["ConcHat_py"])),
        "d_ratio_base_r": _round(_std_ratio(df_wq["Conc"], daily["ConcHat_r"])),
        "r2_py_vs_r_base_sample": _round(r2_py_vs_r_base_samp),
        "corr_py_vs_r_base_sample": _round(corr_py_vs_r_base_samp),
        "r2_py_vs_r_base_daily": _round(r2_py_vs_r_base_day),
        "corr_py_vs_r_base_daily": _round(corr_py_vs_r_base_day),
        "rel_mae_base_daily_pct": _round(_rel_mae_pct(r_bd, py_bd)),
        "flux_diff_base_daily_pct": _round(_flux_diff_pct(r_bd, py_bd, q_bd)),
        # WRTDS-K (ConcKalman vs Daily$GenConc)
        "r2_obs_kalman_py": _round(r2_kal_py),
        "r2_obs_kalman_r": _round(r2_kal_r),
        "r2_obs_kalman_diff": _round(_diff(r2_kal_py, r2_kal_r)),
        "rmse_obs_kalman_py": _round(rmse_kal_py),
        "rmse_obs_kalman_r": _round(rmse_kal_r),
        "d_ratio_kalman_py": _round(_std_ratio(df_wq["Conc"], daily["ConcKalman_py"])),
        "d_ratio_kalman_r": _round(_std_ratio(df_wq["Conc"], daily["ConcKalman_r"])),
        "r2_py_vs_r_kalman_sample": _round(r2_py_vs_r_kal_samp),
        "corr_py_vs_r_kalman_sample": _round(corr_py_vs_r_kal_samp),
        "r2_py_vs_r_kalman_daily": _round(r2_py_vs_r_kal_day),
        "corr_py_vs_r_kalman_daily": _round(corr_py_vs_r_kal_day),
        "rel_mae_kalman_daily_pct": _round(_rel_mae_pct(r_kd, py_kd)),
        "flux_diff_kalman_daily_pct": _round(_flux_diff_pct(r_kd, py_kd, q_kd)),
    }


# =============================================================================
# Station pipeline
# =============================================================================


def process_station(file_path: Path, solute: str) -> dict:
    """Loads one station, fits wrtds-py and EGRET, and returns its benchmark record."""
    station_id = file_path.stem

    # 1. Load (exact same preprocessing as run_wrtds.py)
    df_q, df_wq, _ = load_station(file_path)

    # 2. Fit Python (wrtds-py) and R (EGRET)
    daily_py, t_py_base, t_py_kalman = fit_python(df_wq, df_q)
    daily_r, t_r_base, t_r_kalman = fit_egret_r(
        df_wq, df_q, station_id=station_id, solute=solute
    )

    # 3. Compute comparison metrics
    metrics = compute_comparison_metrics(df_wq, df_q, daily_py, daily_r)

    num_obs = len(df_wq)
    num_uncen = int(df_wq["Uncen"].sum())

    return {
        "location_id": station_id,
        "num_obs": num_obs,
        "num_uncen": num_uncen,
        "pct_censored": _round(100.0 * (num_obs - num_uncen) / num_obs, 2),
        "num_days": len(df_q),
        **metrics,
        "time_py_base_s": _round(t_py_base, 3),
        "time_r_base_s": _round(t_r_base, 3),
        "time_py_kalman_s": _round(t_py_kalman, 3),
        "time_r_kalman_s": _round(t_r_kalman, 3),
    }


def benchmark_station(file_path: Path, solute: str) -> tuple[str, dict | None, str | None]:
    """Runs process_station and returns (station_id, record, error message)."""
    station_id = file_path.stem
    try:
        return station_id, process_station(file_path, solute), None
    except Exception as e:
        return station_id, None, f"Station {station_id}: {e}"


def run_stations(tasks: list[tuple], workers: int) -> Iterator[tuple]:
    """Yields benchmark_station results, in completion order when running in parallel."""
    if workers == 1:
        for task in tasks:
            yield benchmark_station(*task)
        return

    with ProcessPoolExecutor(max_workers=workers) as executor:
        futures = [executor.submit(benchmark_station, *task) for task in tasks]
        try:
            for future in as_completed(futures):
                yield future.result()
        except BaseException:
            executor.shutdown(wait=False, cancel_futures=True)
            raise


def format_summary_report(
    solute: str,
    egret_version: str,
    summary: dict,
    total_requested: int,
    failed_count: int,
    elapsed_s: float,
    workers: int,
) -> str:
    """Formats an aggregate benchmark summary across all completed stations."""
    lines = [
        "",
        "-" * 70,
        f"EGRET ({egret_version}) vs WRTDS-Py BENCHMARK: {solute.upper()}",
        "-" * 70,
        f"{'Stations requested':<42}: {total_requested}",
        f"{'Stations completed':<42}: {len(summary)}",
        f"{'Stations failed / skipped':<42}: {failed_count}",
        f"{'Wall time':<42}: {elapsed_s:.1f} s (workers: {workers})",
    ]

    if summary:
        df = pd.DataFrame.from_dict(summary, orient="index")

        def _stat(col: str, fmt: str = ".4f") -> str:
            if col not in df.columns:
                return "n/a"
            s = df[col].dropna()
            if s.empty:
                return "n/a"
            return f"median={s.median():{fmt}}, mean={s.mean():{fmt}} (n={len(s)})"

        lines.extend(
            [
                "-" * 70,
                f"{'Base R^2 vs obs (Python)':<42}: {_stat('r2_obs_base_py')}",
                f"{'Base R^2 vs obs (EGRET R)':<42}: {_stat('r2_obs_base_r')}",
                f"{'Base R^2 diff (Py - R)':<42}: {_stat('r2_obs_base_diff', '+.4f')}",
                f"{'Base R^2 (Py vs R, sample dates)':<42}: {_stat('r2_py_vs_r_base_sample')}",
                f"{'Base R^2 (Py vs R, daily)':<42}: {_stat('r2_py_vs_r_base_daily')}",
                f"{'Base flux diff (Py vs R, %)':<42}: {_stat('flux_diff_base_daily_pct', '+.2f')}",
                "-" * 70,
                f"{'Kalman R^2 vs obs (Python)':<42}: {_stat('r2_obs_kalman_py')}",
                f"{'Kalman R^2 vs obs (EGRET R)':<42}: {_stat('r2_obs_kalman_r')}",
                f"{'Kalman R^2 diff (Py - R)':<42}: {_stat('r2_obs_kalman_diff', '+.4f')}",
                f"{'Kalman R^2 (Py vs R, sample dates)':<42}: {_stat('r2_py_vs_r_kalman_sample')}",
                f"{'Kalman R^2 (Py vs R, daily)':<42}: {_stat('r2_py_vs_r_kalman_daily')}",
                f"{'Kalman corr (Py vs R, daily)':<42}: {_stat('corr_py_vs_r_kalman_daily')}",
                f"{'Kalman flux diff (Py vs R, %)':<42}: {_stat('flux_diff_kalman_daily_pct', '+.2f')}",
                "-" * 70,
                f"{'Fit time base (Python, s)':<42}: {_stat('time_py_base_s', '.2f')}",
                f"{'Fit time base (EGRET R, s)':<42}: {_stat('time_r_base_s', '.2f')}",
                f"{'Fit time Kalman (Python, s)':<42}: {_stat('time_py_kalman_s', '.2f')}",
                f"{'Fit time Kalman (EGRET R, s)':<42}: {_stat('time_r_kalman_s', '.2f')}",
            ]
        )

    lines.append("-" * 70)
    lines.append("")
    return "\n".join(lines)


# =============================================================================
# Main
# =============================================================================


def main():
    parser = argparse.ArgumentParser(
        description="Benchmark WRTDS and WRTDS-K in Python (wrtds-py) against R EGRET."
    )
    parser.add_argument(
        "ts_path",
        type=Path,
        help="Path to a timeseries solute directory, or to a single station CSV in one "
        "(always re-fitted, overwriting its cached record).",
    )
    parser.add_argument(
        "-o",
        "--output",
        type=Path,
        default=None,
        help=f"Output directory (default: <run_dir>/{BENCHMARK_DIR}).",
    )
    parser.add_argument(
        "-w",
        "--workers",
        type=int,
        default=1,
        help="Number of stations benchmarked in parallel (default: 1).",
    )
    parser.add_argument(
        "--sample",
        type=int,
        default=None,
        help="Randomly sample N stations from the solute directory instead of running all.",
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=42,
        help="Random seed used with --sample (default: 42).",
    )
    args = parser.parse_args()

    if args.workers < 1:
        parser.error("--workers must be a positive integer.")
    if args.sample is not None and args.sample < 1:
        parser.error("--sample must be a positive integer.")

    # Verify R / EGRET before starting
    try:
        egret_version = check_r_egret()
    except RuntimeError as e:
        print(f"Error: {e}")
        sys.exit(1)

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
        if args.sample is not None and args.sample < len(files_ts):
            rng = random.Random(args.seed)
            files_ts = sorted(rng.sample(files_ts, args.sample))
    else:
        print(f"Error: '{ts_path}' is not a directory or a station CSV file.")
        sys.exit(1)

    # Paths
    solute = ts_dir.name
    path_project = ts_dir.parent.parent
    path_out = args.output if args.output is not None else (path_project / BENCHMARK_DIR)
    path_out.mkdir(parents=True, exist_ok=True)

    report_path = path_out / "report.txt"
    summary_path = path_out / f"benchmark_{solute}.json"

    if not report_path.exists():
        banner = "=" * 70
        report_path.write_text(
            f"{banner}\nWRTDS-Py vs EGRET (R) Benchmark Report\n{banner}\n\n",
            encoding="utf-8",
        )

    summary = read_json(summary_path)

    # Reuse cached records in benchmark_<solute>.json (a single station is always re-fitted)
    tasks = []
    for file_path in files_ts:
        station_id = file_path.stem
        cached_rec = summary.get(station_id, {})
        is_cached = not single_station and "r2_obs_base_r" in cached_rec
        if is_cached:
            continue
        tasks.append((file_path, solute))

    failed_count = 0
    start_time = time.perf_counter()

    pbar = tqdm(
        total=len(files_ts),
        initial=len(files_ts) - len(tasks),
        desc=f"Benchmarking {solute:<16}",
        unit="station",
        ascii=True,
        dynamic_ncols=True,
    )
    for station_id, record, error in run_stations(tasks, args.workers):
        pbar.update()
        if error:
            failed_count += 1
            append_to_report(report_path, solute, error)
            if single_station:
                print(error)
            continue

        summary[station_id] = record
        write_summary(summary_path, summary)
    pbar.close()

    elapsed_s = time.perf_counter() - start_time

    requested_ids = {f.stem for f in files_ts}
    run_summary = {k: v for k, v in summary.items() if k in requested_ids}
    summary_report = format_summary_report(
        solute=solute,
        egret_version=egret_version,
        summary=run_summary,
        total_requested=len(files_ts),
        failed_count=failed_count,
        elapsed_s=elapsed_s,
        workers=args.workers,
    )

    with report_path.open("a", encoding="utf-8") as f:
        f.write(summary_report)

    print(summary_report)


if __name__ == "__main__":
    main()
