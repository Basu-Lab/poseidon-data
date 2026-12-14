"""
Benchmark WRTDS and WRTDS-K in Python (``wrtds-py``) against the USGS R package (``EGRET``).

Shares ``WRTDSConfig``, ``build_wrtds``, ``load_station``, ``run_parallel``, and atomic JSON
helpers directly from ``poseidon_data.run_wrtds``. Only summary statistics and timing are
saved (no per-station prediction CSVs): ``benchmark_<solute>.json``, ``benchmark_<solute>.csv``,
and ``report.txt``.

Requires ``Rscript`` on PATH with the ``EGRET`` R package installed.

Usage
-----
    uv run python -m poseidon_data.benchmark_egret <timeseries_solute_dir_or_csv>
        [--sample 20] [-w 4] [-o <out_dir>]
"""

import argparse
import os
import random
import shutil
import subprocess
import sys
import tempfile
import time
import warnings
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from tqdm import tqdm
from wrtds_py import WRTDSK

from poseidon_data.run_wrtds import (
    DEFAULT_WRTDS_CONFIG,
    FLUSH_EVERY_N,
    FLUSH_INTERVAL_S,
    WRTDSConfig,
    _r2,
    _round,
    append_to_report,
    build_wrtds,
    load_station,
    read_json,
    run_parallel,
    write_json_atomic,
)
from poseidon_data.utils.layout import RunLayout

warnings.filterwarnings("ignore", category=UserWarning, module="wrtds_py")

BENCHMARK_DIR: str = "benchmark_egret"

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
  LogQ_r       = eList$Daily$LogQ,
  yHat_r       = eList$Daily$yHat,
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


def write_benchmark_summary(json_path: Path, summary: dict[str, Any]) -> None:
    """Atomically write the benchmark summary sorted by station ID as JSON and CSV."""
    sorted_summary = dict(sorted(summary.items()))
    write_json_atomic(json_path, sorted_summary)
    if sorted_summary:
        csv_path = json_path.with_suffix(".csv")
        tmp_csv = csv_path.with_suffix(".csv.tmp")
        pd.DataFrame.from_dict(sorted_summary, orient="index").to_csv(tmp_csv, index=False)
        os.replace(tmp_csv, csv_path)


def check_r_egret() -> str:
    """Verify Rscript and the EGRET package are available; return EGRET version."""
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


def fit_python(
    df_wq: pd.DataFrame,
    df_q: pd.DataFrame,
    *,
    config: WRTDSConfig = DEFAULT_WRTDS_CONFIG,
) -> tuple[pd.DataFrame, float, float]:
    """Fit wrtds-py WRTDS and WRTDS-K; return ``(daily_df, t_base, t_kalman)``."""
    t0 = time.perf_counter()
    model = build_wrtds(allow_expansion=config.allow_expansion, config=config)
    model.fit(df_wq, df_q, verbose=False)
    model.predict(df_q)
    t_base = time.perf_counter() - t0

    t1 = time.perf_counter()
    kalman = WRTDSK(
        base_model=model,
        rho=config.kalman_rho,
        niter=config.kalman_niter,
        seed=config.kalman_seed,
    )
    df_kalman = kalman.filter(df_wq, df_q, verbose=False)
    t_kalman = time.perf_counter() - t1

    daily_out = pd.DataFrame(
        {
            "LogQ_py": df_kalman["LogQ"],
            "yHat_py": df_kalman["yHat"],
            "ConcKalman_py": df_kalman["ConcKalman"],
        },
        index=df_kalman.index,
    )
    return daily_out, t_base, t_kalman


def fit_egret_r(
    df_wq: pd.DataFrame,
    df_q: pd.DataFrame,
    station_id: str,
    solute: str,
    *,
    config: WRTDSConfig = DEFAULT_WRTDS_CONFIG,
) -> tuple[pd.DataFrame, float, float]:
    """Fit EGRET modelEstimation and WRTDSKalman in R; return ``(daily_df, t_base, t_kalman)``."""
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
            str(config.window_time),
            str(config.window_discharge),
            str(config.window_season),
            str(config.min_num_obs),
            str(config.min_num_uncen),
            str(config.kalman_rho),
            str(config.kalman_niter),
            str(config.kalman_seed),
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


def _diff(a: float | None, b: float | None) -> float | None:
    return (a - b) if (a is not None and b is not None) else None


def compute_comparison_metrics(
    df_wq: pd.DataFrame,
    daily_py: pd.DataFrame,
    daily_r: pd.DataFrame,
) -> dict[str, float | None]:
    """Compare wrtds-py vs EGRET log-space R^2 on concentration and flux (sample dates)."""
    sample = df_wq[["Conc"]].join([daily_py, daily_r]).replace([np.inf, -np.inf], np.nan)

    base = sample[["Conc", "LogQ_py", "LogQ_r", "yHat_py", "yHat_r"]].dropna()
    base = base[base["Conc"] > 0]
    if len(base) >= 2:
        ln_c = np.log(base["Conc"].to_numpy(dtype=float))
        log_q_py = base["LogQ_py"].to_numpy(dtype=float)
        log_q_r = base["LogQ_r"].to_numpy(dtype=float)
        yhat_py = base["yHat_py"].to_numpy(dtype=float)
        yhat_r = base["yHat_r"].to_numpy(dtype=float)

        r2_conc_base_py = _r2(ln_c, yhat_py)
        r2_conc_base_r = _r2(ln_c, yhat_r)
        r2_flux_base_py = _r2(ln_c + log_q_py, yhat_py + log_q_py)
        r2_flux_base_r = _r2(ln_c + log_q_r, yhat_r + log_q_r)
    else:
        r2_conc_base_py = r2_conc_base_r = None
        r2_flux_base_py = r2_flux_base_r = None

    kal = sample[["Conc", "LogQ_py", "LogQ_r", "ConcKalman_py", "ConcKalman_r"]].dropna()
    kal = kal[(kal["Conc"] > 0) & (kal["ConcKalman_py"] > 0) & (kal["ConcKalman_r"] > 0)]
    if len(kal) >= 2:
        ln_c_k = np.log(kal["Conc"].to_numpy(dtype=float))
        log_q_py_k = kal["LogQ_py"].to_numpy(dtype=float)
        log_q_r_k = kal["LogQ_r"].to_numpy(dtype=float)
        ln_kal_py = np.log(kal["ConcKalman_py"].to_numpy(dtype=float))
        ln_kal_r = np.log(kal["ConcKalman_r"].to_numpy(dtype=float))

        r2_conc_kalman_py = _r2(ln_c_k, ln_kal_py)
        r2_conc_kalman_r = _r2(ln_c_k, ln_kal_r)
        r2_flux_kalman_py = _r2(ln_c_k + log_q_py_k, ln_kal_py + log_q_py_k)
        r2_flux_kalman_r = _r2(ln_c_k + log_q_r_k, ln_kal_r + log_q_r_k)
    else:
        r2_conc_kalman_py = r2_conc_kalman_r = None
        r2_flux_kalman_py = r2_flux_kalman_r = None

    return {
        "r2_conc_base_py": _round(r2_conc_base_py),
        "r2_conc_base_r": _round(r2_conc_base_r),
        "r2_conc_base_diff": _round(_diff(r2_conc_base_py, r2_conc_base_r)),
        "r2_flux_base_py": _round(r2_flux_base_py),
        "r2_flux_base_r": _round(r2_flux_base_r),
        "r2_flux_base_diff": _round(_diff(r2_flux_base_py, r2_flux_base_r)),
        "r2_conc_kalman_py": _round(r2_conc_kalman_py),
        "r2_conc_kalman_r": _round(r2_conc_kalman_r),
        "r2_conc_kalman_diff": _round(_diff(r2_conc_kalman_py, r2_conc_kalman_r)),
        "r2_flux_kalman_py": _round(r2_flux_kalman_py),
        "r2_flux_kalman_r": _round(r2_flux_kalman_r),
        "r2_flux_kalman_diff": _round(_diff(r2_flux_kalman_py, r2_flux_kalman_r)),
    }


def process_station(file_path: Path, solute: str) -> dict[str, Any]:
    """Load one station, fit wrtds-py and EGRET, and return its benchmark record."""
    station_id = file_path.stem
    df_q, df_wq, _ = load_station(file_path)

    daily_py, t_py_base, t_py_kalman = fit_python(df_wq, df_q)
    daily_r, t_r_base, t_r_kalman = fit_egret_r(
        df_wq, df_q, station_id=station_id, solute=solute
    )
    metrics = compute_comparison_metrics(df_wq, daily_py, daily_r)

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


def benchmark_station(
    file_path: Path, solute: str
) -> tuple[str, dict[str, Any] | None, str | None]:
    """Run ``process_station`` and return ``(station_id, record, error_message)``."""
    station_id = file_path.stem
    try:
        return station_id, process_station(file_path, solute), None
    except Exception as err:
        return station_id, None, f"Station {station_id}: {err}"


def format_summary_report(
    solute: str,
    egret_version: str,
    summary: dict[str, Any],
    total_requested: int,
    failed_count: int,
    elapsed_s: float,
    workers: int,
) -> str:
    """Format an aggregate benchmark summary across all completed stations."""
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
                f"{'Base conc R^2 (Python)':<42}: {_stat('r2_conc_base_py')}",
                f"{'Base conc R^2 (EGRET R)':<42}: {_stat('r2_conc_base_r')}",
                f"{'Base conc R^2 diff (Py - R)':<42}: {_stat('r2_conc_base_diff', '+.4f')}",
                f"{'Base flux R^2 (Python)':<42}: {_stat('r2_flux_base_py')}",
                f"{'Base flux R^2 (EGRET R)':<42}: {_stat('r2_flux_base_r')}",
                f"{'Base flux R^2 diff (Py - R)':<42}: {_stat('r2_flux_base_diff', '+.4f')}",
                "-" * 70,
                f"{'Kalman conc R^2 (Python)':<42}: {_stat('r2_conc_kalman_py')}",
                f"{'Kalman conc R^2 (EGRET R)':<42}: {_stat('r2_conc_kalman_r')}",
                f"{'Kalman conc R^2 diff (Py - R)':<42}: {_stat('r2_conc_kalman_diff', '+.4f')}",
                f"{'Kalman flux R^2 (Python)':<42}: {_stat('r2_flux_kalman_py')}",
                f"{'Kalman flux R^2 (EGRET R)':<42}: {_stat('r2_flux_kalman_r')}",
                f"{'Kalman flux R^2 diff (Py - R)':<42}: {_stat('r2_flux_kalman_diff', '+.4f')}",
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


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Benchmark WRTDS and WRTDS-K in Python (wrtds-py) against R EGRET."
    )
    parser.add_argument(
        "ts_path",
        type=Path,
        help="Path to a timeseries solute directory or a single station CSV.",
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
    return parser


def main() -> None:
    parser = build_parser()
    args = parser.parse_args()

    if args.workers < 1:
        parser.error("--workers must be a positive integer.")
    if args.sample is not None and args.sample < 1:
        parser.error("--sample must be a positive integer.")

    try:
        egret_version = check_r_egret()
    except RuntimeError as err:
        print(f"Error: {err}", file=sys.stderr)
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
        print(f"Error: '{ts_path}' is not a directory or a station CSV file.", file=sys.stderr)
        sys.exit(1)

    solute = ts_dir.name
    layout = RunLayout.from_stage_dir(ts_dir)
    path_out = args.output if args.output is not None else (layout.run_dir / BENCHMARK_DIR)
    path_out.mkdir(parents=True, exist_ok=True)

    report_path = path_out / "report.txt"
    summary_path = path_out / f"benchmark_{solute}.json"

    if not report_path.is_file():
        banner = "=" * 70
        report_path.write_text(
            f"{banner}\nWRTDS-Py vs EGRET (R) Benchmark Report\n{banner}\n\n",
            encoding="utf-8",
        )

    summary = read_json(summary_path)

    tasks = []
    for file_path in files_ts:
        station_id = file_path.stem
        cached_rec = summary.get(station_id, {})
        if not single_station and "r2_flux_base_r" in cached_rec:
            continue
        tasks.append((file_path, solute))

    failed_count = 0
    pending_writes = 0
    last_flush = time.perf_counter()
    start_time = time.perf_counter()

    pbar = tqdm(
        total=len(files_ts),
        initial=len(files_ts) - len(tasks),
        desc=f"Benchmarking {solute:<16}",
        unit="station",
        ascii=True,
        dynamic_ncols=True,
    )
    try:
        for station_id, record, error in run_parallel(benchmark_station, tasks, args.workers):
            pbar.update()
            if error:
                failed_count += 1
                append_to_report(report_path, solute, error)
                if single_station:
                    print(error)
                continue

            summary[station_id] = record
            pending_writes += 1
            now = time.perf_counter()
            if pending_writes >= FLUSH_EVERY_N or (now - last_flush) >= FLUSH_INTERVAL_S:
                write_benchmark_summary(summary_path, summary)
                pending_writes = 0
                last_flush = now
    finally:
        pbar.close()
        if pending_writes > 0:
            write_benchmark_summary(summary_path, summary)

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

    with report_path.open("a", encoding="utf-8") as fh:
        fh.write(summary_report)
    print(summary_report)


if __name__ == "__main__":
    main()
