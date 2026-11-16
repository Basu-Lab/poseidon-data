"""
Run a k-fold cross-validation of WRTDS and WRTDS-K on a specific solute timeseries directory.
The WQ observations of every station are randomly split into k folds. The models are fitted on
k-1 folds and the diagnostics (Flux Bias, SD Ratio, RMSE, R2) are computed on the held-out fold.
Only the per-fold metrics are saved: no daily predictions or loads are written.

Usage
-----
    uv run python src/poseidon_data/run_wrtds_cv.py <path_to_timeseries_solute_dir> [--folds K]
    uv run python src/poseidon_data/run_wrtds_cv.py <path_to_timeseries_solute_dir>/<station_id>.csv
    uv run python src/poseidon_data/run_wrtds_cv.py <path_to_timeseries_solute_dir> --no-expansion

Stations with a cached record (same number of folds) are skipped when a directory is passed. A
single station CSV is always re-fitted, and its record in cv_summary_<solute>.json is overwritten.

With --no-expansion the WRTDS windows are kept fixed and the outputs are written to
results_no-expansion/ instead of results/ (see run_wrtds.py).

Example
-------
    uv run python src/poseidon_data/run_wrtds_cv.py data/consolidated/2026-10-07/timeseries/nitrate
    uv run python src/poseidon_data/run_wrtds_cv.py data/consolidated/2026-10-07/timeseries/nitrate/12345.csv
"""

import argparse
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from tqdm import tqdm
from wrtds_py import WRTDSK

from poseidon_data.run_wrtds import (
    MIN_OBSERVATIONS,
    RESULTS_DIR,
    RESULTS_DIR_NO_EXPANSION,
    append_to_report,
    build_wrtds,
    calculate_diagnostics,
    load_station,
    read_json,
    silence_inner_tqdm,
    write_json,
)

warnings.filterwarnings("ignore", category=UserWarning, module="wrtds_py")

SEED = 42
N_FOLDS = 5


# =============================================================================
# Cross-validation
# =============================================================================


def assign_folds(n_obs: int, n_folds: int) -> np.ndarray:
    """Randomly assigns each observation to one of n_folds folds of (almost) equal size."""
    # Seeded per station, so the folds do not depend on which stations are processed
    rng = np.random.default_rng(SEED)
    folds = np.empty(n_obs, dtype=int)
    for i, idx in enumerate(np.array_split(rng.permutation(n_obs), n_folds)):
        folds[idx] = i
    return folds


def fit_fold(
    df_train: pd.DataFrame, df_q: pd.DataFrame, allow_expansion: bool = True
) -> pd.DataFrame:
    """Fits WRTDS and WRTDS-K on the training observations; returns daily predictions."""
    with silence_inner_tqdm():
        model = build_wrtds(allow_expansion)
        model.fit(df_train, df_q)
        df_base = model.predict(df_q)

        # Held-out observations are also excluded from the Kalman filter
        kalman = WRTDSK(base_model=model, rho=0.9, niter=100, seed=SEED)
        df_daily = kalman.filter(df_train, df_q)

    df_daily["ConcHat"] = df_base["ConcHat"]
    return df_daily[["ConcHat", "ConcKalman"]]


# =============================================================================
# Station pipeline
# =============================================================================


def process_station(
    file_path: Path, n_folds: int, allow_expansion: bool = True
) -> tuple[dict, list[str]]:
    """Cross-validates one station; returns its record and a list of warnings."""
    # 1. Load
    df_q, df_wq, _ = load_station(file_path)

    # 2. Split the observations into folds
    folds = assign_folds(len(df_wq), n_folds)

    # 3. Fit on k-1 folds, evaluate on the held-out fold
    fold_records = {}
    messages = []
    for fold in range(n_folds):
        df_train = df_wq[folds != fold]
        df_test = df_wq[folds == fold]

        n_train = len(df_train)
        n_train_uncen = int(df_train["Uncen"].sum())
        if n_train < MIN_OBSERVATIONS or n_train_uncen < MIN_OBSERVATIONS:
            messages.append(
                f"fold {fold + 1} fitted with {n_train} observations "
                f"({n_train_uncen} uncensored), WRTDS requires >= {MIN_OBSERVATIONS} of each"
            )

        df_daily = fit_fold(df_train, df_q, allow_expansion)

        # Out-of-sample metrics; the SD ratio uses the full daily WRTDS-K series
        fold_records[str(fold + 1)] = {
            "n_train": n_train,
            "n_train_uncen": n_train_uncen,
            "n_test": len(df_test),
            # Held-out observations with a prediction (NaN surface nodes give none)
            "n_test_pred": int(
                df_daily.reindex(df_test.index).notna().all(axis=1).sum()
            ),
            **calculate_diagnostics(df_test, df_daily),
        }

    record = {"location_id": file_path.stem, "folds": fold_records}
    return record, messages


# =============================================================================
# Main
# =============================================================================


def main():
    parser = argparse.ArgumentParser(
        description="Run a k-fold cross-validation of WRTDS and WRTDS-K on a specific "
        "solute timeseries directory."
    )
    parser.add_argument(
        "ts_path",
        type=Path,
        help="Path to a timeseries solute directory, or to a single station CSV in one "
        "(always re-fitted, overwriting its cached record).",
    )
    parser.add_argument(
        "--folds",
        type=int,
        default=N_FOLDS,
        help=f"Number of cross-validation folds (default: {N_FOLDS}).",
    )
    parser.add_argument(
        "--no-expansion",
        action="store_true",
        help="Keep the WRTDS windows fixed instead of expanding them at grid nodes with "
        f"too few observations. Outputs go to '{RESULTS_DIR_NO_EXPANSION}/'.",
    )
    args = parser.parse_args()
    allow_expansion = not args.no_expansion

    n_folds: int = args.folds
    if not 2 <= n_folds <= MIN_OBSERVATIONS:
        print(f"Error: --folds must be between 2 and {MIN_OBSERVATIONS}.")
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
    else:
        print(f"Error: '{ts_path}' is not a directory or a station CSV file.")
        sys.exit(1)

    # Paths
    solute = ts_dir.name
    path_project = ts_dir.parent.parent
    path_results = path_project / (
        RESULTS_DIR if allow_expansion else RESULTS_DIR_NO_EXPANSION
    )
    path_results.mkdir(parents=True, exist_ok=True)

    report_path = path_results / "cv_report.txt"
    summary_path = path_results / f"cv_summary_{solute}.json"

    if not report_path.exists():
        banner = "=" * 60
        report_path.write_text(
            f"{banner}\nWRTDS-Kalman Cross-Validation: Skipped Stations Report\n{banner}\n\n",
            encoding="utf-8",
        )

    summary = read_json(summary_path)

    discarded_count = 0
    cached_count = 0
    warning_count = 0

    start_time = time.perf_counter()

    pbar = tqdm(
        files_ts,
        desc=f"Cross-validating {solute:<16}",
        unit="station",
        ascii=True,
        dynamic_ncols=True,
    )
    for file_path in pbar:
        gauge_id = file_path.stem

        # Reuse the cached record if it was computed with the same number of folds
        # (a single station passed explicitly is always re-fitted)
        is_cached = (
            not single_station
            and len(summary.get(gauge_id, {}).get("folds", {})) == n_folds
        )
        if is_cached:
            cached_count += 1
            continue

        try:
            record, messages = process_station(file_path, n_folds, allow_expansion)
        except Exception as e:
            discarded_count += 1
            label = "" if isinstance(e, ValueError) else " (Unexpected error)"
            message = f"Station {gauge_id}{label}: {e}"
            append_to_report(report_path, solute, message)
            if single_station:
                print(f"{message}\nExisting record for {gauge_id} (if any) was kept.")
            continue

        summary[gauge_id] = record
        write_json(summary_path, summary)

        warning_count += bool(messages)
        for message in messages:
            message = f"Station {gauge_id} (Warning): {message}"
            append_to_report(report_path, solute, message)
            tqdm.write(f"[{solute}] {message}")

    elapsed_time = time.perf_counter() - start_time

    total_stations = len(files_ts)
    fitted_count = total_stations - discarded_count - cached_count
    summary_report = (
        f"\n{'-' * 60}\n"
        f"CV RUN SUMMARY FOR: {solute.upper()} ({n_folds} folds, seed {SEED}"
        f"{'' if allow_expansion else ', no window expansion'})\n"
        f"{'-' * 60}\n"
        f"{'Total stations (CSV files)':<50}: {total_stations}\n"
        f"{'Discarded due to errors':<50}: {discarded_count}\n"
        f"{'Reused from cache':<50}: {cached_count}\n"
        f"{'Cross-validated in this run':<50}: {fitted_count}\n"
        f"{f'  with folds fitted on < {MIN_OBSERVATIONS} (uncensored) obs.':<50}: {warning_count}\n"
        f"{'Total fitting time':<50}: {int(elapsed_time)} s\n"
        f"{'-' * 60}\n"
    )

    with report_path.open("a", encoding="utf-8") as f:
        f.write(summary_report)

    print(summary_report)


if __name__ == "__main__":
    main()
