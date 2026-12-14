"""Pre-processing step: Reassign filtered Total Phosphorus observations to Orthophosphate.

Background
----------
In DataStream, certain observations are categorized under 'Total Phosphorus, mixed forms'
with filtered/dissolved sample fractions ('Filtered', 'Filtered, lab', 'Filtered, field',
'Dissolved'). Because Total Phosphorus represents unfiltered whole-water samples, the
subsequent filtering step (``2-filter``) discards filtered fractions for TP. Chemically,
these filtered observations belong to dissolved phosphorus / Orthophosphate.

This script extracts those filtered observations, reassigns their ``CharacteristicName``
to ``'Orthophosphate'``, and moves them from the Total Phosphorus dataset to the
Orthophosphate dataset.

Non-destructive Guarantee
-------------------------
The input files in ``raw/`` or ``raw_compiled/`` are NEVER modified. All results
(updated observations, locations, and metadata) are written to a separate output
directory (default: sibling ``preprocessed/``).

Usage
-----
    uv run python -m poseidon_data.preprocessing.tp <path_to_raw_or_run_dir> [--output-dir <path>]

Example
-------
    uv run python -m poseidon_data.preprocessing.tp data/consolidated/2026-12-14/raw_compiled/
"""

import argparse
import shutil
import sys
from contextlib import nullcontext
from pathlib import Path
from typing import Any

import pandas as pd

from poseidon_data.utils.filters.p_filter import PhosphorusFilter
from poseidon_data.utils.layout import RunLayout
from poseidon_data.utils.logger import ReportLogger
from poseidon_data.utils.variables import VARIABLES

# Target constituents (derived from single source of truth in utils/variables.py)
VAR_TP = "Total Phosphorus, mixed forms"
VAR_OP = "Orthophosphate"
STEM_TP = VARIABLES[VAR_TP]
STEM_OP = VARIABLES[VAR_OP]

# Filtered fractions that should be moved from TP to OP
FILTERED_FRACTIONS = PhosphorusFilter.ACCEPTED_FRACTIONS_BY_VARIABLE[VAR_OP]


def _merge_auxiliary_table(
    *,
    path_tp: Path,
    path_op: Path,
    output_dir: Path,
    moved_keys: set[str],
    key_col: str,
    label: str,
    logger: ReportLogger,
) -> int:
    """Propagate TP locations or metadata for moved observations into OP."""
    n_added = 0
    tp_exists = path_tp.is_file()
    op_exists = path_op.is_file()

    if tp_exists and op_exists:
        df_tp = pd.read_csv(path_tp, low_memory=False)
        df_op = pd.read_csv(path_op, low_memory=False)

        df_tp.to_csv(output_dir / path_tp.name, index=False)

        existing_op_keys = {
            str(v).strip()
            for v in df_op[key_col].dropna().unique()
            if str(v).strip()
        }
        missing_keys = moved_keys - existing_op_keys

        if missing_keys:
            tp_key_str = df_tp[key_col].astype("string").str.strip()
            rows_to_add = (
                df_tp.loc[tp_key_str.isin(missing_keys)]
                .drop_duplicates(subset=[key_col])
                .copy()
            )
            n_added = len(rows_to_add)
            df_op_updated = pd.concat([df_op, rows_to_add], ignore_index=True)
            logger.info(
                f"Appended {n_added:,} missing {label} record(s) from TP into OP {label}."
            )
        else:
            df_op_updated = df_op.copy()
            logger.info(f"No missing {label} records to append to OP {label}.")

        df_op_updated.to_csv(output_dir / path_op.name, index=False)
        logger.info(f"Saved {len(df_op_updated):,} OP {label} record(s) to: {path_op.name}")
    elif tp_exists:
        df_tp = pd.read_csv(path_tp, low_memory=False)
        df_tp.to_csv(output_dir / path_tp.name, index=False)
        if moved_keys and key_col in df_tp.columns:
            tp_key_str = df_tp[key_col].astype("string").str.strip()
            rows_to_add = (
                df_tp.loc[tp_key_str.isin(moved_keys)]
                .drop_duplicates(subset=[key_col])
                .copy()
            )
            n_added = len(rows_to_add)
            if n_added > 0:
                rows_to_add.to_csv(output_dir / path_op.name, index=False)
                logger.info(
                    f"Created {path_op.name} with {n_added:,} moved {label} record(s) from TP."
                )
    elif op_exists:
        shutil.copy2(path_op, output_dir / path_op.name)
        logger.info(f"Copied existing OP {label} file: {path_op.name}")

    return n_added


def reassign_tp_to_op(
    raw_dir: Path,
    output_dir: Path,
    copy_all: bool = False,
    verbose: bool = False,
    logger: ReportLogger | None = None,
) -> dict[str, Any]:
    """Reassign filtered TP observations, locations, and metadata into OP."""
    raw_dir = Path(raw_dir)
    output_dir = Path(output_dir)

    if not raw_dir.is_dir():
        raise FileNotFoundError(f"Raw directory '{raw_dir}' does not exist.")

    output_dir.mkdir(parents=True, exist_ok=True)
    logger_ctx = nullcontext(logger) if logger is not None else ReportLogger(output_dir)

    with logger_ctx as active_logger:
        active_logger.info("=" * 70)
        active_logger.info("PREPROCESSING: Reassign Filtered Total Phosphorus to Orthophosphate")
        active_logger.info(f"Input Raw Directory:       {raw_dir}")
        active_logger.info(f"Output Preprocessed Dir:   {output_dir}")
        active_logger.info("=" * 70)

        path_tp_obs = raw_dir / f"observations_{STEM_TP}.csv"
        path_op_obs = raw_dir / f"observations_{STEM_OP}.csv"
        path_tp_loc = raw_dir / f"locations_{STEM_TP}.csv"
        path_op_loc = raw_dir / f"locations_{STEM_OP}.csv"
        path_tp_meta = raw_dir / f"metadata_{STEM_TP}.csv"
        path_op_meta = raw_dir / f"metadata_{STEM_OP}.csv"

        if not path_tp_obs.is_file():
            raise FileNotFoundError(f"Missing required file: {path_tp_obs}")
        if not path_op_obs.is_file():
            raise FileNotFoundError(f"Missing required file: {path_op_obs}")

        # 1. Process Observations
        active_logger.info("Loading observation files...")
        df_tp_obs = pd.read_csv(path_tp_obs, low_memory=False)
        df_op_obs = pd.read_csv(path_op_obs, low_memory=False)

        n_tp_raw = len(df_tp_obs)
        n_op_raw = len(df_op_obs)
        active_logger.info(f"Loaded {n_tp_raw:,} raw TP observations.")
        active_logger.info(f"Loaded {n_op_raw:,} raw OP observations.")

        if n_tp_raw > 0 and "ResultSampleFraction" in df_tp_obs.columns:
            mask_move = df_tp_obs["ResultSampleFraction"].isin(FILTERED_FRACTIONS)
        else:
            mask_move = pd.Series(False, index=df_tp_obs.index)

        df_tp_move = df_tp_obs.loc[mask_move].copy()
        df_tp_keep = df_tp_obs.loc[~mask_move].copy()

        n_moved = len(df_tp_move)
        pct_moved = (n_moved / n_tp_raw) if n_tp_raw > 0 else 0.0
        active_logger.info(
            f"Found {n_moved:,} ({pct_moved:.2%}) TP observations with filtered "
            f"fractions {FILTERED_FRACTIONS}."
        )

        if n_moved > 0:
            df_tp_move["CharacteristicName"] = VAR_OP
            df_op_updated = pd.concat([df_op_obs, df_tp_move], ignore_index=True)
        else:
            df_op_updated = df_op_obs.copy()

        out_tp_obs = output_dir / f"observations_{STEM_TP}.csv"
        out_op_obs = output_dir / f"observations_{STEM_OP}.csv"

        active_logger.info(f"Saving {len(df_tp_keep):,} TP observations to: {out_tp_obs.name}")
        df_tp_keep.to_csv(out_tp_obs, index=False)

        active_logger.info(
            f"Saving {len(df_op_updated):,} OP observations "
            f"(original {n_op_raw:,} + {n_moved:,} moved) to: {out_op_obs.name}"
        )
        df_op_updated.to_csv(out_op_obs, index=False)

        # 2. Process Locations
        moved_loc_ids = (
            {
                str(v).strip()
                for v in df_tp_move["LocationId"].dropna().unique()
                if str(v).strip()
            }
            if "LocationId" in df_tp_move.columns
            else set()
        )
        n_new_locations = _merge_auxiliary_table(
            path_tp=path_tp_loc,
            path_op=path_op_loc,
            output_dir=output_dir,
            moved_keys=moved_loc_ids,
            key_col="Id",
            label="location",
            logger=active_logger,
        )

        # 3. Process Metadata
        moved_dois = (
            {
                str(v).strip()
                for v in df_tp_move["DOI"].dropna().unique()
                if str(v).strip()
            }
            if "DOI" in df_tp_move.columns
            else set()
        )
        n_new_dois = _merge_auxiliary_table(
            path_tp=path_tp_meta,
            path_op=path_op_meta,
            output_dir=output_dir,
            moved_keys=moved_dois,
            key_col="DOI",
            label="metadata",
            logger=active_logger,
        )

        # 4. Optional: Copy remaining constituent CSV files if requested
        if copy_all:
            active_logger.info("Copying remaining raw CSV files to preprocessed directory...")
            for src_file in sorted(raw_dir.glob("*.csv")):
                dst_file = output_dir / src_file.name
                if not dst_file.exists():
                    shutil.copy2(src_file, dst_file)
                    if verbose:
                        active_logger.info(f"Copied {src_file.name} to {output_dir.name}")

        summary = {
            "raw_tp_observations": n_tp_raw,
            "preprocessed_tp_observations": len(df_tp_keep),
            "moved_observations": n_moved,
            "raw_op_observations": n_op_raw,
            "preprocessed_op_observations": len(df_op_updated),
            "new_op_locations_added": n_new_locations,
            "new_op_dois_added": n_new_dois,
            "output_dir": str(output_dir),
        }

        active_logger.info("-" * 70)
        active_logger.info("Preprocessing complete! Summary:")
        active_logger.info(
            f"  - TP observations: {n_tp_raw:,} -> {len(df_tp_keep):,} (-{n_moved:,})"
        )
        active_logger.info(
            f"  - OP observations: {n_op_raw:,} -> {len(df_op_updated):,} (+{n_moved:,})"
        )
        active_logger.info(f"  - New OP locations added: {n_new_locations:,}")
        active_logger.info(f"  - New OP DOIs added:      {n_new_dois:,}")
        active_logger.info(f"  - Output directory:       {output_dir}")
        active_logger.info("-" * 70)

    return summary


def resolve_input_raw_dir(input_path: Path) -> tuple[Path, Path]:
    """Accept either a raw/raw_compiled directory or a run directory."""
    resolved = input_path.resolve()
    if (resolved / f"observations_{STEM_TP}.csv").is_file():
        return resolved, resolved.parent / "preprocessed"

    layout = RunLayout(resolved)
    best_raw = layout.best_raw_dir()
    if best_raw is not None:
        return best_raw, layout.preprocessed
    return resolved, resolved.parent / "preprocessed"


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Reassign filtered Total Phosphorus observations to Orthophosphate "
            "(non-destructively)."
        )
    )
    parser.add_argument(
        "raw_dir",
        type=Path,
        help="Path to raw/raw_compiled dir or run dir (e.g. data/consolidated/2026-12-14/).",
    )
    parser.add_argument(
        "-o",
        "--output-dir",
        type=Path,
        default=None,
        help="Output preprocessed directory (default: sibling 'preprocessed/' folder).",
    )
    parser.add_argument(
        "--copy-all",
        action="store_true",
        help="Copy all other raw constituent CSV files to output directory as well.",
    )
    parser.add_argument(
        "-v",
        "--verbose",
        action="store_true",
        help="Enable verbose output.",
    )
    args = parser.parse_args()

    if not args.raw_dir.is_dir():
        print(f"Error: Directory '{args.raw_dir}' does not exist.", file=sys.stderr)
        sys.exit(1)

    raw_dir, default_output_dir = resolve_input_raw_dir(args.raw_dir)
    output_dir = args.output_dir if args.output_dir is not None else default_output_dir

    try:
        reassign_tp_to_op(
            raw_dir=raw_dir,
            output_dir=output_dir,
            copy_all=args.copy_all,
            verbose=args.verbose,
        )
    except Exception as err:
        print(f"Error during preprocessing: {err}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
