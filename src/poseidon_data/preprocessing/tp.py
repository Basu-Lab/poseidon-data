"""Pre-processing step: Reassign filtered Total Phosphorus observations to Orthophosphate.

Background
----------
In DataStream, certain observations are categorized under 'Total Phosphorus, mixed forms'
with filtered/dissolved sample fractions ('Filtered', 'Filtered, lab', 'Filtered, field', 'Dissolved').
Because Total Phosphorus represents unfiltered whole-water samples, the subsequent filtering step
(2-filter) discards filtered fractions for TP. Chemically, these filtered observations belong to
dissolved phosphorus / Orthophosphate.

This script extracts those filtered observations, reassigns their CharacteristicName to
'Orthophosphate', and moves them from the Total Phosphorus dataset to the Orthophosphate dataset.

Non-destructive Guarantee
-------------------------
The input files in the `raw/` directory are NEVER modified. All results (updated observations,
locations, and metadata) are written to a separate output directory (e.g., `data/<date>/preprocessed/`).

Usage
-----
    python -m poseidon_data.preprocessing.tp <path_to_raw_dir> [--output-dir <path>]

Example
-------
    python -m poseidon_data.preprocessing.tp data/2026-08-31/raw/
"""

import argparse
import shutil
import sys
from pathlib import Path

import pandas as pd

from poseidon_data.utils.filters.p_filter import PhosphorusFilter
from poseidon_data.utils.logger import ReportLogger

# Target constituents
STEM_TP = "total-phosphorus-mixed-forms"
STEM_OP = "orthophosphate"

# Filtered fractions that should be moved from TP to OP
FILTERED_FRACTIONS = PhosphorusFilter.ACCEPTED_FRACTIONS_BY_VARIABLE["Orthophosphate"]


def reassign_tp_to_op(
    raw_dir: Path,
    output_dir: Path,
    copy_all: bool = False,
    verbose: bool = False,
    logger: ReportLogger | None = None,
) -> dict:
    """Reassign filtered TP observations, locations, and metadata into OP in a new output directory."""
    raw_dir = Path(raw_dir)
    output_dir = Path(output_dir)

    if not raw_dir.is_dir():
        raise FileNotFoundError(f"Raw directory '{raw_dir}' does not exist.")

    output_dir.mkdir(parents=True, exist_ok=True)
    if logger is None:
        logger = ReportLogger(output_dir)

    logger.info("=" * 70)
    logger.info("PREPROCESSING: Reassign Filtered Total Phosphorus to Orthophosphate")
    logger.info(f"Input Raw Directory:       {raw_dir}")
    logger.info(f"Output Preprocessed Dir:   {output_dir}")
    logger.info("=" * 70)

    # File paths in raw
    path_tp_obs = raw_dir / f"observations_{STEM_TP}.csv"
    path_op_obs = raw_dir / f"observations_{STEM_OP}.csv"
    path_tp_loc = raw_dir / f"locations_{STEM_TP}.csv"
    path_op_loc = raw_dir / f"locations_{STEM_OP}.csv"
    path_tp_meta = raw_dir / f"metadata_{STEM_TP}.csv"
    path_op_meta = raw_dir / f"metadata_{STEM_OP}.csv"

    if not path_tp_obs.exists():
        raise FileNotFoundError(f"Missing required file: {path_tp_obs}")
    if not path_op_obs.exists():
        raise FileNotFoundError(f"Missing required file: {path_op_obs}")

    # 1. Process Observations
    logger.info("Loading observation files...")
    df_tp_obs = pd.read_csv(path_tp_obs, low_memory=False)
    df_op_obs = pd.read_csv(path_op_obs, low_memory=False)

    n_tp_raw = len(df_tp_obs)
    n_op_raw = len(df_op_obs)
    logger.info(f"Loaded {n_tp_raw:,} raw TP observations.")
    logger.info(f"Loaded {n_op_raw:,} raw OP observations.")

    # Identify rows to move
    mask_move = df_tp_obs["ResultSampleFraction"].isin(FILTERED_FRACTIONS)
    df_tp_move = df_tp_obs[mask_move].copy()
    df_tp_keep = df_tp_obs[~mask_move].copy()

    n_moved = len(df_tp_move)
    logger.info(f"Found {n_moved:,} ({n_moved / n_tp_raw:.2%}) TP observations with filtered fractions {FILTERED_FRACTIONS}.")

    if n_moved > 0:
        # Update CharacteristicName on moved rows to Orthophosphate
        df_tp_move["CharacteristicName"] = "Orthophosphate"

        # Combine with existing OP observations
        df_op_updated = pd.concat([df_op_obs, df_tp_move], ignore_index=True)
    else:
        df_op_updated = df_op_obs.copy()

    # Save updated observations to output_dir
    out_tp_obs = output_dir / f"observations_{STEM_TP}.csv"
    out_op_obs = output_dir / f"observations_{STEM_OP}.csv"

    logger.info(f"Saving {len(df_tp_keep):,} TP observations to: {out_tp_obs.name}")
    df_tp_keep.to_csv(out_tp_obs, index=False)

    logger.info(f"Saving {len(df_op_updated):,} OP observations (original {n_op_raw:,} + {n_moved:,} moved) to: {out_op_obs.name}")
    df_op_updated.to_csv(out_op_obs, index=False)

    # 2. Process Locations
    n_new_locations = 0
    if path_tp_loc.exists() and path_op_loc.exists():
        logger.info("Processing location files...")
        df_tp_loc = pd.read_csv(path_tp_loc, low_memory=False)
        df_op_loc = pd.read_csv(path_op_loc, low_memory=False)

        # Save TP locations to output_dir
        out_tp_loc = output_dir / f"locations_{STEM_TP}.csv"
        df_tp_loc.to_csv(out_tp_loc, index=False)

        # Find location IDs in moved observations that are missing in OP
        moved_loc_ids = set(df_tp_move["LocationId"].dropna().unique())
        existing_op_loc_ids = set(df_op_loc["Id"].dropna().unique())
        missing_loc_ids = moved_loc_ids - existing_op_loc_ids

        if missing_loc_ids:
            locs_to_add = df_tp_loc[df_tp_loc["Id"].isin(missing_loc_ids)].drop_duplicates(subset=["Id"]).copy()
            n_new_locations = len(locs_to_add)
            df_op_loc_updated = pd.concat([df_op_loc, locs_to_add], ignore_index=True)
            logger.info(f"Appended {n_new_locations:,} missing location records from TP into OP locations.")
        else:
            df_op_loc_updated = df_op_loc.copy()
            logger.info("No missing location records to append to OP locations.")

        out_op_loc = output_dir / f"locations_{STEM_OP}.csv"
        df_op_loc_updated.to_csv(out_op_loc, index=False)
        logger.info(f"Saved {len(df_op_loc_updated):,} OP locations to: {out_op_loc.name}")
    elif path_tp_loc.exists():
        shutil.copy2(path_tp_loc, output_dir / path_tp_loc.name)

    # 3. Process Metadata
    n_new_dois = 0
    if path_tp_meta.exists() and path_op_meta.exists():
        logger.info("Processing metadata files...")
        df_tp_meta = pd.read_csv(path_tp_meta, low_memory=False)
        df_op_meta = pd.read_csv(path_op_meta, low_memory=False)

        # Save TP metadata to output_dir
        out_tp_meta = output_dir / f"metadata_{STEM_TP}.csv"
        df_tp_meta.to_csv(out_tp_meta, index=False)

        # Find DOIs in moved observations that are missing in OP
        moved_dois = set(df_tp_move["DOI"].dropna().unique())
        existing_op_dois = set(df_op_meta["DOI"].dropna().unique())
        missing_dois = moved_dois - existing_op_dois

        if missing_dois:
            meta_to_add = df_tp_meta[df_tp_meta["DOI"].isin(missing_dois)].drop_duplicates(subset=["DOI"]).copy()
            n_new_dois = len(meta_to_add)
            df_op_meta_updated = pd.concat([df_op_meta, meta_to_add], ignore_index=True)
            logger.info(f"Appended {n_new_dois:,} missing metadata DOIs from TP into OP metadata.")
        else:
            df_op_meta_updated = df_op_meta.copy()
            logger.info("No missing metadata DOIs to append to OP metadata.")

        out_op_meta = output_dir / f"metadata_{STEM_OP}.csv"
        df_op_meta_updated.to_csv(out_op_meta, index=False)
        logger.info(f"Saved {len(df_op_meta_updated):,} OP metadata records to: {out_op_meta.name}")
    elif path_tp_meta.exists():
        shutil.copy2(path_tp_meta, output_dir / path_tp_meta.name)

    # 4. Optional: Copy remaining constituent files in raw/ if requested
    if copy_all:
        logger.info("Copying remaining raw files to preprocessed directory...")
        for src_file in raw_dir.glob("*.csv"):
            dst_file = output_dir / src_file.name
            if not dst_file.exists():
                shutil.copy2(src_file, dst_file)
                if verbose:
                    logger.info(f"Copied {src_file.name} to {output_dir.name}")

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

    logger.info("-" * 70)
    logger.info("Preprocessing complete! Summary:")
    logger.info(f"  - TP observations: {n_tp_raw:,} -> {len(df_tp_keep):,} (-{n_moved:,})")
    logger.info(f"  - OP observations: {n_op_raw:,} -> {len(df_op_updated):,} (+{n_moved:,})")
    logger.info(f"  - New OP locations added: {n_new_locations:,}")
    logger.info(f"  - New OP DOIs added:      {n_new_dois:,}")
    logger.info(f"  - Output directory:       {output_dir}")
    logger.info("-" * 70)

    return summary


def main():
    parser = argparse.ArgumentParser(
        description="Reassign filtered Total Phosphorus observations to Orthophosphate (non-destructively)."
    )
    parser.add_argument(
        "raw_dir",
        type=Path,
        help="Path to the raw data directory (e.g. data/2026-08-31/raw/).",
    )
    parser.add_argument(
        "-o",
        "--output-dir",
        type=Path,
        default=None,
        help="Path to output preprocessed directory. Defaults to sibling 'preprocessed/' folder.",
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

    raw_dir: Path = args.raw_dir
    if not raw_dir.is_dir():
        print(f"Error: Directory '{raw_dir}' does not exist.")
        sys.exit(1)

    output_dir: Path = args.output_dir if args.output_dir else raw_dir.parent / "preprocessed"

    try:
        reassign_tp_to_op(
            raw_dir=raw_dir,
            output_dir=output_dir,
            copy_all=args.copy_all,
            verbose=args.verbose,
        )
    except Exception as e:
        print(f"Error during preprocessing: {e}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
