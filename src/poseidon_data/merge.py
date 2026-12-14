"""
Merge filtered observations per variable into combined species daily time series.

Takes a ``filtered/`` directory (or a run directory containing ``filtered/``) and
writes one JSON file per species (``daily-concentration_<species>.json``) plus
``stats_<species>.json`` and ``report.log`` into ``<run_dir>/merged/``.

Daily provenance (``num_samples``, ``detection_limit_mg_L``, ``combination_method``,
and contributing ``dois``) is stored directly alongside ``val`` and ``remark`` so
downstream steps (e.g. ``build_publication.py``) do not re-read ``filtered/`` or
re-implement solute combination.

Metadata:
    Original author: Juliane Mai (July 28, 2025)
    Maintainer: Manuel Álvarez Chaves (since June 3, 2026)

Usage
-----
    uv run 3-merge <path_to_filtered_or_run_dir> [--species nitrate ...] [--verbose]

Example
-------
    uv run 3-merge data/consolidated/2026-12-14/filtered/
"""

import argparse
import json
import math
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from poseidon_data.utils.layout import RunLayout
from poseidon_data.utils.logger import ReportLogger
from poseidon_data.utils.solutes import (
    BELOW_LIMIT_CONDITIONS,
    collapse_to_daily_median,
    collapse_variable_daily,
    combine_species_daily,
    get_remark,
)
from poseidon_data.utils.variables import SPECIES, VARIABLES

# Re-exported for convenience/compatibility
__all__ = [
    "BELOW_LIMIT_CONDITIONS",
    "MIN_OBS",
    "MIN_OBS_ABOVE_LIMIT",
    "MIN_YEARS_WITH_OBS",
    "collapse_to_daily_median",
    "get_remark",
    "merge_species",
    "run_merge",
]

# ---------------------------------------------------------------------------
# Station-level quality gate constants
# ---------------------------------------------------------------------------
MIN_OBS: int = 30  # Minimum total daily observations per station
MIN_OBS_ABOVE_LIMIT: int = 30  # Minimum uncensored daily observations per station
MIN_YEARS_WITH_OBS: int = 0  # Minimum distinct years with observations (0 = disabled)


def _clean_json_scalar(value: Any) -> Any:
    """Convert pandas/NumPy missing or non-finite values to ``None`` for strict JSON."""
    if value is None:
        return None
    if isinstance(value, (float, np.floating)):
        return None if not math.isfinite(float(value)) else float(value)
    if isinstance(value, (int, np.integer)):
        return int(value)
    if pd.isna(value):
        return None
    return value


def check_files(species: str, filtered_dir: Path, logger: ReportLogger) -> list[str]:
    """Return the constituent variables of ``species`` that have a filtered CSV."""
    constituents = SPECIES[species]
    found, missing = [], []

    for const in constituents:
        stem = VARIABLES[const]
        path = filtered_dir / f"observations_{stem}.csv"
        if path.is_file():
            found.append(const)
        else:
            missing.append(const)

    n_expected = len(constituents)
    n_found = len(found)
    if n_found == 0:
        logger.warning(
            f"Species '{species}': expected {n_expected} file(s) but found none. Skipping."
        )
    elif n_found < n_expected:
        logger.warning(
            f"Species '{species}': expected {n_expected} file(s) but only found {n_found}. "
            f"Missing: {missing}. Proceeding with available files."
        )
    return found


def load_filtered_csv(filtered_dir: Path, variable: str, logger: ReportLogger) -> pd.DataFrame:
    """Load the filtered observations CSV for ``variable``."""
    stem = VARIABLES[variable]
    path = filtered_dir / f"observations_{stem}.csv"
    df = pd.read_csv(path, low_memory=False, dtype={"LocationId": str})
    logger.info(f"Loaded {len(df):,} observations for '{variable}' from {path.name}")
    return df


def load_locations(
    layout: RunLayout,
    variable: str,
    logger: ReportLogger,
) -> pd.DataFrame | None:
    """Load and deduplicate station metadata via RunLayout priority."""
    stem = VARIABLES[variable]
    path_locations = layout.find_locations_file(stem)
    if path_locations is None:
        logger.warning(
            f"Locations file not found for variable '{variable}' in {layout.source_dirs()}."
        )
        return None

    df = pd.read_csv(path_locations, low_memory=False, dtype={"Id": str})
    if "Id" not in df.columns:
        logger.warning(f"Locations file '{path_locations}' missing 'Id' column; skipping.")
        return None

    df["Id"] = df["Id"].astype("string").str.strip()
    df = df.dropna(subset=["Id"])
    df = df.loc[df["Id"] != ""].drop_duplicates(subset=["Id"], keep="first")

    cols_to_keep = ["Id", "Name", "Latitude", "Longitude", "HorizontalCoordinateReferenceSystem"]
    df = df[[c for c in cols_to_keep if c in df.columns]].set_index("Id")
    logger.info(
        f"Loaded {len(df):,} unique locations for '{variable}' from "
        f"{path_locations.parent.name}/{path_locations.name}"
    )
    return df


def merge_species(
    species: str,
    available_variables: list[str],
    filtered_dir: Path,
    output_dir: Path,
    logger: ReportLogger,
    *,
    layout: RunLayout | None = None,
    min_obs: int = MIN_OBS,
    min_obs_above_limit: int = MIN_OBS_ABOVE_LIMIT,
    min_years_with_obs: int = MIN_YEARS_WITH_OBS,
    verbose: bool = False,
) -> dict[str, Any]:
    """Run the vectorized merge pipeline for one species and write its JSON & stats."""
    run_layout = layout or RunLayout.from_stage_dir(filtered_dir)

    logger.info("")
    logger.info("=" * 60)
    logger.info(f"Processing species: '{species}'")
    logger.info("=" * 60)

    # 1. Load filtered CSVs for constituents and station metadata
    data = {var: load_filtered_csv(filtered_dir, var, logger) for var in available_variables}

    station_meta: dict[str, dict[str, Any]] = {}
    for variable in available_variables:
        loc_df = load_locations(run_layout, variable, logger)
        if loc_df is None:
            continue
        for loc_id, row in loc_df.iterrows():
            station_meta[str(loc_id)] = {
                "name": _clean_json_scalar(row.get("Name")),
                "latitude": _clean_json_scalar(row.get("Latitude")),
                "longitude": _clean_json_scalar(row.get("Longitude")),
                "crs": _clean_json_scalar(row.get("HorizontalCoordinateReferenceSystem")),
            }

    all_station_ids = sorted(
        {
            str(s).strip()
            for df in data.values()
            if not df.empty and "LocationId" in df.columns
            for s in df["LocationId"].dropna().unique()
            if str(s).strip()
        }
    )
    logger.info(f"Unique stations to process: {len(all_station_ids):,}")

    step_names = [
        "0 - Input (filtered)",
        "1 - Daily median collapse",
        "2 - Solute combination",
        "3 - Min observations gate",
        "4 - Min observations above limit gate",
        "5 - Min years gate",
    ]
    stats: dict[str, dict[str, int]] = {
        name: {"num_obs": 0, "num_stations": 0} for name in step_names
    }
    stats["0 - Input (filtered)"]["num_obs"] = sum(len(df) for df in data.values())
    stats["0 - Input (filtered)"]["num_stations"] = len(all_station_ids)

    # 2. Vectorized daily collapse per constituent variable
    daily_by_var = {var: collapse_variable_daily(df) for var, df in data.items()}
    collapsed_stations = {
        str(s)
        for df_daily in daily_by_var.values()
        if not df_daily.empty
        for s in df_daily.index.get_level_values("station_id").unique()
    }
    stats["1 - Daily median collapse"]["num_obs"] = sum(len(d) for d in daily_by_var.values())
    stats["1 - Daily median collapse"]["num_stations"] = len(collapsed_stations)

    # 3. Combine constituent solutes (vectorized across all stations at once)
    combined_df, nitrate_only_pairs = combine_species_daily(species, daily_by_var)
    if nitrate_only_pairs:
        n_no3_stations = len({s for s, _ in nitrate_only_pairs})
        logger.info(
            f"Nitrate present without Nitrite on {len(nitrate_only_pairs):,} station-date(s) "
            f"across {n_no3_stations:,} station(s); used nitrate alone."
        )
        if verbose:
            for st_id, dt in nitrate_only_pairs:
                logger.warning(
                    f"{st_id} - {dt}: Nitrate present but Nitrite missing. Using nitrate alone."
                )

    json_all_stations: dict[str, Any] = {}

    if not combined_df.empty:
        combined_stations = combined_df.index.get_level_values("station_id").unique()
        stats["2 - Solute combination"]["num_obs"] = len(combined_df)
        stats["2 - Solute combination"]["num_stations"] = len(combined_stations)

        # 4. Apply station-level quality gates per grouped station
        for station_id, group in combined_df.groupby(level="station_id", sort=True):
            st_key = str(station_id)
            n_obs = len(group)
            if n_obs < min_obs:
                continue
            stats["3 - Min observations gate"]["num_obs"] += n_obs
            stats["3 - Min observations gate"]["num_stations"] += 1

            n_above = int((group["remark"] != "<").sum())
            if n_above < min_obs_above_limit:
                continue
            stats["4 - Min observations above limit gate"]["num_obs"] += n_obs
            stats["4 - Min observations above limit gate"]["num_stations"] += 1

            dates = group.index.get_level_values("date")
            n_years = len({str(d)[:4] for d in dates})
            if min_years_with_obs > 0 and n_years < min_years_with_obs:
                continue
            stats["5 - Min years gate"]["num_obs"] += n_obs
            stats["5 - Min years gate"]["num_stations"] += 1

            # Build per-date JSON dict with daily provenance
            data_obs_dict: dict[str, dict[str, Any]] = {}
            for (_, dt), val, remark, n_samp, dl, method, dois in zip(
                group.index,
                group["val"],
                group["remark"],
                group["num_samples"],
                group["detection_limit_mg_L"],
                group["combination_method"],
                group["dois"],
                strict=True,
            ):
                data_obs_dict[str(dt)] = {
                    "val": float(val),
                    "remark": str(remark),
                    "num_samples": int(n_samp),
                    "detection_limit_mg_L": _clean_json_scalar(dl),
                    "combination_method": str(method),
                    "dois": list(dois),
                }

            meta = station_meta.get(st_key, {})
            json_all_stations[st_key] = {
                "location_id": st_key,
                "name": meta.get("name"),
                "latitude": meta.get("latitude"),
                "longitude": meta.get("longitude"),
                "crs": meta.get("crs"),
                "species": species,
                "data_obs_median": float(np.median(group["val"].to_numpy())),
                "data_obs": data_obs_dict,
            }

    # 5. Log summary table
    num_stations = len(json_all_stations)
    logger.info("")
    logger.info(f"Stations retained: {num_stations:,} / {len(all_station_ids):,}")
    if num_stations > 0:
        total_obs = sum(len(v["data_obs"]) for v in json_all_stations.values())
        logger.info(
            f"Total observations: {total_obs:,} (~{total_obs / num_stations:.1f} per station)"
        )

    logger.info("")
    logger.info(f"{'Step':<40} | {'Num. stations':>15} | {'Num. obs.':>15}")
    logger.info("-" * 76)
    for name in step_names:
        n_stat = stats[name]["num_stations"]
        n_obs = stats[name]["num_obs"]
        logger.info(f"{name:<40} | {n_stat:>15,} | {n_obs:>15,}")
    logger.info("-" * 76)

    # 6. Write strict JSON outputs
    stats_path = output_dir / f"stats_{species}.json"
    with stats_path.open("w", encoding="utf-8") as fh:
        json.dump(stats, fh, ensure_ascii=False, indent=4, allow_nan=False)
    logger.info(f"Wrote stats to: {stats_path}")

    output_path = output_dir / f"daily-concentration_{species}.json"
    if json_all_stations:
        with output_path.open("w", encoding="utf-8") as fh:
            json.dump(json_all_stations, fh, ensure_ascii=False, indent=4, allow_nan=False)
        logger.info(f"Wrote merged data to: {output_path}")
    else:
        if output_path.is_file():
            output_path.unlink()
            logger.warning(f"Removed stale merged file '{output_path.name}' (0 stations retained).")
        logger.warning(
            f"No stations passed all quality gates for '{species}'. No data file written."
        )

    return json_all_stations


def run_merge(
    input_path: Path,
    *,
    output_dir: Path | None = None,
    species_list: list[str] | None = None,
    min_obs: int = MIN_OBS,
    min_obs_above_limit: int = MIN_OBS_ABOVE_LIMIT,
    min_years_with_obs: int = MIN_YEARS_WITH_OBS,
    verbose: bool = False,
) -> dict[str, int]:
    """Run merge for all (or selected) species from a filtered/ or run directory."""
    resolved = Path(input_path).resolve()
    if not resolved.is_dir():
        raise FileNotFoundError(f"Directory '{resolved}' does not exist.")

    layout = RunLayout.from_stage_dir(resolved)
    filtered_dir = resolved if resolved.name == "filtered" else layout.filtered
    if not filtered_dir.is_dir():
        raise FileNotFoundError(f"Filtered directory '{filtered_dir}' does not exist.")

    target_dir = Path(output_dir).resolve() if output_dir is not None else layout.merged
    target_dir.mkdir(parents=True, exist_ok=True)

    target_species = species_list or list(SPECIES)
    for sp in target_species:
        if sp not in SPECIES:
            raise ValueError(f"Unknown species {sp!r}. Valid species: {list(SPECIES)}")

    retained: dict[str, int] = {}
    with ReportLogger(target_dir) as logger:
        logger.info("=" * 60)
        logger.info("Starting merge process")
        logger.info(f"Input:  {filtered_dir}")
        logger.info(f"Output: {target_dir}")

        for species in target_species:
            available = check_files(species, filtered_dir, logger)
            if not available:
                continue
            stations = merge_species(
                species,
                available,
                filtered_dir,
                target_dir,
                logger,
                layout=layout,
                min_obs=min_obs,
                min_obs_above_limit=min_obs_above_limit,
                min_years_with_obs=min_years_with_obs,
                verbose=verbose,
            )
            retained[species] = len(stations)

        logger.info("")
        logger.info("Merge process complete.")

    return retained


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Merge filtered DataStream observations into combined species time series."
    )
    parser.add_argument(
        "filtered_dir",
        type=Path,
        help="Path to the filtered/ directory or run directory (e.g. data/consolidated/<date>/).",
    )
    parser.add_argument(
        "-o",
        "--output-dir",
        type=Path,
        default=None,
        help="Optional output directory (default: <run_dir>/merged).",
    )
    parser.add_argument(
        "--species",
        nargs="+",
        default=None,
        help=f"Optional subset of species to merge (choices: {', '.join(SPECIES)}).",
    )
    parser.add_argument(
        "--verbose",
        action="store_true",
        help="Log every individual nitrate-only date warning.",
    )
    return parser


def main() -> None:
    parser = build_parser()
    args = parser.parse_args()

    try:
        run_merge(
            args.filtered_dir,
            output_dir=args.output_dir,
            species_list=args.species,
            verbose=args.verbose,
        )
    except Exception as err:
        print(f"Error: {err}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
