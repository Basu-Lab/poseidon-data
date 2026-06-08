"""
Merge filtered observations per variable into combined species time series.
The merging process is documented in the README.md file at `src/utils/filters/README.md`.
This is a CLI script that takes the path to a filtered data directory and outputs one
JSON file per species to `data/<date>/merged/`. A log is saved in the same folder.

Metadata:
    Original author: Juliane Mai (July 28, 2025)
    Maintainer: Manuel Álvarez Chaves (since June 3, 2026)

Usage
-----
    python src/3_merge_filtered_data.py <path_to_filtered_dir>

Example
-------
    python src/3_merge_filtered_data.py data/20260603/filtered/
"""

import argparse
import json
import sys
from datetime import date as Date
from pathlib import Path

import numpy as np
import pandas as pd
from tqdm import tqdm
from utils.logger import ReportLogger

# ---------------------------------------------------------------------------
# Species registry
# Maps each species to the constituent variables that will be merged.
# Variable names must match those in the VARIABLES dict in 2_filter_raw_data_from_datastream.py.
# ---------------------------------------------------------------------------
SPECIES: dict[str, list[str]] = {
    "nitrate":                      ["Nitrate", "Nitrite", "Inorganic nitrogen (nitrate and nitrite)"],
    # "organic-nitrogen":             ["Organic Nitrogen"],
    "total-nitrogen":               ["Total Nitrogen, mixed forms"],
    # "total-phosphorus":             ["Total Phosphorus, mixed forms"],
    "orthophosphate":               ["Orthophosphate"],
    "soluble-reactive-phosphorus":  ["Soluble Reactive Phosphorus (SRP)"],
}

# Mapping from variable name to filtered CSV file stem.
# Must stay in sync with the VARIABLES dict in 2_filter_raw_data_from_datastream.py.
VARIABLE_TO_STEM: dict[str, str] = {
    "Inorganic nitrogen (ammonia, nitrate and nitrite)": "inorganic-nitrogen-ammonia-nitrate-and-nitrite",
    "Inorganic nitrogen (nitrate and nitrite)":          "inorganic-nitrogen-nitrate-and-nitrite",
    "Nitrate":                                           "nitrate",
    "Nitrite":                                           "nitrite",
    "Organic Nitrogen":                                  "organic-nitrogen",
    "Orthophosphate":                                    "orthophosphate",
    "Soluble Reactive Phosphorus (SRP)":                 "soluble-reactive-phosphorus-srp",
    "Total Nitrogen, mixed forms":                       "total-nitrogen-mixed-forms",
    "Total Phosphorus, mixed forms":                     "total-phosphorus-mixed-forms",
}

# ---------------------------------------------------------------------------
# Station-level quality gate constants
# ---------------------------------------------------------------------------
MIN_OBS             = 30  # Minimum total observations per station
MIN_OBS_ABOVE_LIMIT = 30  # Minimum observations above detection limit per station
MIN_YEARS_WITH_OBS  = 0   # Minimum distinct years with observations per station (0 = no minimum)

# ---------------------------------------------------------------------------
# Detection condition strings that indicate a value is at or below the
# detection/quantification limit. Used to assign remark = '<'.
# ---------------------------------------------------------------------------
BELOW_LIMIT_CONDITIONS = {
    "Below Detection/Quantification Limit",
    "Below Detection/Quantification Limit (Recovered)",
    "Zero value set to median detection limit this method (Recovered)",
    "Zero value set to median detection limit all methods (Recovered)",
    "Imputed from station median detection limit",  # set by _imputation_fallback in base_filter.py
    "(Recovered)",
}


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def get_remark(condition: str) -> str:
    """Return '<' if the detection condition indicates a value at or below the limit, else ''."""
    return "<" if condition in BELOW_LIMIT_CONDITIONS else ""


def check_files(species: str, filtered_dir: Path, logger: ReportLogger) -> list[str]:
    """Check which constituent variable files exist for a species.

    Logs a warning if fewer files are found than expected.
    Returns the list of variables for which a filtered CSV exists.
    """
    variables  = SPECIES[species]
    found      = []
    missing    = []

    for variable in variables:
        stem = VARIABLE_TO_STEM[variable]
        path = filtered_dir / f"observations_{stem}.csv"
        if path.exists():
            found.append(variable)
        else:
            missing.append(variable)

    n_expected = len(variables)
    n_found    = len(found)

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
    """Load the filtered CSV for a given variable."""
    stem = VARIABLE_TO_STEM[variable]
    path = filtered_dir / f"observations_{stem}.csv"
    df   = pd.read_csv(path, low_memory=False)
    logger.info(f"Loaded {len(df):,} observations for '{variable}' from {path.name}")
    return df


def load_locations(filtered_dir: Path, variable: str, logger: ReportLogger) -> pd.DataFrame | None:
    """Load the locations CSV for a given variable from the sibling raw/ directory.

    Returns a DataFrame indexed by 'Id' with columns Name, Latitude, Longitude,
    and HorizontalCoordinateReferenceSystem, or None if the file is not found.
    """
    stem     = VARIABLE_TO_STEM[variable]
    raw_dir  = filtered_dir.parent / "raw"
    path     = raw_dir / f"locations_{stem}.csv"
    if not path.exists():
        logger.warning(f"Locations file not found for variable '{variable}': {path}")
        return None
    df = pd.read_csv(path, low_memory=False)
    keep = ["Id", "Name", "Latitude", "Longitude", "HorizontalCoordinateReferenceSystem"]
    df   = df[[c for c in keep if c in df.columns]].set_index("Id")
    logger.info(f"Loaded {len(df):,} locations for '{variable}' from {path.name}")
    return df


def collapse_to_daily_median(records: list[dict]) -> dict:
    """Collapse a list of {val, remark} dicts to a single {val, remark} using the median.

    If any observation is below the detection limit, the merged remark is '<'.
    """
    vals   = [r["val"]    for r in records]
    remarks = [r["remark"] for r in records]
    median = float(np.median(vals))
    idx    = int(np.argmin(np.abs(np.array(vals) - median)))
    remark = "<" if "<" in remarks else remarks[idx]
    return {"val": median, "remark": remark}


def combine_solutes(species: str, data_obs: dict[str, dict], date: str, logger: ReportLogger) -> dict | None:
    """Combine observations from multiple variables for a single date into one {val, remark}.

    Returns None if the date should be discarded (e.g. only Nitrite present for nitrate).
    """
    if species == "nitrate":
        # NOTE: The combination rules below should be reviewed with supervisor.
        # Specifically: (1) whether to discard dates with only Nitrite and no Nitrate,
        # and (2) whether to use Nitrate alone on dates where Nitrite is missing.
        has_inorganic = "Inorganic nitrogen (nitrate and nitrite)" in data_obs and date in data_obs["Inorganic nitrogen (nitrate and nitrite)"]
        has_nitrate   = "Nitrate" in data_obs and date in data_obs["Nitrate"]
        has_nitrite   = "Nitrite" in data_obs and date in data_obs["Nitrite"]

        if has_inorganic:
            # Inorganic N (NO3+NO2) takes priority
            return data_obs["Inorganic nitrogen (nitrate and nitrite)"][date]
        elif has_nitrate and has_nitrite:
            val    = data_obs["Nitrate"][date]["val"] + data_obs["Nitrite"][date]["val"]
            remark = "<" if "<" in (data_obs["Nitrate"][date]["remark"], data_obs["Nitrite"][date]["remark"]) else ""
            return {"val": val, "remark": remark}
        elif has_nitrate:
            # NOTE: Using Nitrate alone when Nitrite is missing — check with supervisor.
            logger.warning(f"Date {date}: Nitrate present but Nitrite missing. Using Nitrate alone.")
            return data_obs["Nitrate"][date]
        else:
            # Only Nitrite present — discard this date.
            # NOTE: Discarding dates with only Nitrite — check with supervisor.
            return None

    # Single-variable species: return the observation directly
    variable = SPECIES[species][0]
    return data_obs[variable].get(date)


# ---------------------------------------------------------------------------
# Core merge logic
# ---------------------------------------------------------------------------

def merge_species(
    species: str,
    available_variables: list[str],
    filtered_dir: Path,
    output_dir: Path,
    logger: ReportLogger,
) -> None:
    """Run the full merge pipeline for one species and write the output JSON."""

    logger.info("")
    logger.info("=" * 60)
    logger.info(f"Processing species: '{species}'")
    logger.info("=" * 60)

    # ------------------------------------------------------------------
    # 1. Load filtered CSVs and location metadata
    # ------------------------------------------------------------------
    data: dict[str, pd.DataFrame] = {
        variable: load_filtered_csv(filtered_dir, variable, logger)
        for variable in available_variables
    }

    # Build a unified station metadata lookup {LocationId: {name, lat, lon, crs}}
    # across all available variables. Later variables overwrite earlier ones for
    # the same station, which is fine since the coordinates should be identical.
    station_meta: dict = {}
    for variable in available_variables:
        loc_df = load_locations(filtered_dir, variable, logger)
        if loc_df is None:
            continue
        for loc_id, row in loc_df.iterrows():
            station_meta[loc_id] = {
                "name":      row.get("Name"),
                "latitude":  row.get("Latitude"),
                "longitude": row.get("Longitude"),
                "crs":       row.get("HorizontalCoordinateReferenceSystem"),
            }

    # ------------------------------------------------------------------
    # 2. Build union of station IDs across all loaded variables
    # ------------------------------------------------------------------
    stations = np.unique(np.concatenate([df["LocationId"].unique() for df in data.values()]))
    logger.info(f"Unique stations to process: {len(stations):,}")

    # ------------------------------------------------------------------
    # Merge step tracking
    # ------------------------------------------------------------------
    step_names = [
        "0 - Input (filtered)",
        "1 - Daily median collapse",
        "2 - Solute combination",
        "3 - Min observations gate",
        "4 - Min observations above limit gate",
        "5 - Min years gate",
    ]
    step_counts = [0] * len(step_names)

    # ------------------------------------------------------------------
    # 3. Process station by station
    # ------------------------------------------------------------------
    json_all_stations: dict = {}

    for station in tqdm(stations, desc=f"{species}", unit="station", ascii=True):

        # --- Assign remarks and collect per-variable daily observations ---
        data_obs: dict[str, dict[str, list]] = {v: {} for v in available_variables}

        for variable, df in data.items():
            station_df = df[df["LocationId"] == station]
            if station_df.empty:
                continue

            step_counts[0] += len(station_df)

            for _, row in station_df.iterrows():
                date   = Date.fromisoformat(row["ActivityStartDate"])
                val    = row["ResultValue"]
                remark = get_remark(row.get("ResultDetectionCondition", ""))
                record = {"val": val, "remark": remark}
                if date in data_obs[variable]:
                    data_obs[variable][date].append(record)
                else:
                    data_obs[variable][date] = [record]

        # --- Collapse to daily median per variable ---
        for variable in available_variables:
            for date, records in data_obs[variable].items():
                data_obs[variable][date] = collapse_to_daily_median(records)
                step_counts[1] += 1

        # --- Combine solutes across all dates (sorted for sequential iteration) ---
        all_dates = sorted(set(date for variable in available_variables for date in data_obs[variable]))
        data_obs_combined: dict[str, dict] = {}

        for date in all_dates:
            result = combine_solutes(species, data_obs, date, logger)
            if result is not None:
                data_obs_combined[date] = result
                step_counts[2] += 1

        if not data_obs_combined:
            continue

        # --- Quality gate: minimum total observations ---
        if len(data_obs_combined) < MIN_OBS:
            continue
        step_counts[3] += len(data_obs_combined)

        # --- Quality gate: minimum observations above detection limit ---
        n_above = sum(1 for r in data_obs_combined.values() if r["remark"] != "<")
        if n_above < MIN_OBS_ABOVE_LIMIT:
            continue
        step_counts[4] += len(data_obs_combined)

        # --- Quality gate: minimum years with observations ---
        years = np.unique([date.year for date in data_obs_combined])
        if len(years) <= MIN_YEARS_WITH_OBS:
            continue
        step_counts[5] += len(data_obs_combined)

        # --- Station passes all gates: add to output ---
        meta = station_meta.get(station, {})
        json_all_stations[str(station)] = {
            "location_id": str(station),
            "name":        meta.get("name"),
            "latitude":    meta.get("latitude"),
            "longitude":   meta.get("longitude"),
            "crs":         meta.get("crs"),
            "species":         species,
            "data_obs_median": float(np.median([r["val"] for r in data_obs_combined.values()])),
            "data_obs":        {date.isoformat(): obs for date, obs in data_obs_combined.items()},
        }

    # ------------------------------------------------------------------
    # 4. Log summary
    # ------------------------------------------------------------------
    n_stations = len(json_all_stations)
    logger.info("")
    logger.info(f"Stations retained: {n_stations:,} / {len(stations):,}")
    if n_stations > 0:
        total_obs = sum(len(v["data_obs"]) for v in json_all_stations.values())
        logger.info(f"Total observations: {total_obs:,} (~{total_obs / n_stations:.1f} per station)")

    logger.info("")
    logger.info(f"{'Step':<45} | {'Num. obs.':>10}")
    logger.info("-" * 58)
    for name, count in zip(step_names, step_counts):
        logger.info(f"{name:<45} | {count:>10}")
    logger.info("-" * 58)

    # ------------------------------------------------------------------
    # 5. Write outputs
    # ------------------------------------------------------------------
    stats_path = output_dir / f"stats_{species}.json"
    stats      = {name: count for name, count in zip(step_names, step_counts)}
    with open(stats_path, "w", encoding="utf-8") as f:
        json.dump(stats, f, ensure_ascii=False, indent=4)
    logger.info(f"Wrote stats to: {stats_path}")

    if json_all_stations:
        output_path = output_dir / f"daily-concentration_{species}.json"
        with open(output_path, "w", encoding="utf-8") as f:
            json.dump(json_all_stations, f, ensure_ascii=False, indent=4)
        logger.info(f"Wrote merged data to: {output_path}")
    else:
        logger.warning(f"No stations passed all quality gates for '{species}'. No data file written.")


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main() -> None:
    parser = argparse.ArgumentParser(
        description="Merge filtered DataStream observations into species time series."
    )
    parser.add_argument(
        "filtered_dir",
        type=Path,
        help="Path to the filtered data directory (e.g. data/20260603/filtered/).",
    )
    args = parser.parse_args()

    filtered_dir: Path = args.filtered_dir
    if not filtered_dir.is_dir():
        print(f"Error: '{filtered_dir}' is not a directory or does not exist.")
        sys.exit(1)

    output_dir = filtered_dir.parent / "merged"
    output_dir.mkdir(exist_ok=True)

    logger = ReportLogger(output_dir)
    logger.info("=" * 60)
    logger.info("Starting merge process")
    logger.info(f"Input:  {filtered_dir}")
    logger.info(f"Output: {output_dir}")

    for species in SPECIES:
        available = check_files(species, filtered_dir, logger)
        if not available:
            continue
        try:
            merge_species(species, available, filtered_dir, output_dir, logger)
        except Exception as e:
            logger.error(f"Failed to process '{species}': {e}")
            raise

    logger.info("")
    logger.info("Merge process complete.")


if __name__ == "__main__":
    main()
