"""
Merge filtered observations per variable into combined species time series.
This is a CLI script that takes the path to a filtered data directory and outputs one
JSON file per species to `data/<date>/merged/`. A log is saved in the same folder.

Metadata:
    Original author: Juliane Mai (July 28, 2025)
    Maintainer: Manuel Álvarez Chaves (since June 3, 2026)

Usage
-----
    uv run 3-merge <path_to_filtered_dir>

Example
-------
    uv run 3-merge data/2026-06-03/filtered/

Note
----
This script assumes that the filtered data directory is inside the same folder as the 'preprocessed'
(or 'raw') directory which contains the corresponding 'locations_<var>.csv' files. The script will check
'preprocessed/' first, and fall back to 'raw/' to assign station metadata (name, lat, lon, crs) to the merged output.

data/2026-06-03
├── preprocessed (optional)
│   ├── locations_<var>.csv
│   └── ...
├── filtered
│   ├── observations_<var>.csv
│   ├── stats_<var>.json
│   ├── ...
│   └── report.log
├── raw
│   ├── locations_<var>.csv
│   ├── metadata_<var>.csv
│   ├── observations_<var>.csv
│   ├── ...
│   └── report.log
└── merged <- output of this script
"""

import argparse
import json
import sys
from datetime import date as Date
from pathlib import Path

import numpy as np
import pandas as pd
from tqdm import tqdm

from poseidon_data.utils.logger import ReportLogger

# {species: [constituent]}
SPECIES: dict[str, list[str]] = {
    "nitrate":                      ["Nitrate", "Nitrite", "Inorganic nitrogen (nitrate and nitrite)"], # Only case of merger
    # "organic-nitrogen":             ["Organic Nitrogen"],
    "total-nitrogen":               ["Total Nitrogen, mixed forms"],
    "total-phosphorus":             ["Total Phosphorus, mixed forms"],
    "orthophosphate":               ["Orthophosphate"],
    # "soluble-reactive-phosphorus":  ["Soluble Reactive Phosphorus (SRP)"],
}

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
# Station-level threshold constants
# ---------------------------------------------------------------------------
MIN_OBS             = 30  # Minimum total observations per station
MIN_OBS_ABOVE_LIMIT = 30  # Minimum observations above detection limit per station
MIN_YEARS_WITH_OBS  = 0   # Minimum distinct years with observations per station (0 = no minimum)

# Conditions to assign a remark of '<' for observations at or below the detection limit
BELOW_LIMIT_CONDITIONS = {
    "Below Detection/Quantification Limit",
    "Below Detection/Quantification Limit (Recovered)",
    "Zero value set to median detection limit this method (Recovered)",
    "Zero value set to median detection limit all methods (Recovered)",
    "Imputed from station median detection limit",  # set by _imputation_fallback in base_filter.py
    "(Recovered)",
}

def get_remark(condition: str) -> str:
    """Return '<' if the detection condition indicates a value at or below the limit, else ''."""
    return "<" if condition in BELOW_LIMIT_CONDITIONS else ""


def check_files(species: str, filtered_dir: Path, logger: ReportLogger) -> list[str]:
    """Check which constituent variable files exist for a species.

    Logs a warning if fewer files are found than expected.
    Returns the list of constituents for which a filtered CSV exists.
    """
    constituents = SPECIES[species]
    found, missing = [], []

    for const in constituents:
        stem = VARIABLE_TO_STEM[const]
        path = filtered_dir / f"observations_{stem}.csv"
        if path.exists():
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
    """Load the filtered CSV for a given variable."""
    stem = VARIABLE_TO_STEM[variable]
    path = filtered_dir / f"observations_{stem}.csv"
    df = pd.read_csv(path, low_memory=False, dtype={"LocationId": str})
    logger.info(f"Loaded {len(df):,} observations for '{variable}' from {path.name}")
    return df


def load_locations(filtered_dir: Path, variable: str, logger: ReportLogger) -> pd.DataFrame | None:
    """Load the locations CSV for a given variable, checking preprocessed/ first, then raw/."""
    stem = VARIABLE_TO_STEM[variable]

    # Priority 1: preprocessed directory
    path_locations = filtered_dir.parent / "preprocessed" / f"locations_{stem}.csv"

    # Priority 2: fallback to raw directory
    if not path_locations.exists():
        path_locations = filtered_dir.parent / "raw" / f"locations_{stem}.csv"
        
    # Priority 3: fallback to our new consolidated folders
    if not path_locations.exists():
        path_locations = filtered_dir.parent / "raw_compiled" / f"locations_{stem}.csv"

    if not path_locations.exists():
        logger.warning(f"Locations file not found for variable '{variable}' in expected directories.")
        return None

    df = pd.read_csv(path_locations, low_memory=False, dtype={"Id": str})    
    cols_to_keep = ["Id", "Name", "Latitude", "Longitude", "HorizontalCoordinateReferenceSystem"]
    df = df[[c for c in cols_to_keep if c in df.columns]].set_index("Id")
    logger.info(f"Loaded {len(df):,} locations for '{variable}' from {path_locations.parent.name}/{path_locations.name}")
    return df


def collapse_to_daily_median(records: list[dict]) -> dict:
    """Collapse a list of {val, remark} dicts to a single {val, remark} using the median.

    If **any** observation is below the detection limit, the merged remark is '<'.
    """
    vals = [r["val"] for r in records]
    remarks = [r["remark"] for r in records]
    median = float(np.median(vals))
    idx = int(np.argmin(np.abs(np.array(vals) - median))) # Find the index of the value closest to the median
    remark = "<" if "<" in remarks else remarks[idx]
    return {"val": median, "remark": remark}


def combine_solutes(species: str, data_obs: dict[str, dict], station: str, date: str, logger: ReportLogger) -> dict | None:
    """Combine observations from multiple variables for a single date into one {val, remark}.

    Returns None if the date should be discarded (e.g. only Nitrite present for nitrate).
    """
    num_constituents = len(SPECIES[species])
    if num_constituents == 1:
        # Only one constituent, return the observation directly
        variable = SPECIES[species][0]
        return data_obs[variable].get(date)

    # Only the nitrate has multiple constituents. Here is the logic to combine them:
    if species == "nitrate":
        inorganic = data_obs.get("Inorganic nitrogen (nitrate and nitrite)", {}).get(date)
        nitrate   = data_obs.get("Nitrate", {}).get(date)
        nitrite   = data_obs.get("Nitrite", {}).get(date)

        if inorganic:
            return inorganic

        if nitrate and nitrite:
            val = nitrate["val"] + nitrite["val"]
            remark = "<" if "<" in (nitrate["remark"], nitrite["remark"]) else ""
            return {"val": val, "remark": remark}

        if nitrate:
            logger.warning(f"{station} - {date}: Nitrate present but Nitrite missing. Using nitrate alone.")
            return nitrate

    return None # Only nitrite present, discard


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

    # Load filtered CSVs for constituents and location metadata
    data = {var: load_filtered_csv(filtered_dir, var, logger) for var in available_variables}

    # Build a unified station metadata lookup {LocationId: {name, lat, lon, crs}}
    # across all available variables. Later variables overwrite earlier ones for
    # the same station, which is fine since the coordinates should be identical.
    station_meta: dict = {}
    for variable in available_variables:
        loc_df = load_locations(filtered_dir, variable, logger)
        if loc_df is None:
            continue
        for loc_id, row in loc_df.iterrows():
            station_meta[str(loc_id)] = {
                "name": row.get("Name"),
                "latitude": row.get("Latitude"),
                "longitude": row.get("Longitude"),
                "crs": row.get("HorizontalCoordinateReferenceSystem"),
            }

    # Build union of station IDs across all loaded variables
    stations = np.unique(np.concatenate([df["LocationId"].unique() for df in data.values()]))
    logger.info(f"Unique stations to process: {len(stations):,}")

    # Initialize step counts for logging
    step_names = [
        "0 - Input (filtered)",
        "1 - Daily median collapse",
        "2 - Solute combination",
        "3 - Min observations gate",
        "4 - Min observations above limit gate",
        "5 - Min years gate",
    ]

    stats = {name: {"num_obs": 0, "num_stations": 0} for name in step_names}

    # Initial values
    stats["0 - Input (filtered)"]["num_obs"] = sum(len(df) for df in data.values())
    stats["0 - Input (filtered)"]["num_stations"] = len(stations)

    # Process each station
    json_all_stations: dict = {}

    for station in tqdm(stations, desc=f"{species}", unit="station", ascii=True):

        # Assign remarks and collect per-variable daily observations
        data_obs: dict[str, dict[str, list]] = {v: {} for v in available_variables}

        for variable, df in data.items():
            station_df = df[df["LocationId"] == station]
            if station_df.empty:
                continue

            for _, row in station_df.iterrows():
                date = Date.fromisoformat(row["ActivityStartDate"])
                val = row["ResultValue"]
                remark = get_remark(row.get("ResultDetectionCondition", ""))
                record = {"val": val, "remark": remark}
                if date in data_obs[variable]:
                    data_obs[variable][date].append(record)
                else:
                    data_obs[variable][date] = [record]

        # Collapse to daily median per variable
        collapsed_obs_count = 0
        for variable in available_variables:
            for date, records in data_obs[variable].items():
                data_obs[variable][date] = collapse_to_daily_median(records)
                collapsed_obs_count += 1
        
        if collapsed_obs_count > 0:
            stats["1 - Daily median collapse"]["num_obs"] += collapsed_obs_count
            stats["1 - Daily median collapse"]["num_stations"] += 1

        # Combine solutes across all dates (sorted for sequential iteration)
        all_dates = sorted(set(date for variable in available_variables for date in data_obs[variable]))
        data_obs_combined: dict[str, dict] = {}

        for date in all_dates:
            result = combine_solutes(species, data_obs, station, date, logger)
            if result is not None:
                data_obs_combined[date] = result

        combined_obs_count = len(data_obs_combined)
        if combined_obs_count > 0:
            stats["2 - Solute combination"]["num_obs"] += combined_obs_count
            stats["2 - Solute combination"]["num_stations"] += 1
        else:
            continue  # Stop processing this station if no combined data exists

        # Check minimum total observations
        if len(data_obs_combined) < MIN_OBS:
            continue
        stats["3 - Min observations gate"]["num_obs"] += len(data_obs_combined)
        stats["3 - Min observations gate"]["num_stations"] += 1

        # Check minimum observations above detection limit
        num_above = sum(1 for r in data_obs_combined.values() if r["remark"] != "<")
        if num_above < MIN_OBS_ABOVE_LIMIT:
            continue
        stats["4 - Min observations above limit gate"]["num_obs"] += len(data_obs_combined)
        stats["4 - Min observations above limit gate"]["num_stations"] += 1

        # Check minimum years with observations
        years = np.unique([date.year for date in data_obs_combined])
        if len(years) <= MIN_YEARS_WITH_OBS:
            continue
        stats["5 - Min years gate"]["num_obs"] += len(data_obs_combined)
        stats["5 - Min years gate"]["num_stations"] += 1

        # If a station passes all checks, add it to the final JSON output
        meta = station_meta.get(str(station), {})
        json_all_stations[str(station)] = {
            "location_id": str(station),
            "name":        meta.get("name"),
            "latitude":    meta.get("latitude"),
            "longitude":   meta.get("longitude"),
            "crs":         meta.get("crs"),
            "species":     species,
            "data_obs_median": float(np.median([r["val"] for r in data_obs_combined.values()])),
            "data_obs":        {date.isoformat(): obs for date, obs in data_obs_combined.items()},
        }

    # Log summary statistics
    num_stations = len(json_all_stations)
    logger.info("")
    logger.info(f"Stations retained: {num_stations:,} / {len(stations):,}")
    if num_stations > 0:
        total_obs = sum(len(v["data_obs"]) for v in json_all_stations.values())
        logger.info(f"Total observations: {total_obs:,} (~{total_obs / num_stations:.1f} per station)")

    logger.info("")
    logger.info(f"{'Step':<40} | {'Num. stations':>15} | {'Num. obs.':>15}")
    logger.info("-" * 76)
    for name in step_names:
        n_stat = stats[name]["num_stations"]
        n_obs = stats[name]["num_obs"]
        logger.info(f"{name:<40} | {n_stat:>15,} | {n_obs:>15,}")
    logger.info("-" * 76)

    # Write outputs
    stats_path = output_dir / f"stats_{species}.json"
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


def main() -> None:
    parser = argparse.ArgumentParser(description="Merge filtered DataStream observations into species time series.")
    parser.add_argument("filtered_dir", type=Path, help="Path to the filtered data directory (e.g. data/20260603/filtered/).")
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
