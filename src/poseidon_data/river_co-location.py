"""
Co-locate WQ and Q (HYDAT) stations along the river network.
Stations are snapped to the nearest river link within 5 km, preferring GEOGLOWS v2 over HydroRIVERS. Connected links
of equal Strahler order are merged into a single river segment, and each WQ station is paired with the closest Q
station within 5 km on the same merged segment of the same dataset.

Metadata:
    Author: Manuel Álvarez Chaves (Oct. 8, 2026)

Usage
-----
    uv run python src/poseidon_data/river_co-location.py <path_to_gis_dir>
        [--q-stations <path>] [--geoglows-dir <path>] [--hydrorivers <path>]

Output: <gis_dir>/colocation-map_river.json ({wq_id: q_id})
"""

import argparse
import json
import sys
from pathlib import Path

import geopandas as gpd
import pandas as pd
from tqdm import tqdm

from poseidon_data.utils.paths import (
    DIR_GEOGLOWS_STREAMS,
    PATH_HYDAT_STATIONS,
    PATH_HYDRORIVERS,
)
from poseidon_data.utils.spatial import (
    attach_nearest_link,
    colocate_and_filter,
    compute_merged_linkno,
    find_name_from_path,
)

EPSG_CANADA = "EPSG:3978"

DEFAULT_Q_STATIONS = PATH_HYDAT_STATIONS
DEFAULT_GEOGLOWS_DIR = DIR_GEOGLOWS_STREAMS
DEFAULT_HYDRORIVERS = PATH_HYDRORIVERS

# River datasets in order of preference: a station is only matched to HydroRIVERS if there is no
# GEOGLOWS link within the maximum distance
DATASET_PRIORITY = ["GEOGLOWSv2", "HydroRIVERS"]

MAX_DISTANCE_M = 5000


def match_stations(
    stations: dict[str, tuple[gpd.GeoDataFrame, str]],
    rivers_files: list[Path],
    max_distance: float,
) -> dict[str, gpd.GeoDataFrame]:
    """Find the nearest river link for each station across multiple river datasets.

    `stations` maps a label to a (GeoDataFrame, ID column) tuple. Each river file is read only once
    and used for all station sets. Each station keeps a single match: the closest link of the most
    preferred dataset (see `DATASET_PRIORITY`) within `max_distance`.
    """
    all_matches = {label: [] for label in stations}

    for f in tqdm(rivers_files, desc="Matching stations to rivers", ascii=True):
        ds_name = find_name_from_path(f)
        rivers_gdf = gpd.read_file(f).to_crs(EPSG_CANADA)
        rivers_gdf = compute_merged_linkno(rivers_gdf, ds_name)

        for label, (stations_gdf, _) in stations.items():
            matched_gdf = attach_nearest_link(stations_gdf, rivers_gdf)
            # Filter by max distance immediately
            filtered_gdf = matched_gdf[
                matched_gdf["dist-between-point-to-link_m"] <= max_distance
            ]
            all_matches[label].append(filtered_gdf.assign(river_dataset=ds_name))

    stations_with_rivers = {}
    for label, (_, id_col) in stations.items():
        # Combine all matches and keep one per station: preferred dataset first, then closest link
        matches = pd.concat(all_matches[label], ignore_index=True)
        matches["dataset_priority"] = matches["river_dataset"].map(
            DATASET_PRIORITY.index
        )
        matches = (
            matches.sort_values(
                by=["dataset_priority", "dist-between-point-to-link_m"], kind="stable"
            )
            .drop_duplicates(subset=id_col, keep="first")
            .drop(columns=["dataset_priority"])
            .reset_index(drop=True)
        )

        # Restore GeoDataFrame properties
        stations_with_rivers[label] = gpd.GeoDataFrame(
            matches, geometry="geometry", crs=EPSG_CANADA
        )

    return stations_with_rivers


def main():
    parser = argparse.ArgumentParser(
        description="Co-locate WQ and Q stations based on river networks."
    )
    parser.add_argument(
        "gis_dir",
        type=Path,
        help="Path to the GIS directory containing 'station-locations_wq.geojson'.",
    )
    parser.add_argument(
        "--q-stations",
        type=Path,
        default=DEFAULT_Q_STATIONS,
        help="Path to the HYDAT Q stations GeoJSON.",
    )
    parser.add_argument(
        "--geoglows-dir",
        type=Path,
        default=DEFAULT_GEOGLOWS_DIR,
        help="Path to the GEOGLOWSv2 streams directory containing .gpkg files.",
    )
    parser.add_argument(
        "--hydrorivers",
        type=Path,
        default=DEFAULT_HYDRORIVERS,
        help="Path to the HydroRIVERS shapefile.",
    )

    args = parser.parse_args()

    gis_dir: Path = args.gis_dir
    path_wq_stations = gis_dir / "station-locations_wq.geojson"

    # Validate inputs
    for path in [
        gis_dir,
        path_wq_stations,
        args.q_stations,
        args.geoglows_dir,
        args.hydrorivers,
    ]:
        if not path.exists():
            print(f"Error: Required path not found: {path}")
            sys.exit(1)

    # Collect River Files
    geoglows_files = sorted(args.geoglows_dir.glob("*.gpkg"), reverse=True)
    rivers_files = geoglows_files + [args.hydrorivers]

    print("River datasets to process:")
    for idx, f in enumerate(rivers_files):
        print(f"  {idx}: {f.name}")
    print()

    # Load WQ Stations
    wq_stations = gpd.read_file(path_wq_stations).to_crs(EPSG_CANADA)
    print(f"Num. WQ stations: {len(wq_stations)}")

    # Load Q Stations
    q_stations = gpd.read_file(args.q_stations).to_crs(EPSG_CANADA)
    print(f"Num. Q stations: {len(q_stations)}")
    print()

    # Match Stations to Rivers
    matched = match_stations(
        {"WQ": (wq_stations, "gauge_id"), "Q": (q_stations, "StationNum")},
        rivers_files,
        max_distance=MAX_DISTANCE_M,
    )
    wq_stations_with_rivers = matched["WQ"].rename(
        columns={
            "dist-between-point-to-link_m": "distance-to-river_WQ",
            "merged_LINKNO": "merged_LINKNO_WQ",
        }
    )
    q_stations_with_rivers = matched["Q"].rename(
        columns={
            "dist-between-point-to-link_m": "distance-to-river_Q",
            "merged_LINKNO": "merged_LINKNO_Q",
        }
    )

    for label, gdf in [("WQ", wq_stations_with_rivers), ("Q", q_stations_with_rivers)]:
        per_dataset = ", ".join(
            f"{k}: {v}" for k, v in gdf["river_dataset"].value_counts().items()
        )
        print(f"Num. {label} stations with rivers: {len(gdf)} ({per_dataset})")
    print()

    # Co-locate and Filter
    thresholds = [100, 500, 1000, 2000, 5000, 10000]
    print("Testing distance thresholds:")
    for t in thresholds:
        colocated_test = colocate_and_filter(
            wq_stations_with_rivers, q_stations_with_rivers, max_distance=t
        )
        print(f"  Num. colocated stations within {t:<5} m: {len(colocated_test)}")

    # Final Execution at 5000m
    final_threshold = MAX_DISTANCE_M
    colocated_stations = colocate_and_filter(
        wq_stations_with_rivers, q_stations_with_rivers, max_distance=final_threshold
    )

    print(
        f"\nFinal num. colocated stations (<= {final_threshold}m, filtered): {len(colocated_stations)}"
    )

    # Build and Export JSON Map
    colocated_map = dict(
        sorted(zip(colocated_stations["gauge_id"], colocated_stations["StationNum"]))
    )

    path_output_json = gis_dir / "colocation-map_river.json"
    with path_output_json.open("w", encoding="utf-8") as f:
        json.dump(colocated_map, f, indent=4)
    print(f"Exported colocated map to: {path_output_json}")


if __name__ == "__main__":
    main()
