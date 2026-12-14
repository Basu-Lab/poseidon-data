"""
Co-locate WQ and Q (HYDAT) stations by comparing their upstream basins.
For every WQ station, all Q stations within 5 km are candidates. Both basins are delineated with `delineator` and the
closest Q station whose basin overlaps the WQ basin by >= 95% in both directions is kept. Delineated basins are cached
in `<gis_dir>/basins/{wq,q}/` and re-delineated only if the station moved.

Metadata:
    Author: Manuel Álvarez Chaves (Oct. 8, 2026)

Usage
-----
    uv run python -m poseidon_data.basin_colocation <path_to_gis_dir> [--q-stations <HYDAT_Stations.geojson>]

Outputs (in <gis_dir>)
----------------------
    colocation-map_basin.json        {wq_id: q_id}
    colocation-report_basin.txt      areas, snap distances and overlaps of every pair tested
    basins/{wq,q}/<id>.geojson       cached basins
"""

import argparse
import json
import math
import sys
from pathlib import Path

import geopandas as gpd
from delineator import DelineatorConfig, delineate
from tqdm import tqdm

from poseidon_data.utils.paths import PATH_HYDAT_STATIONS
from poseidon_data.utils.spatial import find_candidates

EPSG_CANADA = "EPSG:3978"  # Canada Atlas Lambert (equal-area)
EPSG_WGS84 = "EPSG:4326"

DEFAULT_PATH_HYDAT = PATH_HYDAT_STATIONS

MAX_DISTANCE_M = 5000
MIN_OVERLAP_PCT = 95.0

def get_delineator_config() -> DelineatorConfig:
    """Build the default delineator configuration lazily to avoid import-time I/O."""
    return DelineatorConfig(
        auto_download=True,
        high_res=True,
        rivers=False,
        outlets=True,  # Needed to report how far the outlet was snapped
        fill=True,
        simplify=False,
        search_dist=10,  # km
        output_format="geojson",
    )


def delineate_basin(
    lat: float, lon: float, config: DelineatorConfig | None = None
) -> gpd.GeoDataFrame:
    """Delineate the watershed of an outlet in WGS84 coordinates.

    The requested outlet and the distance (m) to the snapped outlet are stored as columns so that
    cached basins can be validated and snapping can be reviewed.
    """
    if config is None:
        config = get_delineator_config()
    watershed, _, outlets = delineate(lat, lon, config)
    if watershed is None or watershed.empty:
        raise ValueError("Delineator returned no watershed")

    snap_dist = math.nan
    if outlets is not None and "snapped" in outlets["type"].values:
        points = outlets.set_index("type").geometry.to_crs(EPSG_CANADA)
        snap_dist = points["requested"].distance(points["snapped"])

    return watershed.assign(outlet_lat=lat, outlet_lon=lon, snap_dist_m=snap_dist)


def load_or_delineate(
    station_id: str, lat: float, lon: float, cache_dir: Path
) -> gpd.GeoDataFrame:
    """Load a cached basin if it was delineated from the same outlet, otherwise delineate it."""
    path = cache_dir / f"{station_id}.geojson"

    if path.exists():
        cached = gpd.read_file(path)
        if (
            {"outlet_lat", "outlet_lon"} <= set(cached.columns)
            and math.isclose(cached["outlet_lat"].iloc[0], lat, abs_tol=1e-6)
            and math.isclose(cached["outlet_lon"].iloc[0], lon, abs_tol=1e-6)
        ):
            return cached

    watershed = delineate_basin(lat, lon)
    watershed.to_file(path, driver="GeoJSON")
    return watershed


def main():
    parser = argparse.ArgumentParser(
        description="Co-locate WQ and Q stations based on watershed overlap."
    )
    parser.add_argument(
        "gis_dir",
        type=Path,
        help="Path to the GIS directory containing 'station-locations_wq.geojson' (e.g., data/2026-10-07/gis)",
    )
    parser.add_argument(
        "--q-stations",
        type=Path,
        default=DEFAULT_PATH_HYDAT,
        help="Path to the HYDAT Q stations GeoJSON.",
    )
    args = parser.parse_args()

    gis_dir: Path = args.gis_dir
    q_stations_path: Path = args.q_stations

    if not gis_dir.is_dir():
        print(f"Error: GIS directory '{gis_dir}' does not exist.")
        sys.exit(1)

    if not q_stations_path.exists():
        print(f"Error: Q stations file '{q_stations_path}' does not exist.")
        sys.exit(1)

    # Define dynamic paths based on the input GIS directory
    wq_stations_path = gis_dir / "station-locations_wq.geojson"
    path_colocation_map = gis_dir / "colocation-map_basin.json"
    path_report = gis_dir / "colocation-report_basin.txt"
    cache_dirs = {"WQ": gis_dir / "basins" / "wq", "Q": gis_dir / "basins" / "q"}

    for d in cache_dirs.values():
        d.mkdir(parents=True, exist_ok=True)

    if not wq_stations_path.exists():
        print(f"Error: WQ stations file not found at '{wq_stations_path}'.")
        sys.exit(1)

    print("Loading station locations...")
    wq_stations = gpd.read_file(wq_stations_path).to_crs(EPSG_CANADA)
    q_stations = gpd.read_file(q_stations_path).to_crs(EPSG_CANADA)

    # WGS84 outlet coordinates used for the delineation
    outlets = {}
    for label, gdf, id_col in [
        ("WQ", wq_stations, "gauge_id"),
        ("Q", q_stations, "StationNum"),
    ]:
        geom = gdf.geometry.to_crs(EPSG_WGS84)
        outlets[label] = dict(zip(gdf[id_col], zip(geom.y, geom.x)))

    # All Q stations within the maximum distance of each WQ station, closest first
    candidates = find_candidates(
        wq_stations, q_stations, MAX_DISTANCE_M, distance_col="distance"
    ).sort_values(by=["gauge_id", "distance", "StationNum"], kind="stable")
    candidates_by_wq = candidates.groupby("gauge_id", sort=True)["StationNum"].agg(list)

    report = "Co-location Report\n"
    report += f"Number of WQ stations with Q stations within {MAX_DISTANCE_M} m: {len(candidates_by_wq)}\n"
    report += f"Number of candidate pairs: {len(candidates)}\n"

    table = (
        f"{'WQ ID':<15} | {'Area WQ (km²)':<15} | {'Snap WQ (m)':<12} | {'Q ID':<15} | {'Area Q (km²)':<15} | "
        f"{'Snap Q (m)':<12} | {'WQ in Q (%)':<15} | {'Q in WQ (%)':<15} | {'Passes':<10}"
    )
    table += "\n" + "-" * len(table)

    # Basins delineated or loaded in this run (None when the delineation failed)
    basins: dict[tuple[str, str], gpd.GeoDataFrame | None] = {}

    def get_basin(label: str, station_id: str) -> gpd.GeoDataFrame | None:
        key = (label, station_id)
        if key not in basins:
            lat, lon = outlets[label][station_id]
            try:
                basins[key] = load_or_delineate(
                    station_id, lat, lon, cache_dirs[label]
                ).to_crs(EPSG_CANADA)
            except Exception as e:
                print(
                    f"\nFailed to delineate watershed for {label} station: {station_id}. Error: {e}"
                )
                basins[key] = None
        return basins[key]

    final_pairs = {}

    print("\nProcessing candidate pairs and delineating watersheds...")
    print(
        f"WQ stations to process: {len(candidates_by_wq)} ({len(candidates)} candidate pairs)\n"
    )

    for wq_id, q_ids in tqdm(
        candidates_by_wq.items(),
        total=len(candidates_by_wq),
        ascii=True,
        desc="Processing pairs",
    ):
        wq_proj = get_basin("WQ", wq_id)
        if wq_proj is None:
            continue

        # Try the Q stations from closest to farthest and keep the first one that passes
        for q_id in q_ids:
            q_proj = get_basin("Q", q_id)
            if q_proj is None:
                continue

            try:
                intersection = gpd.overlay(wq_proj, q_proj, how="intersection")
            except Exception as e:
                print(f"\nFailed to intersect basins of {wq_id} and {q_id}. Error: {e}")
                continue

            # Calculate geometric areas in square kilometers
            area_intersection = (
                intersection.geometry.area.sum() / 1e6
                if not intersection.empty
                else 0.0
            )
            area_wq = wq_proj.geometry.area.sum() / 1e6
            area_q = q_proj.geometry.area.sum() / 1e6

            # Calculate overlap in both directions
            overlap_wq_in_q = (area_intersection / area_wq * 100) if area_wq > 0 else 0
            overlap_q_in_wq = (area_intersection / area_q * 100) if area_q > 0 else 0

            # Apply the threshold in BOTH directions
            passes = (overlap_wq_in_q >= MIN_OVERLAP_PCT) and (
                overlap_q_in_wq >= MIN_OVERLAP_PCT
            )

            # Log to table
            snap_wq = wq_proj["snap_dist_m"].iloc[0]
            snap_q = q_proj["snap_dist_m"].iloc[0]
            table += (
                f"\n{wq_id:<15} | {area_wq:<15.2f} | {snap_wq:<12.0f} | {q_id:<15} | {area_q:<15.2f} | "
                f"{snap_q:<12.0f} | {overlap_wq_in_q:<15.2f} | {overlap_q_in_wq:<15.2f} | {passes!s:<10}"
            )

            if passes:
                final_pairs[wq_id] = q_id
                break

    num_final_pairs = len(final_pairs)
    report += f"Number of final pairs after area comparison: {num_final_pairs}\n"
    report += table

    # Save the report
    with path_report.open("w", encoding="utf-8") as f:
        f.write(report)
    print(f"\nReport written to: {path_report}")

    # Save the final pairs to a JSON file
    with path_colocation_map.open("w", encoding="utf-8") as f:
        json.dump(final_pairs, f, indent=4)
    print(f"Colocated map written to: {path_colocation_map}")


if __name__ == "__main__":
    main()
