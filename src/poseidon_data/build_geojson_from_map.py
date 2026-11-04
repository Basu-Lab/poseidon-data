"""
Build a GeoJSON of co-located WQ and Q stations from a co-location map ({wq_id: q_id}).
Works with any map (basin, river or harmonized). Each Q station lists the WQ stations it serves in `colocated_id` as a
comma-separated string.

Metadata:
    Author: Manuel Álvarez Chaves (Aug. 28, 2026)

Usage
-----
    uv run python src/poseidon_data/build_geojson_from_map.py <path_to_map.json> [-wq <path>] [-q <path>] [-o <path>]

Example
-------
    uv run python src/poseidon_data/build_geojson_from_map.py data/consolidated/2026-10-07/gis/colocation-map_final.json
    -> data/consolidated/2026-10-07/gis/colocated-stations_wq-q.geojson
"""

import argparse
import json
import re
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd

from poseidon_data.utils.paths import PATH_HYDAT_STATIONS

PATH_HYDAT = PATH_HYDAT_STATIONS

EPSG_WGS84 = "EPSG:4326"


def flatten_species(raw_val) -> list[str]:
    """Recursively extracts clean species tokens from any list, array, or string representation."""
    # Handle iterable structures (lists, tuples, sets, numpy arrays, pandas Series)
    if isinstance(raw_val, (list, tuple, set, np.ndarray, pd.Series)):
        flat = []
        for item in raw_val:
            flat.extend(flatten_species(item))
        return list(dict.fromkeys(flat))  # Preserve unique items in order

    if raw_val is None or pd.isna(raw_val):
        return []

    # Convert whatever remains to string
    val_str = str(raw_val).strip()
    if not val_str or val_str.lower() in {"nan", "none", "<na>"}:
        return []

    # Extract clean tokens matching hyphenated variable names (e.g., 'total-phosphorus')
    matches = re.findall(r"[a-zA-Z0-9\-]+", val_str)

    # Exclude stray punctuation or container artifacts if any matched
    return list(
        dict.fromkeys(
            m for m in matches if m not in {"array", "list", "dtype", "object"}
        )
    )


def main() -> None:
    # Parse input paths
    parser = argparse.ArgumentParser(
        description="Build a GeoJSON of co-located WQ and Q stations from a co-location map."
    )
    parser.add_argument(
        "path_to_map",
        type=Path,
        help="Path to the map file (JSON) of WQ station ID -> Q station ID",
    )
    parser.add_argument(
        "-wq",
        type=Path,
        help="Path to the WQ stations file (GeoJSON). Defaults to 'station-locations_wq.geojson' next to the map file",
    )
    parser.add_argument(
        "-q",
        type=Path,
        help="Path to the Q stations file (GeoJSON)",
        default=PATH_HYDAT,
    )
    parser.add_argument(
        "-o",
        "--output",
        type=Path,
        help="Path to the output GeoJSON. Defaults to 'colocated-stations_wq-q.geojson' next to the map file",
    )
    args = parser.parse_args()

    path_to_map: Path = args.path_to_map
    path_wq: Path = args.wq or path_to_map.parent / "station-locations_wq.geojson"
    path_output: Path = (
        args.output or path_to_map.parent / "colocated-stations_wq-q.geojson"
    )

    # Load the data (in WGS84, the input files may be stored in a projected CRS)
    with path_to_map.open("r") as f:
        map_data: dict[str, str] = json.load(f)
    stations_wq = gpd.read_file(path_wq).to_crs(EPSG_WGS84).set_index("gauge_id")
    stations_q = gpd.read_file(args.q).to_crs(EPSG_WGS84).set_index("StationNum")

    # A Q station can be co-located with several WQ stations
    wq_ids_by_q: dict[str, list[str]] = {}
    for wq_id, q_id in map_data.items():
        wq_ids_by_q.setdefault(q_id, []).append(wq_id)

    stations_for_geojson = []

    for wq_id, q_id in map_data.items():
        if wq_id not in stations_wq.index:
            print(
                f"Warning: WQ station with gauge_id {wq_id} not found in WQ stations file."
            )
            continue
        wq_station = stations_wq.loc[wq_id]

        species_clean = flatten_species(wq_station["species"])

        stations_for_geojson.append(
            {
                "gauge_id": wq_id,  # str
                "name": wq_station["name"],  # str
                "type": "WQ",  # str
                "status": "active",  # str
                "num_solutes": len(species_clean),  # int
                "species": ",".join(species_clean),  # str (comma-separated)
                "colocated_id": q_id,  # str
                "latitude": wq_station.geometry.y,  # float
                "longitude": wq_station.geometry.x,  # float
            }
        )

    for q_id, wq_ids in wq_ids_by_q.items():
        if q_id not in stations_q.index:
            print(
                f"Warning: Q station with gauge_id {q_id} not found in Q stations file."
            )
            continue
        q_station = stations_q.loc[q_id]

        stations_for_geojson.append(
            {
                "gauge_id": q_id,  # str
                "name": q_station["NameNom"],  # str
                "type": "Q",  # str
                "status": q_station.get("Status", "active"),  # str
                "num_solutes": 0,  # int
                "species": "",  # str (comma-separated)
                "colocated_id": ",".join(sorted(wq_ids)),  # str (comma-separated)
                "latitude": q_station.geometry.y,  # float
                "longitude": q_station.geometry.x,  # float
            }
        )

    # Create a GeoDataFrame
    gdf = gpd.GeoDataFrame(
        stations_for_geojson,
        geometry=gpd.points_from_xy(
            [station["longitude"] for station in stations_for_geojson],
            [station["latitude"] for station in stations_for_geojson],
        ),
        crs=EPSG_WGS84,
    )
    gdf.to_file(path_output, driver="GeoJSON")

    num_wq = (gdf["type"] == "WQ").sum()
    num_q = (gdf["type"] == "Q").sum()
    print(
        f"GeoJSON file created at: {path_output} ({num_wq} WQ and {num_q} Q stations)"
    )


if __name__ == "__main__":
    main()
