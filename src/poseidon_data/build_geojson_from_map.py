import argparse
import json
import re
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd

PATH_WQ = Path("/Users/manuel/Projects/poseidon-data/data/GIS/station_locations-wq.geojson")
PATH_HYDAT = Path("/Users/manuel/Projects/basin-factory/data/HYDAT/polygons/HYDAT_Stations.geojson")

def flatten_species(raw_val) -> list[str]:
    """Recursively extracts clean species tokens from any list, array, or string representation."""
    if raw_val is None or pd.isna(raw_val) is True:
        return []

    # Handle iterable structures (lists, tuples, sets, numpy arrays, pandas Series)
    if isinstance(raw_val, (list, tuple, set, np.ndarray, pd.Series)):
        flat = []
        for item in raw_val:
            flat.extend(flatten_species(item))
        return list(dict.fromkeys(flat))  # Preserve unique items in order

    # Convert whatever remains to string
    val_str = str(raw_val).strip()
    if not val_str or val_str.lower() in {"nan", "none", "<na>"}:
        return []

    # Extract clean tokens matching hyphenated variable names (e.g., 'total-phosphorus')
    matches = re.findall(r"[a-zA-Z0-9\-]+", val_str)
    
    # Exclude stray punctuation or container artifacts if any matched
    return [m for m in matches if m not in {"array", "list", "dtype", "object"}]

def main() -> None:
    # Parse input paths
    parser = argparse.ArgumentParser()
    parser.add_argument("path_to_map", type=str, help="Path to the map file (JSON)")
    parser.add_argument("-wq", type=str, help="Path to the WQ stations file (GeoJSON)", default=PATH_WQ)
    parser.add_argument("-q", type=str, help="Path to the Q stations file (GeoJSON)", default=PATH_HYDAT)
    args = parser.parse_args()

    path_to_map = Path(args.path_to_map)

    # Load the data
    with Path(path_to_map).open("r") as f:
        map_data = json.load(f)
    stations_wq = gpd.read_file(args.wq)
    stations_q = gpd.read_file(args.q)

    stations_for_geojson = []

    for wq_id in map_data.keys():
        wq_station = stations_wq[stations_wq["gauge_id"] == wq_id]
        if wq_station.empty:
            print(f"Warning: WQ station with gauge_id {wq_id} not found in WQ stations file.")
            continue

        raw_species = wq_station.iloc[0]["species"]
        species_clean = flatten_species(raw_species)
        
        station_info = {
            "gauge_id": wq_id, # str
            "name": wq_station.iloc[0]["name"], # str
            "type": 'WQ', # str
            "status": "active", # str
            "num_solutes": wq_station.iloc[0]["num_solutes"], # int
            "species": species_clean, # list
            "latitude": wq_station.iloc[0].geometry.y, # float
            "longitude": wq_station.iloc[0].geometry.x, # float
        }
        stations_for_geojson.append(station_info)

    for q_id in map_data.values():
        q_station = stations_q[stations_q["StationNum"] == q_id]
        if q_station.empty:
            print(f"Warning: Q station with gauge_id {q_id} not found in Q stations file.")
            continue
        station_info = {
            "gauge_id": q_id, # str
            "name": q_station.iloc[0]["NameNom"], # str
            "type": 'Q', # str
            "status": "active", # str
            "species": [], # list
            "num_solutes": 0, # int
            "latitude": q_station.iloc[0].geometry.y, # float
            "longitude": q_station.iloc[0].geometry.x, # float
        }
        stations_for_geojson.append(station_info)

    # Create a GeoDataFrame
    gdf = gpd.GeoDataFrame(
        stations_for_geojson,
        geometry=gpd.points_from_xy(
            [station["longitude"] for station in stations_for_geojson],
            [station["latitude"] for station in stations_for_geojson]
        ),
        crs="EPSG:4326"
    )
    path_output = path_to_map.parent / "colocated_stations_wq-q.geojson"
    gdf.to_file(path_output, driver="GeoJSON")
    print(f"GeoJSON file created at: {path_output}")


if __name__ == "__main__":
    main()