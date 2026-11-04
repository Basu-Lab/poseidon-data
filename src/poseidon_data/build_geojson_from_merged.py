"""
Build a GeoJSON of all WQ stations from the merged daily-concentration JSON files.
Coordinates are converted from the station CRS (UNKWN/WGS84, NAD27, NAD83) to WGS84. A station that appears in several
species files becomes a single feature, with its species stored as a comma-separated string.

Metadata:
    Author: Manuel Álvarez Chaves (June 8, 2026)

Usage
-----
    uv run python src/poseidon_data/build_geojson_from_merged.py <path_to_merged_dir> [-o <output_dir>]

Example
-------
    uv run python src/poseidon_data/build_geojson_from_merged.py data/consolidated/2026-10-07/merged
    -> data/consolidated/2026-10-07/gis/station-locations_wq.geojson
"""

import argparse
import json
import math
from functools import cache
from pathlib import Path

from pyproj import Transformer
from pyproj.exceptions import CRSError, ProjError

# CRS labels found in the merged files that are already (or assumed to be) WGS84
WGS84_ALIASES = {"UNKWN", "WGS84", "EPSG:4326", "4326"}

# Explicit EPSG codes for the geographic CRS labels used in the merged files
CRS_ALIASES = {
    "NAD27": "EPSG:4267",
    "NAD83": "EPSG:4269",
}


@cache
def get_transformer(crs: str) -> Transformer:
    """Builds (once per CRS) a transformer from `crs` to WGS84 (EPSG:4326)."""
    return Transformer.from_crs(CRS_ALIASES.get(crs, crs), "EPSG:4326", always_xy=True)


def get_wgs84_coordinates(lat: float, lon: float, current_crs_str: str) -> tuple[float, float]:
    """
    Converts coordinates to WGS84 (EPSG:4326) if necessary and returns (lon, lat).
    Assumes standard WGS84 if 'UNKWN' or already EPSG:4326/WGS84.
    """
    # Normalize the CRS string for comparison
    crs_clean = str(current_crs_str).strip().upper()

    if crs_clean in WGS84_ALIASES:
        return float(lon), float(lat)

    try:
        lon_wgs84, lat_wgs84 = get_transformer(crs_clean).transform(lon, lat)
        return float(lon_wgs84), float(lat_wgs84)

    except (CRSError, ProjError) as e:
        print(f"Warning: Could not convert CRS '{current_crs_str}'. Falling back to original coordinates. Error: {e}")
        return float(lon), float(lat)


def parse_species(species_raw) -> list[str]:
    """Normalizes the 'species' field (string, comma-separated string or list) into a flat list."""
    if isinstance(species_raw, str):
        items = species_raw.split(",")
    elif isinstance(species_raw, list):
        items = [s for item in species_raw for s in str(item).split(",")]
    else:
        items = []
    return [s.strip() for s in items if s.strip()]


def main():
    parser = argparse.ArgumentParser(description="Compile daily concentration JSON files into a single GeoJSON map.")
    parser.add_argument(
        "input_dir",
        type=str,
        help="Path to the directory containing daily-concentration_*.json files"
    )
    parser.add_argument(
        "-o", "--output",
        type=str,
        help="Directory for the output GEOJSON file"
    )

    args = parser.parse_args()

    # Sort so that the output (feature order, species order) is deterministic
    json_files = sorted(Path(args.input_dir).glob("daily-concentration_*.json"))

    if not json_files:
        print(f"No files matching 'daily-concentration_*.json' found in: {args.input_dir}")
        return

    # Species and source files are accumulated as sets and serialized at the end
    stations = {}

    print(f"Processing {len(json_files)} files...")
    for path in json_files:
        try:
            with path.open("r") as f:
                data = json.load(f)
        except json.JSONDecodeError:
            print(f"Error: Could not parse JSON from file {path.name}")
            continue

        for station, info in data.items():
            lat = info.get("latitude")
            lon = info.get("longitude")
            crs = info.get("crs", "UNKWN")

            if lat is None or lon is None:
                print(f"Skipping station '{station}' in {path.name}: Missing coordinates.")
                continue

            try:
                lon_wgs84, lat_wgs84 = get_wgs84_coordinates(lat, lon, crs)
            except (TypeError, ValueError) as e:
                print(f"Skipping station '{station}' in {path.name}: Invalid coordinates ({lat}, {lon}). Error: {e}")
                continue

            if station not in stations:
                stations[station] = {
                    "coordinates": (lon_wgs84, lat_wgs84),
                    "gauge_id": info.get("location_id"),
                    "name": info.get("name"),
                    "species": set(),
                    "source_files": set(),
                    "original_crs": crs,
                }
            else:
                existing_lon, existing_lat = stations[station]["coordinates"]
                if not (math.isclose(lon_wgs84, existing_lon, abs_tol=1e-5) and math.isclose(lat_wgs84, existing_lat, abs_tol=1e-5)):
                    print(
                        f"Warning: Coordinate mismatch for station '{station}' in {path.name}. "
                        f"Existing: ({existing_lon:.5f}, {existing_lat:.5f}), "
                        f"New: ({lon_wgs84:.5f}, {lat_wgs84:.5f})"
                    )

            stations[station]["species"].update(parse_species(info.get("species")))
            stations[station]["source_files"].add(path.name)

    # Build the features, storing species and source files as sorted comma-separated
    # strings so they load as plain text columns in a GeoDataFrame
    features = [
        {
            "type": "Feature",
            "geometry": {
                "type": "Point",
                "coordinates": list(s["coordinates"])
            },
            "properties": {
                "gauge_id": s["gauge_id"],
                "name": s["name"],
                "species": ",".join(sorted(s["species"])),
                "num_solutes": len(s["species"]),
                "source_files": ",".join(sorted(s["source_files"])),
                "original_crs": s["original_crs"]
            }
        }
        for s in stations.values()
    ]

    # Construct the final GeoJSON FeatureCollection
    geojson_output = {
        "type": "FeatureCollection",
        "features": features
    }

    # Write the output GeoJSON
    path_output = Path(args.output) if args.output else (Path(args.input_dir).parent / "gis")
    path_output.mkdir(parents=True, exist_ok=True)
    path_output = path_output / "station-locations_wq.geojson"

    with path_output.open("w") as f:
        json.dump(geojson_output, f, indent=1)

    print(f"Success! Generated {path_output.name} with {len(features)} unique points.")


if __name__ == "__main__":
    main()
