"""
Build a GeoJSON of all WQ stations from the merged daily-concentration JSON files.

Coordinates are converted from the station CRS (UNKWN/WGS84, NAD27, NAD83) to WGS84.
A station appearing in several species files becomes a single feature with its species
stored as a sorted comma-separated string.

Metadata:
    Author: Manuel Álvarez Chaves (June 8, 2026)

Usage
-----
    uv run python -m poseidon_data.build_geojson_from_merged <path_to_merged_or_run_dir>
        [-o <output_dir>]

Example
-------
    uv run python -m poseidon_data.build_geojson_from_merged data/consolidated/2026-12-14/merged
    -> data/consolidated/2026-12-14/gis/station-locations_wq.geojson
"""

import argparse
import json
import math
import sys
from pathlib import Path
from typing import Any

from poseidon_data.utils.layout import RunLayout
from poseidon_data.utils.spatial import to_wgs84


def parse_species(species_raw: Any) -> list[str]:
    """Normalize the 'species' field (string, comma-separated string, or list) to a flat list."""
    if isinstance(species_raw, str):
        items = species_raw.split(",")
    elif isinstance(species_raw, list):
        items = [s for item in species_raw for s in str(item).split(",")]
    else:
        items = []
    return [s.strip() for s in items if s.strip()]


def build_wq_geojson(
    input_dir: Path,
    output_dir: Path | None = None,
) -> Path:
    """Compile ``daily-concentration_*.json`` files into ``station-locations_wq.geojson``."""
    resolved = Path(input_dir).resolve()
    if not resolved.is_dir():
        raise FileNotFoundError(f"Input directory '{resolved}' does not exist.")

    layout = RunLayout.from_stage_dir(resolved)
    merged_dir = resolved if resolved.name == "merged" else layout.merged
    if not merged_dir.is_dir():
        merged_dir = resolved

    json_files = sorted(merged_dir.glob("daily-concentration_*.json"))
    if not json_files:
        raise FileNotFoundError(
            f"No files matching 'daily-concentration_*.json' found in '{merged_dir}'."
        )

    stations: dict[str, dict[str, Any]] = {}
    print(f"Processing {len(json_files)} file(s) from {merged_dir}...")

    for path in json_files:
        with path.open("r", encoding="utf-8") as fh:
            data = json.load(fh)

        for station_id, info in data.items():
            station_key = str(station_id).strip()
            lat = info.get("latitude")
            lon = info.get("longitude")
            crs = info.get("crs") or "UNKWN"

            if lat is None or lon is None:
                print(f"Skipping station '{station_key}' in {path.name}: Missing coordinates.")
                continue

            try:
                lon_wgs84, lat_wgs84 = to_wgs84(lat, lon, crs)
            except (TypeError, ValueError) as err:
                print(
                    f"Skipping station '{station_key}' in {path.name}: "
                    f"Invalid coordinates ({lat}, {lon}). Error: {err}"
                )
                continue

            if station_key not in stations:
                stations[station_key] = {
                    "coordinates": (lon_wgs84, lat_wgs84),
                    "gauge_id": str(info.get("location_id") or station_key).strip(),
                    "name": info.get("name"),
                    "species": set(),
                    "source_files": set(),
                    "original_crs": str(crs),
                }
            else:
                existing_lon, existing_lat = stations[station_key]["coordinates"]
                if not (
                    math.isclose(lon_wgs84, existing_lon, abs_tol=1e-5)
                    and math.isclose(lat_wgs84, existing_lat, abs_tol=1e-5)
                ):
                    print(
                        f"Warning: Coordinate mismatch for station '{station_key}' in {path.name}. "
                        f"Existing: ({existing_lon:.5f}, {existing_lat:.5f}), "
                        f"New: ({lon_wgs84:.5f}, {lat_wgs84:.5f})"
                    )

            stations[station_key]["species"].update(parse_species(info.get("species")))
            stations[station_key]["source_files"].add(path.name)

    features = [
        {
            "type": "Feature",
            "geometry": {
                "type": "Point",
                "coordinates": list(s["coordinates"]),
            },
            "properties": {
                "gauge_id": s["gauge_id"],
                "name": s["name"],
                "species": ",".join(sorted(s["species"])),
                "num_solutes": len(s["species"]),
                "source_files": ",".join(sorted(s["source_files"])),
                "original_crs": s["original_crs"],
            },
        }
        for s in stations.values()
    ]

    geojson_output = {"type": "FeatureCollection", "features": features}

    target_dir = Path(output_dir).resolve() if output_dir is not None else layout.gis
    target_dir.mkdir(parents=True, exist_ok=True)
    path_output = target_dir / "station-locations_wq.geojson"

    with path_output.open("w", encoding="utf-8") as fh:
        json.dump(geojson_output, fh, indent=1, allow_nan=False)

    print(f"Success! Generated {path_output.name} with {len(features)} unique point(s).")
    return path_output


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Compile daily-concentration JSON files into a single WQ GeoJSON."
    )
    parser.add_argument(
        "input_dir",
        type=Path,
        help="Path to the merged/ directory (or run directory containing merged/).",
    )
    parser.add_argument(
        "-o",
        "--output",
        type=Path,
        default=None,
        help="Output directory for 'station-locations_wq.geojson' (default: <run_dir>/gis).",
    )
    return parser


def main() -> None:
    parser = build_parser()
    args = parser.parse_args()
    try:
        build_wq_geojson(args.input_dir, output_dir=args.output)
    except Exception as err:
        print(f"Error: {err}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
