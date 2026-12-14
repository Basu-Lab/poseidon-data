"""
Build a GeoJSON of co-located WQ and Q stations from a co-location map (``{wq_id: q_id}``).

Works with any map (basin, river, or harmonized). Each Q station lists the WQ stations
it serves in ``colocated_id`` as a sorted comma-separated string.

Metadata:
    Author: Manuel Álvarez Chaves (Aug. 28, 2026)

Usage
-----
    uv run python -m poseidon_data.build_geojson_from_map <path_to_map.json>
        [--wq-stations <path>] [--q-stations <path>] [-o <path>]

Example
-------
    uv run python -m poseidon_data.build_geojson_from_map \\
        data/consolidated/2026-12-14/gis/colocation-map_final.json
    -> data/consolidated/2026-12-14/gis/colocated-stations_wq-q.geojson
"""

import argparse
import json
import re
import sys
from pathlib import Path
from typing import Any

import geopandas as gpd
import numpy as np
import pandas as pd

from poseidon_data.utils.config import EPSG_WGS84
from poseidon_data.utils.paths import PATH_HYDAT_STATIONS
from poseidon_data.utils.spatial import load_hydat_stations

OUTPUT_COLUMNS: list[str] = [
    "gauge_id",
    "name",
    "type",
    "status",
    "num_solutes",
    "species",
    "colocated_id",
    "latitude",
    "longitude",
]


def flatten_species(raw_val: Any) -> list[str]:
    """Recursively extract clean species tokens from any list, array, or string representation."""
    if isinstance(raw_val, (list, tuple, set, np.ndarray, pd.Series)):
        flat: list[str] = []
        for item in raw_val:
            flat.extend(flatten_species(item))
        return list(dict.fromkeys(flat))

    if raw_val is None or pd.isna(raw_val):
        return []

    val_str = str(raw_val).strip()
    if not val_str or val_str.lower() in {"nan", "none", "<na>"}:
        return []

    matches = re.findall(r"[a-zA-Z0-9\-]+", val_str)
    return list(
        dict.fromkeys(m for m in matches if m not in {"array", "list", "dtype", "object"})
    )


def build_colocated_geojson(
    path_to_map: Path,
    *,
    path_wq: Path | None = None,
    path_q: Path = PATH_HYDAT_STATIONS,
    path_output: Path | None = None,
    unregulated_only: bool = True,
) -> Path:
    """Build ``colocated-stations_wq-q.geojson`` from a co-location map JSON."""
    map_path = Path(path_to_map).resolve()
    if not map_path.is_file():
        raise FileNotFoundError(f"Co-location map not found: {map_path}")

    wq_path = (
        Path(path_wq).resolve()
        if path_wq
        else map_path.parent / "station-locations_wq.geojson"
    )
    q_path = Path(path_q).resolve()
    out_path = (
        Path(path_output).resolve()
        if path_output
        else map_path.parent / "colocated-stations_wq-q.geojson"
    )

    if not wq_path.is_file():
        raise FileNotFoundError(f"WQ stations GeoJSON not found: {wq_path}")
    if not q_path.is_file():
        raise FileNotFoundError(f"Q stations GeoJSON not found: {q_path}")

    with map_path.open("r", encoding="utf-8") as fh:
        raw_map: dict[str, Any] = json.load(fh)
    map_data = {str(k).strip(): str(v).strip() for k, v in raw_map.items()}

    stations_wq = gpd.read_file(wq_path).to_crs(EPSG_WGS84)
    stations_wq["gauge_id"] = stations_wq["gauge_id"].astype("string").str.strip()
    stations_wq = stations_wq.drop_duplicates(subset=["gauge_id"], keep="first").set_index(
        "gauge_id"
    )

    stations_q = load_hydat_stations(
        q_path, crs=EPSG_WGS84, unregulated_only=unregulated_only
    )
    stations_q = stations_q.drop_duplicates(subset=["StationNum"], keep="first").set_index(
        "StationNum"
    )

    wq_ids_by_q: dict[str, list[str]] = {}
    for wq_id, q_id in map_data.items():
        wq_ids_by_q.setdefault(q_id, []).append(wq_id)

    records: list[dict[str, Any]] = []

    for wq_id, q_id in map_data.items():
        if wq_id not in stations_wq.index:
            print(f"Warning: WQ station '{wq_id}' not found in '{wq_path.name}'.")
            continue
        wq_row = stations_wq.loc[wq_id]
        species_clean = flatten_species(wq_row["species"])
        records.append(
            {
                "gauge_id": wq_id,
                "name": wq_row.get("name"),
                "type": "WQ",
                "status": "active",
                "num_solutes": len(species_clean),
                "species": ",".join(species_clean),
                "colocated_id": q_id,
                "latitude": float(wq_row.geometry.y),
                "longitude": float(wq_row.geometry.x),
            }
        )

    for q_id, wq_ids in wq_ids_by_q.items():
        if q_id not in stations_q.index:
            print(
                f"Warning: Q station '{q_id}' not found in filtered HYDAT stations "
                f"(unregulated_only={unregulated_only})."
            )
            continue
        q_row = stations_q.loc[q_id]
        records.append(
            {
                "gauge_id": q_id,
                "name": q_row.get("NameNom"),
                "type": "Q",
                "status": q_row.get("Status", "active"),
                "num_solutes": 0,
                "species": "",
                "colocated_id": ",".join(sorted(wq_ids)),
                "latitude": float(q_row.geometry.y),
                "longitude": float(q_row.geometry.x),
            }
        )

    if records:
        gdf = gpd.GeoDataFrame(
            records,
            geometry=gpd.points_from_xy(
                [r["longitude"] for r in records],
                [r["latitude"] for r in records],
            ),
            crs=EPSG_WGS84,
        )
    else:
        gdf = gpd.GeoDataFrame(
            columns=OUTPUT_COLUMNS,
            geometry=gpd.GeoSeries([], crs=EPSG_WGS84),
            crs=EPSG_WGS84,
        )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    gdf.to_file(out_path, driver="GeoJSON")

    num_wq = int((gdf["type"] == "WQ").sum()) if not gdf.empty else 0
    num_q = int((gdf["type"] == "Q").sum()) if not gdf.empty else 0
    print(f"GeoJSON file created at: {out_path} ({num_wq} WQ and {num_q} Q stations)")
    return out_path


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Build a GeoJSON of co-located WQ and Q stations from a co-location map."
    )
    parser.add_argument(
        "path_to_map",
        type=Path,
        help="Path to the co-location map JSON ({wq_id: q_id}).",
    )
    parser.add_argument(
        "--wq-stations",
        "-wq",
        dest="wq_stations",
        type=Path,
        default=None,
        help="Path to WQ stations GeoJSON (default: station-locations_wq.geojson next to map).",
    )
    parser.add_argument(
        "--q-stations",
        "-q",
        dest="q_stations",
        type=Path,
        default=PATH_HYDAT_STATIONS,
        help="Path to HYDAT Q stations GeoJSON.",
    )
    parser.add_argument(
        "-o",
        "--output",
        type=Path,
        default=None,
        help="Output GeoJSON path (default: colocated-stations_wq-q.geojson next to map).",
    )
    parser.add_argument(
        "--allow-regulated",
        action="store_true",
        help="Include regulated HYDAT gauges when resolving Q stations (for legacy maps).",
    )
    return parser


def main() -> None:
    parser = build_parser()
    args = parser.parse_args()
    try:
        build_colocated_geojson(
            args.path_to_map,
            path_wq=args.wq_stations,
            path_q=args.q_stations,
            path_output=args.output,
            unregulated_only=not args.allow_regulated,
        )
    except Exception as err:
        print(f"Error: {err}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
