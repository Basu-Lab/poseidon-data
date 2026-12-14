"""
Co-locate WQ and unregulated HYDAT Q stations along the river network.

Stations are snapped to the nearest river link within ``--max-distance`` (default 5 km),
preferring GEOGLOWS v2 over HydroRIVERS. Connected links of equal Strahler order are
merged into a single river segment, and each WQ station is paired with the closest
unregulated HYDAT Q station (``regulated == False``) within ``--max-distance`` on the
same merged segment of the same dataset.

Metadata:
    Author: Manuel Álvarez Chaves (Oct. 8, 2026)

Usage
-----
    uv run python -m poseidon_data.river_colocation <path_to_gis_dir>
        [--q-stations <path>] [--geoglows-dir <path>] [--hydrorivers <path>]
        [--max-distance 5000] [--sensitivity]

Output: ``<gis_dir>/colocation-map_river.json`` (``{wq_id: q_id}``)
"""

import argparse
import json
import os
import sys
from pathlib import Path

import geopandas as gpd
import pandas as pd
from tqdm import tqdm

from poseidon_data.utils.config import EPSG_CANADA, MAX_COLOCATION_DISTANCE_M
from poseidon_data.utils.paths import (
    DIR_GEOGLOWS_STREAMS,
    PATH_HYDAT_STATIONS,
    PATH_HYDRORIVERS,
)
from poseidon_data.utils.spatial import (
    attach_nearest_link,
    colocate_and_filter,
    compute_merged_linkno,
    detect_river_dataset,
    load_hydat_stations,
)

DEFAULT_Q_STATIONS = PATH_HYDAT_STATIONS
DEFAULT_GEOGLOWS_DIR = DIR_GEOGLOWS_STREAMS
DEFAULT_HYDRORIVERS = PATH_HYDRORIVERS

# River datasets in priority order: HydroRIVERS is used only if no GEOGLOWS link is in range
DATASET_PRIORITY: list[str] = ["GEOGLOWSv2", "HydroRIVERS"]
MAX_DISTANCE_M: int = MAX_COLOCATION_DISTANCE_M
SENSITIVITY_THRESHOLDS: tuple[int, ...] = (100, 500, 1000, 2000, 5000)


def match_stations(
    stations: dict[str, tuple[gpd.GeoDataFrame, str]],
    rivers_files: list[Path],
    max_distance: float,
    *,
    show_progress: bool = True,
) -> dict[str, gpd.GeoDataFrame]:
    """Find the nearest river link for each station across multiple river datasets.

    Each river file is read once and snapped against all station sets using R-tree
    ``max_distance`` pruning. Each station keeps a single match: the closest link of
    the highest-priority dataset within ``max_distance``.
    """
    all_matches: dict[str, list[gpd.GeoDataFrame]] = {label: [] for label in stations}

    for river_path in tqdm(
        rivers_files,
        desc="Matching stations to rivers",
        ascii=True,
        disable=not show_progress,
    ):
        rivers_gdf = gpd.read_file(river_path).to_crs(EPSG_CANADA)
        ds_name = detect_river_dataset(rivers_gdf, river_path)
        rivers_gdf = compute_merged_linkno(rivers_gdf, ds_name)

        for label, (stations_gdf, _) in stations.items():
            matched_gdf = attach_nearest_link(
                stations_gdf, rivers_gdf, max_distance=max_distance
            )
            filtered_gdf = matched_gdf.loc[
                matched_gdf["dist-between-point-to-link_m"].notna()
                & (matched_gdf["dist-between-point-to-link_m"] <= max_distance)
            ]
            if not filtered_gdf.empty:
                all_matches[label].append(filtered_gdf.assign(river_dataset=ds_name))

    stations_with_rivers: dict[str, gpd.GeoDataFrame] = {}
    for label, (orig_gdf, id_col) in stations.items():
        if not all_matches[label]:
            empty = orig_gdf.iloc[0:0].copy()
            empty["LINKNO"] = pd.Series(dtype="object")
            empty["DSLINKNO"] = pd.Series(dtype="object")
            empty["strmOrder"] = pd.Series(dtype="object")
            empty["merged_LINKNO"] = pd.Series(dtype="object")
            empty["dist-between-point-to-link_m"] = pd.Series(dtype="float64")
            empty["river_dataset"] = pd.Series(dtype="object")
            stations_with_rivers[label] = gpd.GeoDataFrame(
                empty, geometry="geometry", crs=EPSG_CANADA
            )
            continue

        matches = pd.concat(all_matches[label], ignore_index=True)
        matches["dataset_priority"] = matches["river_dataset"].map(DATASET_PRIORITY.index)
        matches = (
            matches.sort_values(
                by=["dataset_priority", "dist-between-point-to-link_m"], kind="stable"
            )
            .drop_duplicates(subset=id_col, keep="first")
            .drop(columns=["dataset_priority"])
            .reset_index(drop=True)
        )
        stations_with_rivers[label] = gpd.GeoDataFrame(
            matches, geometry="geometry", crs=EPSG_CANADA
        )

    return stations_with_rivers


def run_river_colocation(
    gis_dir: Path,
    *,
    q_stations_path: Path = DEFAULT_Q_STATIONS,
    geoglows_dir: Path | None = DEFAULT_GEOGLOWS_DIR,
    hydrorivers_path: Path | None = DEFAULT_HYDRORIVERS,
    max_distance_m: float = MAX_DISTANCE_M,
    sensitivity: bool = False,
    show_progress: bool = True,
) -> dict[str, str]:
    """Run river-network co-location and write ``colocation-map_river.json``."""
    gis_dir = Path(gis_dir).resolve()
    path_wq_stations = gis_dir / "station-locations_wq.geojson"

    if not gis_dir.is_dir():
        raise FileNotFoundError(f"GIS directory not found: {gis_dir}")
    if not path_wq_stations.is_file():
        raise FileNotFoundError(f"WQ stations file not found: {path_wq_stations}")
    if not Path(q_stations_path).is_file():
        raise FileNotFoundError(f"Q stations file not found: {q_stations_path}")

    rivers_files: list[Path] = []
    if geoglows_dir is not None:
        g_dir = Path(geoglows_dir)
        if not g_dir.is_dir():
            raise FileNotFoundError(f"GEOGLOWS directory not found: {g_dir}")
        geoglows_files = sorted(g_dir.glob("*.gpkg"), reverse=True)
        if not geoglows_files:
            print(f"Warning: No .gpkg files found in GEOGLOWS directory '{g_dir}'.")
        rivers_files.extend(geoglows_files)

    if hydrorivers_path is not None:
        hr_path = Path(hydrorivers_path)
        if not hr_path.is_file():
            raise FileNotFoundError(f"HydroRIVERS file not found: {hr_path}")
        rivers_files.append(hr_path)

    if not rivers_files:
        raise FileNotFoundError("No river network files provided or discovered.")

    print("River datasets to process:")
    for idx, f in enumerate(rivers_files):
        print(f"  {idx}: {f.name}")
    print()

    wq_stations = gpd.read_file(path_wq_stations).to_crs(EPSG_CANADA)
    wq_stations["gauge_id"] = wq_stations["gauge_id"].astype("string").str.strip()
    print(f"Num. WQ stations: {len(wq_stations)}")

    q_stations = load_hydat_stations(
        q_stations_path, crs=EPSG_CANADA, unregulated_only=True
    )
    print(f"Num. unregulated Q stations: {len(q_stations)}\n")

    matched = match_stations(
        {"WQ": (wq_stations, "gauge_id"), "Q": (q_stations, "StationNum")},
        rivers_files,
        max_distance=max_distance_m,
        show_progress=show_progress,
    )
    wq_with_rivers = matched["WQ"].rename(
        columns={
            "dist-between-point-to-link_m": "distance-to-river_WQ",
            "merged_LINKNO": "merged_LINKNO_WQ",
        }
    )
    q_with_rivers = matched["Q"].rename(
        columns={
            "dist-between-point-to-link_m": "distance-to-river_Q",
            "merged_LINKNO": "merged_LINKNO_Q",
        }
    )

    for label, gdf in (("WQ", wq_with_rivers), ("Q", q_with_rivers)):
        per_dataset = ", ".join(
            f"{k}: {v}" for k, v in gdf["river_dataset"].value_counts().items()
        )
        print(f"Num. {label} stations snapped to rivers: {len(gdf)} ({per_dataset or 'none'})")
    print()

    if sensitivity:
        thresholds = sorted({t for t in SENSITIVITY_THRESHOLDS if t < max_distance_m})
        if thresholds:
            print("Sensitivity check (distance thresholds below max-distance):")
            for t in thresholds:
                sub = colocate_and_filter(wq_with_rivers, q_with_rivers, max_distance=t)
                print(f"  Num. colocated stations within {t:<5} m: {len(sub)}")

    colocated = colocate_and_filter(
        wq_with_rivers, q_with_rivers, max_distance=max_distance_m
    )
    print(
        f"Final num. colocated stations (<= {max_distance_m:.0f} m): {len(colocated)}"
    )

    colocated_map = (
        dict(
            sorted(
                zip(
                    colocated["gauge_id"].astype(str),
                    colocated["StationNum"].astype(str),
                    strict=True,
                )
            )
        )
        if not colocated.empty
        else {}
    )

    path_output_json = gis_dir / "colocation-map_river.json"
    tmp_path = path_output_json.with_suffix(".json.tmp")
    with tmp_path.open("w", encoding="utf-8") as fh:
        json.dump(colocated_map, fh, indent=4)
    os.replace(tmp_path, path_output_json)
    print(f"Exported colocated map to: {path_output_json}")
    return colocated_map


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Co-locate WQ and unregulated HYDAT Q stations along river networks."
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
    parser.add_argument(
        "--max-distance",
        type=float,
        default=MAX_DISTANCE_M,
        help=f"Maximum snapping & pairing distance in metres (default: {MAX_DISTANCE_M}).",
    )
    parser.add_argument(
        "--sensitivity",
        action="store_true",
        help="Print co-located station counts at smaller distance thresholds (< max-distance).",
    )
    return parser


def main() -> None:
    parser = build_parser()
    args = parser.parse_args()
    try:
        run_river_colocation(
            args.gis_dir,
            q_stations_path=args.q_stations,
            geoglows_dir=args.geoglows_dir,
            hydrorivers_path=args.hydrorivers,
            max_distance_m=args.max_distance,
            sensitivity=args.sensitivity,
        )
    except Exception as err:
        print(f"Error: {err}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
