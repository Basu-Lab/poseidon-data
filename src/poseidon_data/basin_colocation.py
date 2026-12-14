"""
Co-locate WQ and unregulated HYDAT Q stations by comparing their upstream basins.

For every WQ station, all unregulated HYDAT Q stations (``regulated == False``) within
``--max-distance`` (default 5 km) are candidates. Both basins are delineated with
``delineator`` and the closest Q station whose basin overlaps the WQ basin by
``>= --min-overlap`` (default 95%) in both directions is kept. Delineated basins are
cached atomically in ``<gis_dir>/basins/{wq,q}/`` and re-delineated only if the station
moved.

Metadata:
    Author: Manuel Álvarez Chaves (Oct. 8, 2026)

Usage
-----
    uv run python -m poseidon_data.basin_colocation <path_to_gis_dir>
        [--q-stations <HYDAT_Stations.geojson>] [--max-distance 5000] [--min-overlap 95.0]

Outputs (in <gis_dir>)
----------------------
    colocation-map_basin.json        {wq_id: q_id}
    colocation-report_basin.csv      machine-readable pair overlap report
    colocation-report_basin.txt      formatted overlap report table
    basins/{wq,q}/<id>.geojson       cached basins
"""

import argparse
import json
import math
import os
import sys
from pathlib import Path
from typing import Any

import geopandas as gpd
import pandas as pd
from delineator import DelineatorConfig, delineate
from tqdm import tqdm

from poseidon_data.utils.config import (
    EPSG_CANADA,
    EPSG_WGS84,
    MAX_COLOCATION_DISTANCE_M,
    MIN_BASIN_OVERLAP_PCT,
)
from poseidon_data.utils.paths import PATH_HYDAT_STATIONS
from poseidon_data.utils.spatial import find_candidates, load_hydat_stations

DEFAULT_PATH_HYDAT = PATH_HYDAT_STATIONS
MAX_DISTANCE_M = MAX_COLOCATION_DISTANCE_M
MIN_OVERLAP_PCT = MIN_BASIN_OVERLAP_PCT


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
        snap_dist = float(points["requested"].distance(points["snapped"]))

    return watershed.assign(outlet_lat=lat, outlet_lon=lon, snap_dist_m=snap_dist)


def _write_geojson_atomic(gdf: gpd.GeoDataFrame, path: Path) -> None:
    tmp_path = path.with_suffix(".geojson.tmp")
    gdf.to_file(tmp_path, driver="GeoJSON")
    os.replace(tmp_path, path)


def load_or_delineate(
    station_id: str,
    lat: float,
    lon: float,
    cache_dir: Path,
    *,
    delineate_fn=delineate_basin,
) -> gpd.GeoDataFrame:
    """Load a cached basin if it was delineated from the same outlet, otherwise delineate it."""
    path = cache_dir / f"{station_id}.geojson"

    if path.is_file():
        cached = gpd.read_file(path)
        if (
            {"outlet_lat", "outlet_lon"} <= set(cached.columns)
            and math.isclose(float(cached["outlet_lat"].iloc[0]), lat, abs_tol=1e-6)
            and math.isclose(float(cached["outlet_lon"].iloc[0]), lon, abs_tol=1e-6)
        ):
            return cached

    watershed = delineate_fn(lat, lon)
    _write_geojson_atomic(watershed, path)
    return watershed


def _extract_snap_dist(gdf: gpd.GeoDataFrame) -> float:
    if "snap_dist_m" in gdf.columns and not gdf.empty:
        val = gdf["snap_dist_m"].iloc[0]
        if val is not None and not pd.isna(val):
            return float(val)
    return math.nan


def _format_snap(val: float) -> str:
    return f"{val:<12.0f}" if math.isfinite(val) else f"{'nan':<12}"


def run_basin_colocation(
    gis_dir: Path,
    *,
    q_stations_path: Path = DEFAULT_PATH_HYDAT,
    max_distance_m: float = MAX_DISTANCE_M,
    min_overlap_pct: float = MIN_OVERLAP_PCT,
    delineate_fn=delineate_basin,
    show_progress: bool = True,
) -> dict[str, str]:
    """Run basin-overlap co-location and write JSON map + CSV/TXT reports."""
    gis_dir = Path(gis_dir).resolve()
    q_stations_path = Path(q_stations_path).resolve()

    if not gis_dir.is_dir():
        raise FileNotFoundError(f"GIS directory '{gis_dir}' does not exist.")
    if not q_stations_path.is_file():
        raise FileNotFoundError(f"Q stations file '{q_stations_path}' does not exist.")

    wq_stations_path = gis_dir / "station-locations_wq.geojson"
    if not wq_stations_path.is_file():
        raise FileNotFoundError(f"WQ stations file not found at '{wq_stations_path}'.")

    path_colocation_map = gis_dir / "colocation-map_basin.json"
    path_report_txt = gis_dir / "colocation-report_basin.txt"
    path_report_csv = gis_dir / "colocation-report_basin.csv"
    cache_dirs = {"WQ": gis_dir / "basins" / "wq", "Q": gis_dir / "basins" / "q"}
    for directory in cache_dirs.values():
        directory.mkdir(parents=True, exist_ok=True)

    print("Loading station locations...")
    wq_stations = gpd.read_file(wq_stations_path).to_crs(EPSG_CANADA)
    wq_stations["gauge_id"] = wq_stations["gauge_id"].astype("string").str.strip()
    q_stations = load_hydat_stations(
        q_stations_path, crs=EPSG_CANADA, unregulated_only=True
    )

    outlets: dict[str, dict[str, tuple[float, float]]] = {}
    for label, gdf, id_col in (
        ("WQ", wq_stations, "gauge_id"),
        ("Q", q_stations, "StationNum"),
    ):
        geom = gdf.geometry.to_crs(EPSG_WGS84)
        outlets[label] = {
            str(sid): (float(y), float(x))
            for sid, y, x in zip(gdf[id_col], geom.y, geom.x, strict=True)
        }

    candidates = find_candidates(
        wq_stations, q_stations, max_distance_m, distance_col="distance"
    )
    if not candidates.empty:
        candidates = candidates.sort_values(
            by=["gauge_id", "distance", "StationNum"], kind="stable"
        )
        candidates_by_wq = candidates.groupby("gauge_id", sort=True)["StationNum"].agg(list)
    else:
        candidates_by_wq = pd.Series(dtype=object)

    basins: dict[tuple[str, str], gpd.GeoDataFrame | None] = {}

    def get_basin(label: str, station_id: str) -> gpd.GeoDataFrame | None:
        key = (label, station_id)
        if key not in basins:
            lat, lon = outlets[label][station_id]
            try:
                basins[key] = load_or_delineate(
                    station_id,
                    lat,
                    lon,
                    cache_dirs[label],
                    delineate_fn=delineate_fn,
                ).to_crs(EPSG_CANADA)
            except Exception as err:
                print(
                    f"\nFailed to delineate watershed for {label} station '{station_id}': {err}"
                )
                basins[key] = None
        return basins[key]

    final_pairs: dict[str, str] = {}
    report_rows: list[dict[str, Any]] = []

    print("\nProcessing candidate pairs and delineating watersheds...")
    print(
        f"WQ stations to process: {len(candidates_by_wq)} "
        f"({len(candidates)} candidate pairs)\n"
    )

    for wq_id_raw, q_ids in tqdm(
        candidates_by_wq.items(),
        total=len(candidates_by_wq),
        ascii=True,
        desc="Processing pairs",
        disable=not show_progress,
    ):
        wq_id = str(wq_id_raw)
        wq_proj = get_basin("WQ", wq_id)
        if wq_proj is None:
            continue

        for q_id_raw in q_ids:
            q_id = str(q_id_raw)
            q_proj = get_basin("Q", q_id)
            if q_proj is None:
                continue

            try:
                intersection = gpd.overlay(wq_proj, q_proj, how="intersection")
            except Exception as err:
                print(f"\nFailed to intersect basins of {wq_id} and {q_id}: {err}")
                continue

            area_intersection = (
                float(intersection.geometry.area.sum()) / 1e6
                if not intersection.empty
                else 0.0
            )
            area_wq = float(wq_proj.geometry.area.sum()) / 1e6
            area_q = float(q_proj.geometry.area.sum()) / 1e6

            overlap_wq_in_q = (area_intersection / area_wq * 100.0) if area_wq > 0 else 0.0
            overlap_q_in_wq = (area_intersection / area_q * 100.0) if area_q > 0 else 0.0
            passes = (overlap_wq_in_q >= min_overlap_pct) and (
                overlap_q_in_wq >= min_overlap_pct
            )

            snap_wq = _extract_snap_dist(wq_proj)
            snap_q = _extract_snap_dist(q_proj)

            report_rows.append(
                {
                    "wq_id": wq_id,
                    "area_wq_km2": round(area_wq, 4),
                    "snap_wq_m": snap_wq,
                    "q_id": q_id,
                    "area_q_km2": round(area_q, 4),
                    "snap_q_m": snap_q,
                    "overlap_wq_in_q_pct": round(overlap_wq_in_q, 4),
                    "overlap_q_in_wq_pct": round(overlap_q_in_wq, 4),
                    "passes": bool(passes),
                }
            )

            if passes:
                final_pairs[wq_id] = q_id
                break

    final_pairs = dict(sorted(final_pairs.items()))

    # Write structured CSV report
    report_columns = [
        "wq_id",
        "area_wq_km2",
        "snap_wq_m",
        "q_id",
        "area_q_km2",
        "snap_q_m",
        "overlap_wq_in_q_pct",
        "overlap_q_in_wq_pct",
        "passes",
    ]
    pd.DataFrame(report_rows, columns=report_columns).to_csv(path_report_csv, index=False)

    # Build human-readable TXT report
    header = (
        f"{'WQ ID':<15} | {'Area WQ (km²)':<15} | {'Snap WQ (m)':<12} | "
        f"{'Q ID':<15} | {'Area Q (km²)':<15} | {'Snap Q (m)':<12} | "
        f"{'WQ in Q (%)':<15} | {'Q in WQ (%)':<15} | {'Passes':<10}"
    )
    lines = [
        "Co-location Report",
        f"Number of WQ stations with Q stations within {max_distance_m:.0f} m: "
        f"{len(candidates_by_wq)}",
        f"Number of candidate pairs: {len(candidates)}",
        f"Number of final pairs after area comparison (>= {min_overlap_pct:.1f}%): "
        f"{len(final_pairs)}",
        header,
        "-" * len(header),
    ]
    for row in report_rows:
        lines.append(
            f"{row['wq_id']:<15} | {row['area_wq_km2']:<15.2f} | "
            f"{_format_snap(row['snap_wq_m'])} | {row['q_id']:<15} | "
            f"{row['area_q_km2']:<15.2f} | {_format_snap(row['snap_q_m'])} | "
            f"{row['overlap_wq_in_q_pct']:<15.2f} | {row['overlap_q_in_wq_pct']:<15.2f} | "
            f"{row['passes']!s:<10}"
        )

    path_report_txt.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"\nReports written to: {path_report_txt} and {path_report_csv}")

    tmp_map = path_colocation_map.with_suffix(".json.tmp")
    with tmp_map.open("w", encoding="utf-8") as fh:
        json.dump(final_pairs, fh, indent=4)
    os.replace(tmp_map, path_colocation_map)
    print(f"Colocated map written to: {path_colocation_map}")

    return final_pairs


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Co-locate WQ and unregulated HYDAT Q stations based on watershed overlap."
    )
    parser.add_argument(
        "gis_dir",
        type=Path,
        help="Path to the GIS directory containing 'station-locations_wq.geojson'.",
    )
    parser.add_argument(
        "--q-stations",
        type=Path,
        default=DEFAULT_PATH_HYDAT,
        help="Path to the HYDAT Q stations GeoJSON.",
    )
    parser.add_argument(
        "--max-distance",
        type=float,
        default=MAX_DISTANCE_M,
        help=f"Maximum WQ-Q candidate search radius in metres (default: {MAX_DISTANCE_M}).",
    )
    parser.add_argument(
        "--min-overlap",
        type=float,
        default=MIN_OVERLAP_PCT,
        help=f"Minimum bidirectional basin overlap percentage (default: {MIN_OVERLAP_PCT}).",
    )
    return parser


def main() -> None:
    parser = build_parser()
    args = parser.parse_args()
    try:
        run_basin_colocation(
            args.gis_dir,
            q_stations_path=args.q_stations,
            max_distance_m=args.max_distance,
            min_overlap_pct=args.min_overlap,
        )
    except Exception as err:
        print(f"Error: {err}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
