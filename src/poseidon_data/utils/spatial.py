"""Shared spatial helpers: HYDAT loading, CRS conversion, river matching, and candidate search."""

import math
from functools import cache
from pathlib import Path
from typing import Any

import geopandas as gpd
import networkx as nx
import numpy as np
import pandas as pd
import shapely
from pyproj import Transformer
from pyproj.exceptions import CRSError, ProjError

from poseidon_data.utils.config import EPSG_WGS84

# Link ID, downstream link ID and Strahler order columns for each river dataset
COLS_MERGE: dict[str, list[str]] = {
    "GEOGLOWSv2": ["LINKNO", "DSLINKNO", "strmOrder"],
    "HydroRIVERS": ["HYRIV_ID", "NEXT_DOWN", "ORD_STRA"],
}

# CRS labels found in DataStream merged files that are already (or assumed to be) WGS84
WGS84_ALIASES: frozenset[str] = frozenset({"UNKWN", "WGS84", "EPSG:4326", "4326", ""})

# Explicit EPSG codes for geographic CRS labels used in DataStream files
CRS_ALIASES: dict[str, str] = {
    "NAD27": "EPSG:4267",
    "NAD83": "EPSG:4269",
}


# =============================================================================
# CRS & Coordinate Conversion
# =============================================================================


@cache
def get_transformer(crs: str) -> Transformer:
    """Build (cached once per CRS) a pyproj transformer from ``crs`` to WGS84 (EPSG:4326)."""
    return Transformer.from_crs(CRS_ALIASES.get(crs, crs), EPSG_WGS84, always_xy=True)


def to_wgs84(lat: Any, lon: Any, current_crs: Any = "UNKWN") -> tuple[float, float]:
    """Convert ``(lat, lon)`` from ``current_crs`` to WGS84 and return ``(lon, lat)``.

    Missing/``None``/``UNKWN`` CRS values are treated as WGS84. Raises ``ValueError``
    if ``lat`` or ``lon`` is missing or non-finite (``NaN`` / ``Inf``).
    """
    lat_f = float(lat)
    lon_f = float(lon)
    if not (math.isfinite(lat_f) and math.isfinite(lon_f)):
        raise ValueError(f"Non-finite coordinates: lat={lat!r}, lon={lon!r}")

    if current_crs is None or (isinstance(current_crs, float) and math.isnan(current_crs)):
        crs_clean = "UNKWN"
    else:
        crs_clean = str(current_crs).strip().upper()
        if crs_clean in {"NONE", "NAN", "<NA>"}:
            crs_clean = "UNKWN"

    if crs_clean in WGS84_ALIASES:
        return lon_f, lat_f

    try:
        lon_wgs84, lat_wgs84 = get_transformer(crs_clean).transform(lon_f, lat_f)
        if not (math.isfinite(lon_wgs84) and math.isfinite(lat_wgs84)):
            raise ValueError(
                f"CRS transform from '{current_crs}' produced non-finite coordinates."
            )
        return float(lon_wgs84), float(lat_wgs84)
    except (CRSError, ProjError) as err:
        print(
            f"Warning: Could not convert CRS '{current_crs}'. "
            f"Falling back to original coordinates. Error: {err}"
        )
        return lon_f, lat_f


# =============================================================================
# HYDAT Stations Loader (Unregulated-Only Filter)
# =============================================================================


def _is_explicit_false(value: Any) -> bool:
    """Return True iff ``value`` represents an explicit False (rejecting True and null/NaN).

    Handles Python/NumPy booleans, integers (0/1), floats (0.0/1.0, as produced when
    pyogrio reads a nullable boolean GeoJSON property), and 'false' strings.
    """
    if value is None or (isinstance(value, float) and math.isnan(value)):
        return False
    if pd.isna(value):
        return False
    if isinstance(value, (bool, np.bool_)):
        return not bool(value)
    if isinstance(value, (int, np.integer, float, np.floating)):
        return float(value) == 0.0
    if isinstance(value, str):
        return value.strip().lower() == "false"
    return False


def _emit(msg: str, logger: Any = None, *, warning: bool = False) -> None:
    if logger is not None:
        if warning:
            logger.warning(msg)
        else:
            logger.info(msg)
    else:
        print(msg)


def load_hydat_stations(
    path: Path | str,
    *,
    crs: str | None = None,
    unregulated_only: bool = True,
    logger: Any = None,
) -> gpd.GeoDataFrame:
    """Load HYDAT streamflow stations, optionally filtering to unregulated gauges only.

    When ``unregulated_only=True`` (the default), strictly retains rows where
    ``regulated == False`` (excluding both ``regulated == True`` and ``null``/``NaN``
    values, matching ``regulated_status == 'natural'``). Raises ``KeyError`` if the
    ``regulated`` column is absent.
    """
    gdf = gpd.read_file(Path(path))
    if crs is not None:
        gdf = gdf.to_crs(crs)

    if "StationNum" in gdf.columns:
        gdf = gdf.copy()
        gdf["StationNum"] = gdf["StationNum"].astype("string").str.strip()

    if not unregulated_only:
        return gdf

    if "regulated" not in gdf.columns:
        raise KeyError(
            f"HYDAT stations file '{path}' is missing required 'regulated' column "
            "for unregulated-station filtering."
        )

    reg_col = gdf["regulated"]
    is_null = reg_col.isna()
    is_unreg = reg_col.map(_is_explicit_false)
    is_reg = ~is_null & ~is_unreg

    status_col = next(
        (c for c in ("regulation_status", "regulated_status") if c in gdf.columns),
        None,
    )
    if status_col is not None:
        status_natural = (
            gdf[status_col].astype("string").str.strip().str.lower() == "natural"
        ).fillna(False)
        n_mismatch = int((is_unreg != status_natural).sum())
        if n_mismatch > 0:
            _emit(
                f"Warning: {n_mismatch} HYDAT station(s) show a discrepancy between "
                f"'regulated == False' and '{status_col} == \"natural\"'.",
                logger=logger,
                warning=True,
            )

    n_total = len(gdf)
    n_unreg = int(is_unreg.sum())
    n_reg = int(is_reg.sum())
    n_null = int(is_null.sum())
    _emit(
        f"HYDAT stations: retained {n_unreg:,} unregulated (regulated=False) of {n_total:,} "
        f"total (excluded {n_reg:,} regulated=True and {n_null:,} regulated=null).",
        logger=logger,
    )

    return gdf.loc[is_unreg].reset_index(drop=True).copy()


# =============================================================================
# River Network Matching & Candidate Search
# =============================================================================


def find_name_from_path(path: Path) -> str:
    """Infer river dataset name from path components."""
    for part in path.parts:
        if part in COLS_MERGE:
            return part
    raise ValueError(f"Could not find a valid river dataset name in path: {path}")


def detect_river_dataset(gdf: gpd.GeoDataFrame, path: Path | None = None) -> str:
    """Detect river dataset ('GEOGLOWSv2' or 'HydroRIVERS') from columns, with path fallback."""
    cols = set(gdf.columns)
    for ds_name, required in COLS_MERGE.items():
        if set(required) <= cols:
            return ds_name
    if path is not None:
        return find_name_from_path(path)
    raise ValueError(
        f"Could not detect river dataset from columns {sorted(cols)}; "
        f"expected columns for one of {list(COLS_MERGE)}."
    )


def compute_merged_linkno(gdf: gpd.GeoDataFrame, name: str) -> gpd.GeoDataFrame:
    """Group connected river reaches of equal Strahler order into merged river segments.

    Returns a new GeoDataFrame without mutating ``gdf``.
    """
    link_col, dslink_col, order_col = COLS_MERGE[name]
    out_col = "merged_LINKNO"

    df = gdf[[link_col, dslink_col, order_col]].copy()

    merged_df = df.merge(
        df[[link_col, order_col]],
        left_on=dslink_col,
        right_on=link_col,
        suffixes=("", "_down"),
        how="left",
    )

    same_order_links = merged_df[merged_df[order_col] == merged_df[f"{order_col}_down"]]

    graph = nx.Graph()
    graph.add_nodes_from(df[link_col])
    graph.add_edges_from(
        zip(same_order_links[link_col], same_order_links[dslink_col], strict=True)
    )

    merged_mapping: dict[Any, Any] = {}
    for component in nx.connected_components(graph):
        common_id = min(component)
        for node in component:
            merged_mapping[node] = common_id

    result = gdf.copy()
    result[out_col] = result[link_col].map(merged_mapping)

    cols_to_keep = set(COLS_MERGE[name] + [out_col])
    result = result[
        [col for col in result.columns if col in cols_to_keep or col == result.geometry.name]
    ]
    return result.rename(
        columns={link_col: "LINKNO", dslink_col: "DSLINKNO", order_col: "strmOrder"}
    )


def attach_nearest_link(
    points_gdf: gpd.GeoDataFrame,
    links_gdf: gpd.GeoDataFrame,
    max_distance: float | None = None,
) -> gpd.GeoDataFrame:
    """Attach the nearest river segment (optionally within ``max_distance``) to each point."""
    if points_gdf.crs != links_gdf.crs:
        raise ValueError(
            f"CRS mismatch: points_gdf has CRS {points_gdf.crs}, links_gdf has CRS {links_gdf.crs}"
        )

    points_copy = points_gdf.copy()
    points_copy["aux_idx"] = range(len(points_copy))

    join_kwargs: dict[str, Any] = {
        "how": "left",
        "distance_col": "dist-between-point-to-link_m",
    }
    if max_distance is not None:
        join_kwargs["max_distance"] = max_distance

    matched_gdf = gpd.sjoin_nearest(points_copy, links_gdf, **join_kwargs)

    return (
        matched_gdf.drop_duplicates(subset=["aux_idx"], keep="first")
        .drop(columns=["aux_idx", "index_right"])
    )


def find_candidates(
    wq_gdf: gpd.GeoDataFrame,
    q_gdf: gpd.GeoDataFrame,
    max_distance: float,
    distance_col: str = "dist-between-wq-to-q_m",
) -> gpd.GeoDataFrame:
    """Return every ``(WQ, Q)`` pair within ``max_distance``, with Euclidean distance."""
    wq_reset = wq_gdf.reset_index(drop=True)
    q_reset = q_gdf.reset_index(drop=True)

    # Avoid colliding WQ's 'gauge_id' with a duplicate 'gauge_id' column in HYDAT Q files
    if (
        "gauge_id" in wq_reset.columns
        and "gauge_id" in q_reset.columns
        and "StationNum" in q_reset.columns
    ):
        q_reset = q_reset.drop(columns=["gauge_id"])

    pairs = gpd.sjoin(
        wq_reset,
        q_reset,
        how="inner",
        predicate="dwithin",
        distance=max_distance,
        lsuffix="wq",
        rsuffix="q",
    )

    if pairs.empty:
        pairs[distance_col] = pd.Series(dtype="float64")
        return pairs.drop(columns=["index_q"], errors="ignore")

    q_idx = pairs["index_q"].to_numpy()
    pairs[distance_col] = shapely.distance(
        np.asarray(pairs.geometry.array),
        np.asarray(q_reset.geometry.array)[q_idx],
    )
    return pairs.drop(columns=["index_q"])


def colocate_and_filter(
    wq_gdf: gpd.GeoDataFrame,
    q_gdf: gpd.GeoDataFrame,
    max_distance: float,
) -> gpd.GeoDataFrame:
    """Pair each WQ station with the closest Q station on the same merged river segment."""
    candidates = find_candidates(wq_gdf, q_gdf, max_distance)
    if candidates.empty:
        return candidates

    same_river = (candidates["river_dataset_wq"] == candidates["river_dataset_q"]) & (
        candidates["merged_LINKNO_WQ"] == candidates["merged_LINKNO_Q"]
    )
    return (
        candidates.loc[same_river]
        .sort_values(by=["dist-between-wq-to-q_m", "StationNum"], kind="stable")
        .drop_duplicates(subset="gauge_id", keep="first")
    )
