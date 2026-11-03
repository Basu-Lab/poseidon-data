from pathlib import Path

import geopandas as gpd
import networkx as nx
import numpy as np
import shapely

# Link ID, downstream link ID and Strahler order columns for each river dataset
COLS_MERGE = {
    'GEOGLOWSv2': ['LINKNO', 'DSLINKNO', 'strmOrder'],
    'HydroRIVERS': ['HYRIV_ID', 'NEXT_DOWN', 'ORD_STRA'],
}

def find_name_from_path(path: Path) -> str:
    """Check parts of the path to try to find a valid name for the dataset."""
    for part in path.parts:
        if part in COLS_MERGE:
            return part
    raise ValueError(f"Could not find a valid name in the path: {path}")

def compute_merged_linkno(gdf: gpd.GeoDataFrame, name: str) -> gpd.GeoDataFrame:
    """Tranverses the river network to group connected segments of the same stream order into a single 'river'
    segment."""

    link_col, dslink_col, order_col = COLS_MERGE[name]
    out_col = "merged_LINKNO"

    df = gdf[[link_col, dslink_col, order_col]].copy()

    # Merge the dataframe with itself to find downstream links and their orders
    merged_df = df.merge(
        df[[link_col, order_col]],
        left_on=dslink_col,
        right_on=link_col,
        suffixes=("", "_down"),
        how="left",
    )

    # Find links that have the same stream order as their downstream link
    same_order_links = merged_df[merged_df[order_col] == merged_df[f"{order_col}_down"]]

    river_nodes = df[link_col]
    upstream_segment, downstream_segment = same_order_links[link_col], same_order_links[dslink_col]

    # Create a graph where nodes of the graph are 'rivers' and edges are the downstream connections
    # between them.
    G = nx.Graph()
    G.add_nodes_from(river_nodes)
    G.add_edges_from(zip(upstream_segment, downstream_segment))

    # Create a mapping of each link to its merged link number based on connected components
    merged_mapping = {}
    for component in nx.connected_components(G):
        common_id = min(component)  # Use the minimum LINKNO as a unique label for the merged segment
        for node in component:
            merged_mapping[node] = common_id

    # Map the merged link numbers back to the original GeoDataFrame
    gdf[out_col] = gdf[link_col].map(merged_mapping)

    # Clean up
    cols_to_keep = set(COLS_MERGE[name] + [out_col])
    gdf = gdf[[col for col in gdf.columns if col in cols_to_keep or col == gdf.geometry.name]]

    # Rename the columns to have a consistent naming scheme
    gdf = gdf.rename(columns={link_col: "LINKNO", dslink_col: "DSLINKNO", order_col: "strmOrder"})

    return gdf

def attach_nearest_link(points_gdf: gpd.GeoDataFrame, links_gdf: gpd.GeoDataFrame) -> gpd.GeoDataFrame:
    """Attach the nearest river segment to each point in the `points` GeoDataFrame."""
    # Ensure both GeoDataFrames are in the same CRS
    points_crs = points_gdf.crs
    links_crs = links_gdf.crs
    if points_crs != links_crs:
        raise ValueError(f"CRS mismatch: points_gdf has CRS {points_crs}, links_gdf has CRS {links_crs}")

    # Create auxiliary column to avoid duplicates (on a copy, to leave the input untouched)
    points_gdf = points_gdf.copy()
    points_gdf['aux_idx'] = range(len(points_gdf))

    # Match points to the nearest river segment
    matched_gdf = gpd.sjoin_nearest(
        points_gdf,
        links_gdf,
        how="left",
        distance_col='dist-between-point-to-link_m'
    )

    # Clean up duplicates
    matched_gdf = (
        matched_gdf
        .drop_duplicates(subset=['aux_idx'], keep='first')
        .drop(columns=['aux_idx', 'index_right'])
    )

    return matched_gdf

def find_candidates(
    wq_gdf: gpd.GeoDataFrame,
    q_gdf: gpd.GeoDataFrame,
    max_distance: float,
    distance_col: str = "dist-between-wq-to-q_m",
) -> gpd.GeoDataFrame:
    """Return every (WQ, Q) pair within `max_distance` of each other, with their distance.

    Unlike a nearest join, this keeps all Q stations within the distance and not only the closest
    one, so callers can choose the best candidate that also passes their own checks.
    """
    wq_gdf = wq_gdf.reset_index(drop=True)
    q_gdf = q_gdf.reset_index(drop=True)

    pairs = gpd.sjoin(
        wq_gdf,
        q_gdf,
        how="inner",
        predicate="dwithin",
        distance=max_distance,
        lsuffix="wq",
        rsuffix="q",
    )

    # Compute the distance element-wise (the left index is repeated, so avoid index alignment)
    q_idx = pairs["index_q"].to_numpy()
    pairs[distance_col] = shapely.distance(
        np.asarray(pairs.geometry.array),
        np.asarray(q_gdf.geometry.array)[q_idx],
    )

    return pairs.drop(columns=["index_q"])

def colocate_and_filter(wq_gdf: gpd.GeoDataFrame, q_gdf: gpd.GeoDataFrame, max_distance: float) -> gpd.GeoDataFrame:
    """Colocate water quality measurements with flow measurements and filter by a maximum distance.

    Each WQ station is paired with the closest Q station within `max_distance` that lies on the same
    merged river segment of the same river dataset. Ties are broken by 'StationNum'.
    """
    candidates = find_candidates(wq_gdf, q_gdf, max_distance)

    same_river = (
        (candidates['river_dataset_wq'] == candidates['river_dataset_q']) &
        (candidates['merged_LINKNO_WQ'] == candidates['merged_LINKNO_Q'])
    )

    filtered_gdf = (
        candidates[same_river]
        .sort_values(by=['dist-between-wq-to-q_m', 'StationNum'], kind='stable')
        .drop_duplicates(subset='gauge_id', keep='first')
    )

    return filtered_gdf

    