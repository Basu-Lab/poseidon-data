import argparse
import json
import sys
from pathlib import Path

import geopandas as gpd
import pandas as pd
from tqdm import tqdm

from poseidon_data.utils.spatial import (
    attach_nearest_link,
    colocate_and_filter,
    compute_merged_linkno,
)

EPSG_CANADA = "EPSG:3978"
EPSG_WGS84 = "EPSG:4326"

DEFAULT_Q_STATIONS = Path("/Users/manuel/Projects/basin-factory/data/HYDAT/polygons/HYDAT_Stations.geojson")
DEFAULT_GEOGLOWS_DIR = Path("/Users/manuel/Projects/basin-factory/data/GEOGLOWSv2/streams")
DEFAULT_HYDRORIVERS = Path("/Users/manuel/Projects/basin-factory/data/HydroRIVERS/HydroRIVERS_v10_ar.shp")


def get_ds_name(file_path: Path) -> str:
    """Extract the dataset name from the file path for linkno computation."""
    valid_ds_names = ['GEOGLOWSv2', 'HydroRIVERS']
    for p in file_path.parts:
        if p in valid_ds_names:
            return p
    return "Unknown"


def match_stations(stations: gpd.GeoDataFrame, rivers_files: list[Path], max_distance: float) -> gpd.GeoDataFrame:
    """Find the nearest river link for each station across multiple river datasets."""
    all_matches = []
    
    for f in tqdm(rivers_files, desc='Matching stations to rivers', ascii=True):
        ds_name = get_ds_name(f)
        rivers_gdf = gpd.read_file(f).to_crs(EPSG_CANADA)
        rivers_gdf = compute_merged_linkno(rivers_gdf, ds_name)
        
        matched_gdf = attach_nearest_link(stations, rivers_gdf)
        # Filter by max distance immediately
        filtered_gdf = matched_gdf[matched_gdf['dist-between-point-to-link_m'] <= max_distance]
        all_matches.append(filtered_gdf)
    
    # Combine all matches and remove duplicates based on gauge_id, keeping the closest match
    stations_with_rivers = pd.concat(all_matches, ignore_index=True)
    stations_with_rivers = stations_with_rivers.sort_values(by='dist-between-point-to-link_m')

    # Restore GeoDataFrame properties
    stations_with_rivers = gpd.GeoDataFrame(stations_with_rivers, geometry='geometry', crs=EPSG_CANADA)
    return stations_with_rivers


def main():
    parser = argparse.ArgumentParser(description="Co-locate WQ and Q stations based on river networks.")
    parser.add_argument(
        "gis_dir", 
        type=Path, 
        help="Path to the GIS directory containing 'station_locations-wq.geojson'."
    )
    parser.add_argument(
        "--q-stations", 
        type=Path, 
        default=DEFAULT_Q_STATIONS,
        help="Path to the HYDAT Q stations GeoJSON."
    )
    parser.add_argument(
        "--geoglows-dir", 
        type=Path, 
        default=DEFAULT_GEOGLOWS_DIR,
        help="Path to the GEOGLOWSv2 streams directory containing .gpkg files."
    )
    parser.add_argument(
        "--hydrorivers", 
        type=Path, 
        default=DEFAULT_HYDRORIVERS,
        help="Path to the HydroRIVERS shapefile."
    )
    
    args = parser.parse_args()

    gis_dir: Path = args.gis_dir
    path_wq_stations = gis_dir / "station_locations-wq.geojson"
    
    # Validate inputs
    for path in [gis_dir, path_wq_stations, args.q_stations, args.geoglows_dir, args.hydrorivers]:
        if not path.exists():
            print(f"Error: Required path not found: {path}")
            sys.exit(1)

    # Collect River Files
    geoglows_files = sorted(args.geoglows_dir.glob("*.gpkg"), reverse=True)
    rivers_files = geoglows_files + [args.hydrorivers]
    
    print("River datasets to process:")
    for idx, f in enumerate(rivers_files):
        print(f"  {idx}: {f.name}")
    print()

    # Load WQ Stations
    wq_stations = gpd.read_file(path_wq_stations).to_crs(EPSG_CANADA)
    print(f'Num. WQ stations: {len(wq_stations)}')
    wq_stations['lon_WQ'] = wq_stations.geometry.x
    wq_stations['lat_WQ'] = wq_stations.geometry.y

    # Load Q Stations
    q_stations = gpd.read_file(args.q_stations).to_crs(EPSG_CANADA)
    print(f'Num. Q stations: {len(q_stations)}')
    q_stations['lon_Q'] = q_stations.geometry.x
    q_stations['lat_Q'] = q_stations.geometry.y
    print()

    # Match Stations to Rivers
    wq_stations_with_rivers = match_stations(wq_stations, rivers_files, max_distance=5000)
    wq_stations_with_rivers = (
        wq_stations_with_rivers
        .rename(columns={
            'dist-between-point-to-link_m': 'distance-to-river_WQ',
            'merged_LINKNO': 'merged_LINKNO_WQ',
        })
        .drop_duplicates(subset='gauge_id', keep='first')
    )
    print(f'Num. WQ stations with rivers: {len(wq_stations_with_rivers)}\n')

    q_stations_with_rivers = match_stations(q_stations, rivers_files, max_distance=5000)
    q_stations_with_rivers = (
        q_stations_with_rivers
        .rename(columns={
            'dist-between-point-to-link_m': 'distance-to-river_Q',
            'merged_LINKNO': 'merged_LINKNO_Q',
        })
        .drop_duplicates(subset='StationNum', keep='first')
    )
    print(f'Num. Q stations with rivers: {len(q_stations_with_rivers)}\n')

    # Co-locate and Filter
    cols_to_keep = [
        'gauge_id', 'name', 'geometry', 'LINKNO_wq', 'merged_LINKNO_WQ', 'distance-to-river_WQ', 
        'lon_WQ', 'lat_WQ', 'species', 'num_solutes', 'StationNum', 'NameNom', 'LINKNO_q', 
        'merged_LINKNO_Q', 'distance-to-river_Q', 'lon_Q', 'lat_Q', 'dist-between-wq-to-q_m'
    ]

    thresholds = [100, 500, 1000, 2000, 5000, 10000]
    print("Testing distance thresholds:")
    for t in thresholds:
        colocated_test = colocate_and_filter(wq_stations_with_rivers, q_stations_with_rivers, max_distance=t)
        print(f'  Num. colocated stations within {t:<5} m: {len(colocated_test)}')

    # Final Execution at 5000m
    final_threshold = 5000
    colocated_stations = colocate_and_filter(wq_stations_with_rivers, q_stations_with_rivers, max_distance=final_threshold)
    colocated_stations = colocated_stations[cols_to_keep]

    # Drop specific non-active station
    nonactive = '05LN002'
    colocated_stations = colocated_stations[~(colocated_stations['StationNum'] == nonactive)]
    
    print(f'\nFinal num. colocated stations (<= {final_threshold}m, filtered): {len(colocated_stations)}')

    # Build Output GeoJSON Dictionary
    wq_ids = colocated_stations['gauge_id'].unique()
    q_ids = colocated_stations['StationNum'].unique()
    export_stations = {}

    for s in wq_ids:
        station_df = colocated_stations[colocated_stations['gauge_id'] == s]
        export_stations[s] = {
            'gauge_id': str(s),
            'name': str(station_df.iloc[0]['name']),
            'type': 'WQ',
            'species': [str(solute) for solute in station_df['species'].explode().dropna().unique().tolist()],
            'lon': station_df.iloc[0]['lon_WQ'],
            'lat': station_df.iloc[0]['lat_WQ'],
        }

    for s in q_ids:
        station_df = colocated_stations[colocated_stations['StationNum'] == s]
        export_stations[s] = {
            'gauge_id': str(s),
            'name': str(station_df.iloc[0]['NameNom']),
            'type': 'Q',
            'species': [],
            'lon': station_df.iloc[0]['lon_Q'],
            'lat': station_df.iloc[0]['lat_Q'],
        }

    # Format and Export GeoJSON
    export_df = pd.DataFrame.from_dict(export_stations, orient='index').sort_values('gauge_id').reset_index(drop=True)
    geom = gpd.points_from_xy(export_df['lon'], export_df['lat'])
    export_gdf = gpd.GeoDataFrame(export_df, geometry=geom, crs=EPSG_CANADA).to_crs(EPSG_WGS84)
    
    path_output_geojson = gis_dir / "colocated_stations.geojson"
    export_gdf.drop(['lon', 'lat'], axis=1).to_file(path_output_geojson, driver='GeoJSON')
    print(f"Exported combined stations to: {path_output_geojson}")

    # Build and Export JSON Map
    colocated_map = {row['gauge_id']: row['StationNum'] for _, row in colocated_stations.iterrows()}
    colocated_map = dict(sorted(colocated_map.items(), key=lambda item: item[0]))

    path_output_json = gis_dir / "colocated_map-stream.json"
    with path_output_json.open('w', encoding="utf-8") as f:
        json.dump(colocated_map, f, indent=4)
    print(f"Exported colocated map to: {path_output_json}")


if __name__ == "__main__":
    main()
