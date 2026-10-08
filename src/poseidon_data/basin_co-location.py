import argparse
import json
import sys
from pathlib import Path

import geopandas as gpd
from delineator import DelineatorConfig, delineate
from tqdm import tqdm

DEFAULT_PATH_HYDAT = Path("/Users/manuel/Projects/basin-factory/data/HYDAT/polygons/HYDAT_PourPoints.geojson")

CONFIG_DELINEATOR = DelineatorConfig(
    auto_download=True,
    high_res=True,
    rivers=False,
    outlets=False,
    fill=True,
    simplify=False,
    search_dist=10, # km
    output_format="geojson",
)

def delineate_basin(
    station_id: str, 
    station_path: Path, 
    col_id: str, 
    config: DelineatorConfig = CONFIG_DELINEATOR
) -> gpd.GeoDataFrame:
    """Read stations, extract coordinates for a specific station, and delineate its watershed."""
    stations = gpd.read_file(station_path).to_crs("EPSG:4326")  # Read and set CRS to WGS84
    station = stations[stations[col_id] == station_id]
    
    if station.empty:
        raise ValueError(f"Station '{station_id}' not found in {station_path}")
        
    lat, lon = station.geometry.y.values[0], station.geometry.x.values[0]
    watershed, _, _ = delineate(lat, lon, config)
    return watershed


def main():
    parser = argparse.ArgumentParser(description="Co-locate WQ and Q stations based on watershed overlap.")
    parser.add_argument(
        "gis_dir", 
        type=Path, 
        help="Path to the GIS directory containing 'station_locations-wq.geojson' (e.g., data/2026-10-07/gis)"
    )
    parser.add_argument(
        "--q-stations", 
        type=Path, 
        default=DEFAULT_PATH_HYDAT,
        help="Path to the HYDAT Q stations GeoJSON."
    )
    args = parser.parse_args()

    gis_dir: Path = args.gis_dir
    q_stations_path: Path = args.q_stations

    if not gis_dir.is_dir():
        print(f"Error: GIS directory '{gis_dir}' does not exist.")
        sys.exit(1)
        
    if not q_stations_path.exists():
        print(f"Error: Q stations file '{q_stations_path}' does not exist.")
        sys.exit(1)

    # Define dynamic paths based on the input GIS directory
    wq_stations_path = gis_dir / "station_locations-wq.geojson"
    path_colocation_map = gis_dir / "colocated_map-basin.json"
    path_report = gis_dir / "colocated_report-basin.txt"
    path_basins = gis_dir / "basins"
    
    path_basins.mkdir(parents=True, exist_ok=True)

    if not wq_stations_path.exists():
        print(f"Error: WQ stations file not found at '{wq_stations_path}'.")
        sys.exit(1)

    print("Loading station locations...")
    wq_stations = gpd.read_file(wq_stations_path).to_crs("EPSG:3978")
    q_stations = gpd.read_file(q_stations_path).to_crs("EPSG:3978")

    # Find the closest Q station for each WQ station using spatial join
    closest_stations = gpd.sjoin_nearest(wq_stations, q_stations, how="left", distance_col="distance")
    closest_stations = closest_stations[closest_stations['distance'] <= 5000]  # distance in meters
    colocated_map = dict(zip(closest_stations['gauge_id'], closest_stations['StationNum']))
        
    num_colocated = len(colocated_map)
    report = "Co-location Report\n"
    report += f"Total number of colocated stations: {num_colocated}\n"

    # Updated table headers to reflect dual-direction overlap
    table = f"{'WQ ID':<15} | {'Area WQ (km²)':<15} | {'Q ID':<15} | {'Area Q (km²)':<15} | {'WQ in Q (%)':<15} | {'Q in WQ (%)':<15} | {'Passes':<10}"
    table += "\n" + "-" * len(table)

    colocated_pairs = [(wq_id, q_id) for wq_id, q_id in colocated_map.items()]
    final_pairs = {}
    
    print("\nProcessing colocated pairs and delineating watersheds...")
    print(f"Total pairs to process: {len(colocated_pairs)}\n")
    
    for wq_id, q_id in tqdm(colocated_pairs, ascii=True, desc="Processing pairs"):
        path_out_wq = path_basins / f"{wq_id}.geojson"
        path_out_q = path_basins / f"{q_id}.geojson"
        
        # 1. Load or delineate WQ
        if not path_out_wq.exists():
            try:
                watershed_wq = delineate_basin(wq_id, wq_stations_path, col_id="gauge_id")
                watershed_wq.to_file(path_out_wq, driver="GeoJSON")
            except Exception as e:
                print(f"\nFailed to delineate watershed for wq_id: {wq_id}. Error: {e}")
                continue
        else:
            watershed_wq = gpd.read_file(path_out_wq)
            
        # 2. Load or delineate Q
        if not path_out_q.exists():
            try:
                watershed_q = delineate_basin(q_id, q_stations_path, col_id="StationNum")
                watershed_q.to_file(path_out_q, driver="GeoJSON")
            except Exception as e:
                print(f"\nFailed to delineate watershed for q_id: {q_id}. Error: {e}")
                continue
        else:
            watershed_q = gpd.read_file(path_out_q)
            
        # 3. Project both to an equal-area CRS (EPSG:3978 for Canada Atlas Lambert)
        wq_proj = watershed_wq.to_crs(epsg=3978)
        q_proj = watershed_q.to_crs(epsg=3978)
        
        # 4. Calculate Spatial Intersection
        intersection = gpd.overlay(wq_proj, q_proj, how='intersection')
        
        # Calculate geometric areas in square kilometers
        area_intersection = intersection.geometry.area.sum() / 1e6 if not intersection.empty else 0.0
        area_wq = wq_proj.geometry.area.sum() / 1e6
        area_q = q_proj.geometry.area.sum() / 1e6

        # 5. Calculate Overlap in Both Directions
        overlap_wq_in_q = (area_intersection / area_q * 100) if area_q > 0 else 0
        overlap_q_in_wq = (area_intersection / area_wq * 100) if area_wq > 0 else 0

        # 6. Apply 95% threshold in BOTH directions
        passes = (overlap_wq_in_q >= 95.0) and (overlap_q_in_wq >= 95.0)

        if passes:
            final_pairs[wq_id] = q_id
            
        # Log to table
        table += f"\n{wq_id:<15} | {area_wq:<15.2f} | {q_id:<15} | {area_q:<15.2f} | {overlap_wq_in_q:<15.2f} | {overlap_q_in_wq:<15.2f} | {str(passes):<10}"

    num_final_pairs = len(final_pairs)
    report += f"Number of final pairs after area comparison: {num_final_pairs}\n"
    report += table

    # Save the report
    with path_report.open('w', encoding="utf-8") as f:
        f.write(report)
    print(f"\nReport written to: {path_report}")

    # Save the final pairs to a JSON file
    with path_colocation_map.open('w', encoding="utf-8") as f:
        json.dump(final_pairs, f, indent=4)
    print(f"Colocated map written to: {path_colocation_map}")

if __name__ == "__main__":
    main()