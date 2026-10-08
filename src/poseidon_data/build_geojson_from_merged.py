import argparse
import json
import math
from pathlib import Path

from pyproj import Transformer


def get_wgs84_coordinates(lat: float, lon: float, current_crs_str: str):
    """
    Converts coordinates to WGS84 (EPSG:4326) if necessary.
    Assumes standard WGS84 if 'UNKWN' or already EPSG:4326/WGS84.
    """
    # Normalize the CRS string for comparison
    crs_clean = str(current_crs_str).strip().upper()
    
    if crs_clean in ["UNKWN", "WGS84", "EPSG:4326", "4326"]:
        return float(lon), float(lat)
    
    try:
        # Set up a transformer from the file's CRS to WGS84 (EPSG:4326)
        transformer = Transformer.from_crs(crs_clean, "EPSG:4326", always_xy=True)
        lon_wgs84, lat_wgs84 = transformer.transform(lon, lat)
        return lon_wgs84, lat_wgs84
    
    except Exception as e:
        print(f"Warning: Could not convert CRS '{current_crs_str}'. Falling back to original coordinates. Error: {e}")
        return float(lon), float(lat)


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
    
    # Find all matching files in the directory
    json_files = Path(args.input_dir).glob("daily-concentration_*.json")
    json_files = list(json_files)

    if not json_files:
        print(f"No files matching 'daily-concentration_*.json' found in: {args.input_dir}")
        return

    stations_dict = {}
    
    print(f"Processing {len(json_files)} files...")
    for path in json_files:
        try:
            with path.open('r') as f:
                data = json.load(f)
                
            for station, info in data.items():
                lat = info.get('latitude')
                lon = info.get('longitude')
                crs = info.get('crs', 'UNKWN')
                
                # Parse species into a flat list
                species_raw = info.get('species')
                if isinstance(species_raw, str):
                    new_species = [species_raw]
                elif isinstance(species_raw, list):
                    new_species = species_raw
                else:
                    new_species = []
                
                if lat is None or lon is None:
                    print(f"Skipping station '{station}' in {path.name}: Missing coordinates.")
                    continue
                
                lon_wgs84, lat_wgs84 = get_wgs84_coordinates(lat, lon, crs)
                
                if station not in stations_dict:
                    stations_dict[station] = {
                        "type": "Feature",
                        "geometry": {
                            "type": "Point",
                            "coordinates": [lon_wgs84, lat_wgs84]
                        },
                        "properties": {
                            "gauge_id": info.get("location_id"),
                            "name": info.get("name"),
                            "species": new_species.copy(), # 2. Initialize with our clean list
                            "num_solutes": len(new_species),
                            "source_files": [path.name],
                            "original_crs": crs
                        }
                    }
                else:
                    existing_feature = stations_dict[station]
                    existing_lon, existing_lat = existing_feature["geometry"]["coordinates"]
                    
                    if not (math.isclose(lon_wgs84, existing_lon, abs_tol=1e-5) and math.isclose(lat_wgs84, existing_lat, abs_tol=1e-5)):
                        print(
                            f"Warning: Coordinate mismatch for station '{station}' in {path.name}. "
                            f"Existing: ({existing_lon:.5f}, {existing_lat:.5f}), "
                            f"New: ({lon_wgs84:.5f}, {lat_wgs84:.5f})"
                        )
                        
                    for s in new_species:
                        if s not in existing_feature["properties"]["species"]:
                            existing_feature["properties"]["species"].append(s)
                            existing_feature["properties"]["num_solutes"] += 1
                        
                    if path.name not in existing_feature["properties"]["source_files"]:
                        existing_feature["properties"]["source_files"].append(path.name)
                
        except json.JSONDecodeError:
            print(f"Error: Could not parse JSON from file {path.name}")

        except Exception as e:
            print(f"Unexpected error processing {path.name}: {e}")

    # Convert the dictionary values back to a flat list for the final GeoJSON
    features = list(stations_dict.values())

    # Construct the final GeoJSON FeatureCollection
    geojson_output = {
        "type": "FeatureCollection",
        "features": features
    }

    # Write the output GeoJSON
    path_output = Path(args.output) if args.output else (Path(args.input_dir).parent / "gis")
    if not path_output.exists():
        path_output.mkdir(parents=True, exist_ok=True)
    path_output = path_output / "station_locations-wq.geojson"

    with path_output.open("w") as f:
        json.dump(geojson_output, f, indent=1)
        
    print(f"Success! Generated {path_output.name} with {len(features)} unique points.")

if __name__ == "__main__":
    main()