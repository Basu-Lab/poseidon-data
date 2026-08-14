import argparse
import json
from pathlib import Path

from pyproj import CRS, Transformer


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

    features = []
    
    # Process each file
    print(f"Processing {len(json_files)} files...")
    for path in json_files:
        try:
            with path.open('r') as f:
                data = json.load(f)
                
            for station, info in data.items():
                # Extract coordinates (accounting for the slight typos 'latitude'/'logitude')
                lat = info.get('latitude')
                lon = info.get('longitude')
                crs = info.get('crs', 'UNKWN')
                
                if lat is None or lon is None:
                    print(f"Skipping station '{station}' in {path.name}: Missing coordinates.")
                    continue
                
                # Convert CRS if necessary
                lon_wgs84, lat_wgs84 = get_wgs84_coordinates(lat, lon, crs)
                
                # Create the GeoJSON feature
                feature = {
                    "type": "Feature",
                    "geometry": {
                        "type": "Point",
                        "coordinates": [lon_wgs84, lat_wgs84]  # Strictly (lon, lat)
                    },
                    "properties": {
                        "location_id": info.get("location_id"),
                        "name": info.get("name"),
                        "species": info.get("species"),
                        "source_file": path.name,
                        "original_crs": crs
                    }
                }
                features.append(feature)
                
        except json.JSONDecodeError:
            print(f"Error: Could not parse JSON from file {path.name}")
        except Exception as e:
            print(f"Unexpected error processing {path.name}: {e}")

    # Construct the final GeoJSON FeatureCollection
    geojson_output = {
        "type": "FeatureCollection",
        "features": features
    }
    
    # Save to disk
    path_output = Path(args.output) if args.output else Path(".")
    path_output = path_output / "station_locations.geojson"
    with path_output.open("w") as f:
        json.dump(geojson_output, f, indent=4)
        
    print(f"Success! Generated {args.output} with {len(features)} points.")

if __name__ == "__main__":
    main()