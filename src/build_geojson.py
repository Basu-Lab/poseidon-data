import argparse
import glob
import json
import os
from pyproj import Transformer, CRS

def get_wgs84_coordinates(lat, lon, current_crs_str):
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
        # always_xy=True ensures we input/output (Longitude, Latitude) seamlessly
        transformer = Transformer.from_crs(crs_clean, "EPSG:4326", always_xy=True)
        lon_wgs84, lat_wgs84 = transformer.transform(lon, lat)
        return lon_wgs84, lat_wgs84
    except Exception as e:
        print(f"⚠️ Warning: Could not convert CRS '{current_crs_str}'. Falling back to original coordinates. Error: {e}")
        return float(lon), float(lat)

def main():
    # 1. Set up argparse
    parser = argparse.ArgumentParser(
        description="Compile daily concentration JSON files into a single GeoJSON map."
    )
    parser.add_argument(
        "input_dir", 
        type=str, 
        help="Path to the directory containing daily-concentration_*.json files"
    )
    parser.add_argument(
        "-o", "--output", 
        type=str, 
        default="stations_map.geojson", 
        help="Path to the output GeoJSON file (default: stations_map.geojson)"
    )
    
    args = parser.parse_args()
    
    # 2. Find all matching files in the directory
    search_path = os.path.join(args.input_dir, "daily-concentration_*.json")
    json_files = glob.glob(search_path)
    
    if not json_files:
        print(f"❌ No files matching 'daily-concentration_*.json' found in: {args.input_dir}")
        return

    features = []
    
    # 3. Process each file
    print(f"Processing {len(json_files)} files...")
    for file_path in json_files:
        try:
            with open(file_path, 'r') as f:
                data = json.load(f)
                
            # Iterate through the top-level keys (locations)
            for key, info in data.items():
                # Extract coordinates (accounting for the slight typos 'latitude'/'logitude')
                lat = info.get('latitude')
                lon = info.get('longitude')
                crs = info.get('crs', 'UNKWN')
                
                if lat is None or lon is None:
                    print(f"Skipping key '{key}' in {os.path.basename(file_path)}: Missing coordinates.")
                    continue
                
                # Convert CRS if necessary
                lon_wgs84, lat_wgs84 = get_wgs84_coordinates(lat, lon, crs)
                
                # Create the GeoJSON feature
                feature = {
                    "type": "Feature",
                    "geometry": {
                        "type": "Point",
                        "coordinates": [lon_wgs84, lat_wgs84]  # Strictly [Lon, Lat]
                    },
                    "properties": {
                        "location_id": info.get("location_id"),
                        "name": info.get("name"),
                        "species": info.get("species"),
                        "source_file": os.path.basename(file_path),
                        "original_crs": crs
                    }
                }
                features.append(feature)
                
        except json.JSONDecodeError:
            print(f"💥 Error: Could not parse JSON from file {file_path}")
        except Exception as e:
            print(f"💥 Unexpected error processing {file_path}: {e}")

    # 4. Construct the final GeoJSON FeatureCollection
    geojson_output = {
        "type": "FeatureCollection",
        "features": features
    }
    
    # 5. Save to disk
    with open(args.output, "w") as f:
        json.dump(geojson_output, f, indent=2)
        
    print(f"🎉 Success! Generated {args.output} with {len(features)} points.")

if __name__ == "__main__":
    main()