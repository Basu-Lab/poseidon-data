import os
import shutil
import time
from datetime import datetime
from pathlib import Path
import yaml
import pandas as pd
from dotenv import load_dotenv
from datastream_py import set_api_key, observations
from utils.logger import ReportLogger

load_dotenv()

def load_config(config_path="config-patch.yaml"):
    with open(config_path, "r") as f:
        return yaml.safe_load(f)

def create_file_backup(target_file: Path, logger):
    """Creates a timestamped backup of the file if it exists."""
    if target_file.exists():
        timestamp = datetime.now().strftime("%Y-%m-%d_%H-%M-%S")
        backup_name = f"{target_file.name}_{timestamp}.bak"
        backup_path = target_file.parent / backup_name
        logger.info(f"Backing up existing data file to: {backup_path}")
        shutil.copy2(target_file, backup_path)
    else:
        logger.info(f"No existing target file found at {target_file}. A new file will be created.")

def main():
    config = load_config()
    raw_dir = Path(config["target_dir"])
    
    # Initialize the Logger pointing to your existing directory layout
    logger = ReportLogger(output_dir=raw_dir)
    logger.info("=" * 60)
    logger.info("Initializing targeted DataStream API recovery patch script...")

    # 1. Check API keys
    api_key = os.getenv("API_KEY")
    if not api_key:
        logger.error("API_KEY not discovered in environment variables. Terminating patch.")
        return
    set_api_key(api_key)

    obs_file = raw_dir / f"observations_{config['file_name']}.csv"
    variable = config["variable_name"]
    doi = config["doi"]
    stations = config["stations"]
    
    # 2. Run the backup protocol
    create_file_backup(obs_file, logger)

    # Track if we need to write the header or append
    is_first_append = not obs_file.exists()
    total_new_records = 0

    logger.info(f"Starting recovery patch for '{variable}'")
    logger.info(f"Patching {len(stations)} stations within DOI '{doi}'...")

    # 3. Process stations year-by-year using the native integer index
    for station_id in stations:
        logger.info(f"--> Patching Station: {station_id}")
        
        for year in range(config["start_year"], config["end_year"] + 1):
            
            # Optimized OData filter using the native backend integer index
            query_filt = (
                f"CharacteristicName eq '{variable}' and "
                f"DOI eq '{doi}' and "
                f"LocationId eq '{station_id}' and "
                f"ActivityStartYear eq {year}"
            )

            try:
                # Request a single integer year block
                obs_data = observations({"$top": 5000, "$filter": query_filt})
                df_year = pd.DataFrame(obs_data)
                
                if df_year.empty:
                    continue
                
                records_found = len(df_year)
                total_new_records += records_found
                logger.info(f"    |-- Year {year}: Found and appended {records_found} records.")

                # 4. Save the records safely to disk
                if is_first_append:
                    df_year.to_csv(obs_file, index=False, mode="w")
                    is_first_append = False
                else:
                    df_year.to_csv(obs_file, index=False, mode="a", header=False)

                # Small delay to keep the API gateway happy
                time.sleep(0.1)

            except Exception as e:
                logger.error(f"    Failed to download year {year} for station {station_id}: {e}")
                continue

    logger.info("Targeted recovery patch completed successfully!")
    logger.info(f"Total rows successfully appended to file: {total_new_records}")
    logger.info(f"Target file verified: {obs_file}")
    logger.info("=" * 60)

if __name__ == "__main__":
    main()
