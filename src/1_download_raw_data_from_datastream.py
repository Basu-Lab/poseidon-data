"""
Script to download raw data from DataStream.

To get an API key go to: https://docs.google.com/forms/d/1SjPVeblz2QFaghpiBZPZKOVNKXgw5UMnAtJLJS1tQYI, fill out the
form, and then add the API key to the .env file in the root of this repository as follows:

API_KEY=your_api_key_here

Metadata:
    Original author: Meghan McLeod (DataStream; Jan. 18, 2024)
    Last update: Juliane Mai (Oct. 2, 2025)
    Maintainer: Manuel Álvarez Chaves (since May 22, 2026)
"""

import argparse
import os
import re
import time
from datetime import datetime
from pathlib import Path
from dotenv import load_dotenv
import pandas as pd
from datastream_py import set_api_key, locations, metadata, observations
from tqdm import tqdm
from tqdm.contrib.logging import logging_redirect_tqdm
from utils.logger import ReportLogger

load_dotenv()

# List of variables to pull from DataStream
# {Variable name in DataStream: variable name for file naming}
VARIABLES = {
    "Soluble Reactive Phosphorus (SRP)": 'soluble-reactive-phosphorus-srp',
    "Orthophosphate": 'orthophosphate',
    "Total Phosphorus, mixed forms": 'total-phosphorus-mixed-forms',
    "Inorganic nitrogen (ammonia, nitrate and nitrite)": 'inorganic-nitrogen-ammonia-nitrate-and-nitrite',
    "Organic Nitrogen": 'organic-nitrogen',
    "Total Nitrogen, mixed forms": 'total-nitrogen-mixed-forms',
    "Nitrite": 'nitrite',
    "Inorganic nitrogen (nitrate and nitrite)": 'inorganic-nitrogen-nitrate-and-nitrite',
    "Nitrate": 'nitrate',
}


def get_last_download_date(data_root="data"):
    """
    Scans the data directory for the most recent YYYY-MM-DD folder.
    Returns the date string or None if no folders exist.
    """
    data_path = Path(data_root)
    if not data_path.exists():
        return None

    # Regex to match YYYY-MM-DD format exactly
    date_pattern = re.compile(r"^\d{4}-\d{2}-\d{2}$")

    # Find all matching directory names
    existing_dates = [
        d.name for d in data_path.iterdir()
        if d.is_dir() and date_pattern.match(d.name)
    ]

    if not existing_dates:
        return None

    # Sorting strings formatted as YYYY-MM-DD sorts them chronologically
    existing_dates.sort()
    return existing_dates[-1]


def main():
    # Set up argument parsing
    parser = argparse.ArgumentParser(description="Download raw water quality metrics from DataStream.")
    parser.add_argument(
        "--full-pull",
        action="store_true",
        help="Skip checking local directories and download the entire historical dataset from scratch."
    )
    args = parser.parse_args()

    # Determine execution paths
    current_run_date = datetime.now().strftime('%Y-%m-%d')
    path_output = Path("data") / current_run_date / "raw"
    path_output.mkdir(parents=True, exist_ok=True)

    # Initialize Logger
    logger = ReportLogger(output_dir=path_output)
    logger.info("Initializing DataStream API download pipeline...")

    # Determine if we are doing an incremental or full pull
    since_date = None
    if args.full_pull:
        logger.info("Flag '--full-pull' detected. Executing a complete data harvest.")
    else:
        # Automatically look for the last download timestamp
        last_date = get_last_download_date()
        if last_date:
            # Safety check: if running twice on the same day, don't self-filter by today's date
            if last_date != current_run_date:
                since_date = last_date
                logger.info(f"Detected previous download checkpoint: {since_date}. Setting up incremental sync.")
            else:
                logger.info("Previous data folder matches today's date. Defaulting to full pull context for this run.")
        else:
            logger.info("No historical data directories discovered. Defaulting to full pull.")

    # Set API key for DataStream
    api_key = os.getenv('API_KEY')
    if api_key is None:
        logger.error("API key not found. Please set the API_KEY in your .env file.")
        return
    set_api_key(api_key)
    logger.info("API key set successfully.")

    # Loop through each variable and pull metadata, locations, and observations
    for variable in VARIABLES:
        logger.info("-" * 50)
        logger.info(f"Working on variable: {variable}")
        
        # Base property filter
        filt = f"CharacteristicName eq '{variable}'"
        if since_date:
            filt += f" and CreateTimestamp gt '{since_date}'"

        ### Metadata
        logger.info("-" * 10)
        logger.info('Pulling and writing metadata')
        metas = metadata({'$top': 5000, '$filter': filt})
        path_metadata = path_output / f"metadata_{VARIABLES[variable]}.csv"
        tick = time.time()
        df_metas = pd.DataFrame(metas)
        tock = time.time() - tick
        df_metas.to_csv(path_metadata, index=False)
        logger.info(f"Metadata for variable '{variable}' written to {path_metadata.name}")
        logger.info(f"Number of records: {len(df_metas)}")
        logger.info(f"Time taken to write metadata: {tock:.2f} seconds")

        ### Locations
        logger.info("-" * 10)
        logger.info('Pulling and writing location data')
        locs = locations({'$top': 5000, '$filter': filt})
        path_locations = path_output / f"locations_{VARIABLES[variable]}.csv"
        tick = time.time()
        df_locs = pd.DataFrame(locs)
        tock = time.time() - tick
        df_locs.to_csv(path_locations, index=False)
        logger.info(f"Locations for variable '{variable}' written to {path_locations.name}")
        logger.info(f"Number of records: {len(df_locs)}")
        logger.info(f"Time taken to write location data: {tock:.2f} seconds")

        ### Observations
        logger.info("-" * 10)
        logger.info(f'Starting managed download for observations of: {variable}')

        if df_metas.empty or 'DOI' not in df_metas.columns:
            logger.warning(f"No DOI metadata found for variable '{variable}'. Skipping observations...")
            continue

        dataset_dois = df_metas['DOI'].dropna().unique()
        total_datasets = len(dataset_dois)
        logger.info(f"Found {total_datasets} unique datasets for variable '{variable}'.")

        if not path_locations.exists() or df_locs.empty:
            logger.warning(f"No location data found on disk for '{variable}'. Skipping observations...")
            continue

        path_observations = path_output / f"observations_{VARIABLES[variable]}.csv"

        total_records_downloaded = 0
        is_first_chunk = True
        tick = time.time()

        with logging_redirect_tqdm():
            # Use short-form name in description to maximize progress bar line visibility
            with tqdm(dataset_dois, desc=f"Pulling {VARIABLES[variable]}", total=total_datasets, ascii=True) as pbar:

                for doi in pbar:
                    pbar.set_postfix(doi=doi[:15] + "...", total_rec=total_records_downloaded)
                    
                    # Attempt to request the entire DOI at once
                    chunk_filt = f"CharacteristicName eq '{variable}' and DOI eq '{doi}'"
                    if since_date:
                        chunk_filt += f" and CreateTimestamp gt '{since_date}'"

                    try:
                        obs = observations({'$top': 5000, '$filter': chunk_filt})
                        df_chunk = pd.DataFrame(obs)
                        chunk_records = len(df_chunk)

                        if chunk_records > 0:
                            total_records_downloaded += chunk_records
                            if is_first_chunk:
                                df_chunk.to_csv(path_observations, index=False, mode='w')
                                is_first_chunk = False
                            else:
                                df_chunk.to_csv(path_observations, index=False, mode='a', header=False)

                            pbar.set_postfix(total_rec=total_records_downloaded, last_chunk=chunk_records)
                        
                        # Full DOI succeeded, jump directly to the next dataset
                        continue

                    except Exception as full_doi_error:
                        # If full download triggers an error (like a 413 Gateway Limit), split that specific dataset into
                        # small chunks using its individual monitoring stations.
                        logger.warning(
                            f"Full download failed for DOI '{doi}' ({full_doi_error}). "
                            f"Falling back to station sub-chunking..."
                        )

                        station_ids = df_locs[df_locs['DOI'] == doi]['MonitoringLocationId'].dropna().unique()
                        if len(station_ids) == 0:
                            logger.warning(f"No monitoring stations mapped to failed DOI '{doi}'. Skipping...")
                            continue

                        for station_id in station_ids:
                            station_filt = (
                                f"CharacteristicName eq '{variable}' and "
                                f"DOI eq '{doi}' and "
                                f"MonitoringLocationId eq '{station_id}'"
                            )
                            if since_date:
                                station_filt += f" and CreateTimestamp gt '{since_date}'"

                            try:
                                station_obs = observations({'$top': 5000, '$filter': station_filt})
                                df_station = pd.DataFrame(station_obs)
                                station_records = len(df_station)

                                if station_records == 0:
                                    continue

                                total_records_downloaded += station_records

                                if is_first_chunk:
                                    df_station.to_csv(path_observations, index=False, mode='w')
                                    is_first_chunk = False
                                else:
                                    df_station.to_csv(path_observations, index=False, mode='a', header=False)

                                pbar.set_postfix(total_rec=total_records_downloaded, last_chunk=station_records)

                            except Exception as station_error:
                                logger.error(
                                    f"Critical error at Station '{station_id}' inside DOI '{doi}': {station_error}"
                                )
                                continue

        tock = time.time() - tick
        h, m, s = tock // 3600, (tock % 3600) // 60, tock % 60
        logger.info(f"Finished downloading observations for variable: '{variable}'. Total records: {total_records_downloaded}")
        logger.info(f"Time taken to download observations: {int(h)}h {int(m)}m {s:.2f}s")
        logger.info(f"Observations for variable '{variable}' written to {path_observations.name}")


if __name__ == "__main__":
    main()
