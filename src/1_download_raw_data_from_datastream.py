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
import gc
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
    # "Inorganic nitrogen (ammonia, nitrate and nitrite)": 'inorganic-nitrogen-ammonia-nitrate-and-nitrite',
    # "Inorganic nitrogen (nitrate and nitrite)": 'inorganic-nitrogen-nitrate-and-nitrite',
    # "Nitrate": 'nitrate',
    # "Nitrite": 'nitrite',
    # "Organic Nitrogen": 'organic-nitrogen',
    # "Organic phosphorus": 'organic-phosphorus',
    # "Orthophosphate": 'orthophosphate',
    # "Soluble Reactive Phosphorus (SRP)": 'soluble-reactive-phosphorus-srp',
    "Total Nitrogen, mixed forms": 'total-nitrogen-mixed-forms',
    "Total Phosphorus, mixed forms": 'total-phosphorus-mixed-forms',
}


def get_last_download_date(data_root="data"):
    """
    Scans the data root directory for the most recent YYYY-MM-DD folder.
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
    # 1. Set up argument parsing
    parser = argparse.ArgumentParser(description="Download raw water quality metrics from DataStream.")
    parser.add_argument(
        "--full-pull",
        action="store_true",
        help="Skip checking local directories and download the entire historical dataset from scratch."
    )
    args = parser.parse_args()

    # 2. Check for existing historical check-points BEFORE generating today's paths
    current_run_date = datetime.now().strftime('%Y-%m-%d')
    since_date = None

    if args.full_pull:
        print("[INFO] Flag '--full-pull' detected. Executing a complete data harvest.")
    else:
        last_date = get_last_download_date()
        if last_date:
            if last_date != current_run_date:
                since_date = f"{last_date}T00:00:00Z"  # Convert to ISO format for safe DataFrame filtering
                print(f"[INFO] Detected previous download checkpoint: {last_date}. Setting up incremental sync.")
            else:
                print("[INFO] Previous data folder matches today's date. Defaulting to a full pull context.")
        else:
            print("[INFO] No historical data directories discovered. Defaulting to a full pull.")

    # 3. Establish execution and logging directories safely
    path_output = Path("data") / current_run_date / "raw"
    path_output.mkdir(parents=True, exist_ok=True)

    logger = ReportLogger(output_dir=path_output)
    logger.info("Initializing DataStream API download pipeline...")
    if since_date:
        logger.info(f"Pipeline running in INCREMENTAL mode. Filtering changes since: {since_date}")
    else:
        logger.info("Pipeline running in FULL-DOWNLOAD mode.")

    # 4. Authenticate credentials
    api_key = os.getenv('API_KEY')
    if api_key is None:
        logger.error("API key not found. Please set the API_KEY in your .env file.")
        return
    set_api_key(api_key)
    logger.info("API key set successfully.")

    # Define a default timeline range for the year-by-year chunking fallback
    start_year = 1980
    end_year = datetime.now().year

    # 5. Core execution loop across targeted environmental variables
    for variable in VARIABLES:
        logger.info("-" * 50)
        logger.info(f"Working on variable: {variable}")
        
        # Base property filter optimized for stable API interactions
        base_filt = f"CharacteristicName eq '{variable}'"

        ### Metadata
        logger.info("-" * 10)
        logger.info('Pulling metadata matrix...')
        metas = metadata({'$top': 5000, '$filter': base_filt})
        tick = time.time()
        df_metas = pd.DataFrame(metas)
        logger.info(f"Time taken to retrieve raw metadata: {time.time() - tick:.2f} seconds")

        # Apply local temporal tracking layer
        if not df_metas.empty and 'CreateTimestamp' in df_metas.columns and since_date:
            logger.info(f"Applying local filter for metadata created/modified after: {since_date}")
            df_metas['CreateTimestamp'] = pd.to_datetime(df_metas['CreateTimestamp'])
            df_metas = df_metas[df_metas['CreateTimestamp'] > since_date]

        # If metadata is empty after filtering, log and skip to next variable
        if df_metas.empty:
            logger.warning(f"No metadata records found for variable '{variable}' after applying temporal filter. Skipping...")
            continue

        # Save metadata to disk
        path_metadata = path_output / f"metadata_{VARIABLES[variable]}.csv"
        df_metas.to_csv(path_metadata, index=False)
        logger.info(f"Metadata for variable '{variable}' written to {path_metadata.name} (Count: {len(df_metas)})")

        ### Locations
        logger.info("-" * 10)
        logger.info('Pulling location stations...')
        locs = locations({'$top': 5000, '$filter': base_filt})
        tick = time.time()
        df_locs = pd.DataFrame(locs)
        logger.info(f"Time taken to retrieve raw location data: {time.time() - tick:.2f} seconds")

        # Synchronize location stations exclusively with active metadata DOIs
        if not df_locs.empty and 'DOI' in df_locs.columns:
            logger.info("Filtering monitoring locations to match active dataset DOIs...")
            df_locs = df_locs[df_locs['DOI'].isin(df_metas['DOI'])]
        
        path_locations = path_output / f"locations_{VARIABLES[variable]}.csv"
        df_locs.to_csv(path_locations, index=False)
        logger.info(f"Locations for variable '{variable}' written to {path_locations.name} (Count: {len(df_locs)})")

        ### Observations
        logger.info("-" * 10)
        logger.info(f'Starting chunked collection loop for observations of: {variable}')

        if 'DOI' not in df_metas.columns:
            logger.warning(f"Missing critical DOI index column for '{variable}'. Skipping observation generation...")
            del df_metas, df_locs # Free memory
            gc.collect()
            continue

        dataset_dois = df_metas['DOI'].dropna().unique()
        total_datasets = len(dataset_dois)
        logger.info(f"Processing {total_datasets} target datasets for variable '{variable}'.")

        del df_metas # Free memory
        gc.collect()

        if not path_locations.exists() or df_locs.empty:
            logger.warning(f"No synchronized location stations exist for '{variable}'. Skipping observation loop...")
            del df_locs # Free memory
            gc.collect()
            continue

        path_observations = path_output / f"observations_{VARIABLES[variable]}.csv"
        total_records_downloaded = 0
        is_first_chunk = True
        obs_tick = time.time()

        with logging_redirect_tqdm():
            with tqdm(dataset_dois, desc=f"Pulling {VARIABLES[variable]}", total=total_datasets, ascii=True) as pbar:

                for doi in pbar:
                    pbar.set_postfix(doi=doi[:15] + "...", total_rec=total_records_downloaded)
                    
                    # =========================================================================
                    # STRATEGY A: Request the entire dataset DOI in a single fast interaction
                    # =========================================================================
                    chunk_filt = f"CharacteristicName eq '{variable}' and DOI eq '{doi}'"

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
                        del df_chunk # Free memory
                        continue  # Success! Proceed directly to next DOI

                    except Exception as full_doi_error:
                        # =========================================================================
                        # STRATEGY B FALLBACK: Full download failed. Downshift to Location-by-Location.
                        # =========================================================================
                        logger.warning(
                            f"Strategy A (Full DOI) failed for DOI '{doi}' ({full_doi_error}). "
                            f"Falling back to Strategy B (Location-by-location chunking)..."
                        )
                        
                        # Isolate the location IDs mapped to this specific DOI
                        doi_locations = df_locs[df_locs['DOI'] == doi]['Id'].dropna().unique()
                        
                        if len(doi_locations) == 0:
                            logger.warning(f"No locations found in df_locs for DOI '{doi}'. Skipping...")
                            continue

                        for loc_id in doi_locations:
                            loc_filt = f"CharacteristicName eq '{variable}' and DOI eq '{doi}' and LocationId eq '{loc_id}'"
                            
                            try:
                                loc_obs = observations({'$top': 5000, '$filter': loc_filt})
                                df_loc_obs = pd.DataFrame(loc_obs)
                                loc_records = len(df_loc_obs)

                                if loc_records > 0:
                                    total_records_downloaded += loc_records
                                    if is_first_chunk:
                                        df_loc_obs.to_csv(path_observations, index=False, mode='w')
                                        is_first_chunk = False
                                    else:
                                        df_loc_obs.to_csv(path_observations, index=False, mode='a', header=False)

                                    pbar.set_postfix(total_rec=total_records_downloaded, last_chunk=loc_records)
                                del df_loc_obs # Free memory
                            
                            except Exception as loc_error:
                                # =========================================================================
                                # STRATEGY C FALLBACK: Location download failed. Downshift to Year-by-Year.
                                # =========================================================================
                                logger.warning(
                                    f"Strategy B failed for Location '{loc_id}' within DOI '{doi}' ({loc_error}). "
                                    f"Falling back to Strategy C (Year-by-year chunking via ActivityStartYear)..."
                                )

                                for year in range(start_year, end_year + 1):
                                    year_filt = (
                                        f"CharacteristicName eq '{variable}' and "
                                        f"DOI eq '{doi}' and "
                                        f"LocationId eq '{loc_id}' and "
                                        f"ActivityStartYear eq {year}"
                                    )

                                    try:
                                        year_obs = observations({'$top': 5000, '$filter': year_filt})
                                        df_year = pd.DataFrame(year_obs)
                                        year_records = len(df_year)

                                        if year_records == 0:
                                            continue

                                        total_records_downloaded += year_records

                                        if is_first_chunk:
                                            df_year.to_csv(path_observations, index=False, mode='w')
                                            is_first_chunk = False
                                        else:
                                            df_year.to_csv(path_observations, index=False, mode='a', header=False)

                                        pbar.set_postfix(total_rec=total_records_downloaded, last_chunk=year_records)
                                        del df_year # Free memory

                                    except Exception as year_error:
                                        logger.error(
                                            f"Critical absolute failure at DOI '{doi}', Location '{loc_id}', Year {year}: {year_error}"
                                        )
                                        continue
            
        del df_locs # Free memory
        gc.collect()

        # Performance Reporting metrics
        obs_tock = time.time() - obs_tick
        h, m, s = obs_tock // 3600, (obs_tock % 3600) // 60, obs_tock % 60
        logger.info(f"Finished downloading observations for variable: '{variable}'. Total rows written: {total_records_downloaded}")
        logger.info(f"Time taken to download observations: {int(h)}h {int(m)}m {s:.2f}s")
        logger.info(f"Observations file verified: {path_observations.name}")


if __name__ == "__main__":
    main()
