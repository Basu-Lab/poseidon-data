"""
Script to download raw data from DataStream using the /Records endpoint.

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
from datastream_py import set_api_key, metadata, records
from tqdm import tqdm
from tqdm.contrib.logging import logging_redirect_tqdm
from utils.logger import ReportLogger

load_dotenv()

# List of variables to pull from DataStream
VARIABLES = {
    "Inorganic nitrogen (ammonia, nitrate and nitrite)": 'inorganic-nitrogen-ammonia-nitrate-and-nitrite',
    "Inorganic nitrogen (nitrate and nitrite)": 'inorganic-nitrogen-nitrate-and-nitrite',
    "Nitrate": 'nitrate',
    "Nitrite": 'nitrite',
    "Organic Nitrogen": 'organic-nitrogen',
    "Organic phosphorus": 'organic-phosphorus',
    "Orthophosphate": 'orthophosphate',
    "Soluble Reactive Phosphorus (SRP)": 'soluble-reactive-phosphorus-srp',
    "Total Nitrogen, mixed forms": 'total-nitrogen-mixed-forms',
    "Total Phosphorus, mixed forms": 'total-phosphorus-mixed-forms',
}


def get_last_download_date(data_root="data"):
    data_path = Path(data_root)
    if not data_path.exists():
        return None

    date_pattern = re.compile(r"^\d{4}-\d{2}-\d{2}$")
    existing_dates = [
        d.name for d in data_path.iterdir()
        if d.is_dir() and date_pattern.match(d.name)
    ]

    if not existing_dates:
        return None

    existing_dates.sort()
    return existing_dates[-1]


def main():
    parser = argparse.ArgumentParser(description="Download raw water quality records from DataStream.")
    parser.add_argument(
        "--full-pull",
        action="store_true",
        help="Skip checking local directories and download the entire historical dataset from scratch."
    )
    args = parser.parse_args()

    current_run_date = datetime.now().strftime('%Y-%m-%d')
    since_date = None

    if args.full_pull:
        print("[INFO] Flag '--full-pull' detected. Executing a complete data harvest.")
    else:
        last_date = get_last_download_date()
        if last_date:
            if last_date != current_run_date:
                since_date = f"{last_date}T00:00:00Z"
                print(f"[INFO] Detected previous download checkpoint: {last_date}. Setting up incremental sync.")
            else:
                print("[INFO] Previous data folder matches today's date. Defaulting to a full pull context.")
        else:
            print("[INFO] No historical data directories discovered. Defaulting to a full pull.")

    path_output = Path("data") / current_run_date / "raw"
    path_output.mkdir(parents=True, exist_ok=True)

    logger = ReportLogger(output_dir=path_output)
    logger.info("Initializing DataStream API Records pipeline...")
    
    api_key = os.getenv('API_KEY')
    if api_key is None:
        logger.error("API key not found. Please set the API_KEY in your .env file.")
        return
    set_api_key(api_key)

    start_year = 1980
    end_year = datetime.now().year

    for variable in VARIABLES:
        logger.info("-" * 50)
        logger.info(f"Working on variable: {variable}")
        
        base_filt = f"CharacteristicName eq '{variable}'"

        ### Metadata
        logger.info("-" * 10)
        logger.info('Pulling metadata matrix...')
        metas = metadata({'$top': 5000, '$filter': base_filt})
        df_metas = pd.DataFrame(metas)

        if not df_metas.empty and 'CreateTimestamp' in df_metas.columns and since_date:
            df_metas['CreateTimestamp'] = pd.to_datetime(df_metas['CreateTimestamp'])
            df_metas = df_metas[df_metas['CreateTimestamp'] > since_date]

        if df_metas.empty:
            logger.warning(f"No metadata records found for variable '{variable}'. Skipping...")
            continue

        path_metadata = path_output / f"metadata_{VARIABLES[variable]}.csv"
        df_metas.to_csv(path_metadata, index=False)
        
        ### Records
        logger.info("-" * 10)
        logger.info(f'Starting chunked collection loop for records of: {variable}')

        if 'DOI' not in df_metas.columns:
            logger.warning(f"Missing critical DOI index column for '{variable}'. Skipping...")
            del df_metas
            gc.collect()
            continue

        dataset_dois = df_metas['DOI'].dropna().unique()
        total_datasets = len(dataset_dois)
        logger.info(f"Processing {total_datasets} target datasets for variable '{variable}'.")

        del df_metas
        gc.collect()

        path_records = path_output / f"records_{VARIABLES[variable]}.csv"
        total_records_downloaded = 0
        is_first_chunk = True
        obs_tick = time.time()

        with logging_redirect_tqdm():
            with tqdm(dataset_dois, desc=f"Pulling {VARIABLES[variable]}", total=total_datasets, ascii=True) as pbar:

                for doi in pbar:
                    pbar.set_postfix(doi=doi[:15] + "...", total=total_records_downloaded)
                    
                    # =========================================================================
                    # STRATEGY A: Full DOI Record Pull
                    # =========================================================================
                    chunk_filt = f"CharacteristicName eq '{variable}' and DOI eq '{doi}'"

                    try:
                        rec_res = records({'$top': 5000, '$filter': chunk_filt})
                        df_chunk = pd.DataFrame(rec_res)
                        chunk_records = len(df_chunk)

                        if chunk_records > 0:
                            total_records_downloaded += chunk_records
                            df_chunk.to_csv(path_records, index=False, mode='a' if not is_first_chunk else 'w', header=is_first_chunk)
                            is_first_chunk = False
                            pbar.set_postfix(total=total_records_downloaded, last=chunk_records)
                            
                        del df_chunk
                        continue

                    except Exception as full_doi_error:
                        # =========================================================================
                        # STRATEGY B: Location-by-Location Record Pull
                        # =========================================================================
                        logger.warning(
                            f"Strategy A failed for DOI '{doi}' ({full_doi_error}). "
                            f"Querying MonitoringLocationIDs for Strategy B..."
                        )
                        
                        try:
                            # Lightweight request just to get the location IDs mapping to this variable/DOI
                            id_req = records({
                                '$select': 'MonitoringLocationID',
                                '$filter': chunk_filt,
                                '$top': 100000 
                            })
                            df_ids = pd.DataFrame(id_req)
                            
                            if df_ids.empty or 'MonitoringLocationID' not in df_ids.columns:
                                logger.warning(f"No locations found for DOI '{doi}'. Skipping...")
                                continue
                                
                            doi_locations = df_ids['MonitoringLocationID'].dropna().unique()
                        except Exception as id_error:
                            logger.error(f"Failed to fetch LocationIDs for DOI '{doi}': {id_error}")
                            continue

                        for loc_id in doi_locations:
                            loc_filt = f"CharacteristicName eq '{variable}' and DOI eq '{doi}' and LocationId eq '{loc_id}'"
                            
                            try:
                                loc_res = records({'$top': 5000, '$filter': loc_filt})
                                df_loc_chunk = pd.DataFrame(loc_res)
                                loc_records = len(df_loc_chunk)

                                if loc_records > 0:
                                    total_records_downloaded += loc_records
                                    df_loc_chunk.to_csv(path_records, index=False, mode='a' if not is_first_chunk else 'w', header=is_first_chunk)
                                    is_first_chunk = False
                                    pbar.set_postfix(total=total_records_downloaded, last=loc_records)
                                    
                                del df_loc_chunk
                            
                            except Exception as loc_error:
                                # =========================================================================
                                # STRATEGY C: Year-by-Year Record Pull
                                # =========================================================================
                                logger.warning(
                                    f"Strategy B failed for Location '{loc_id}' in DOI '{doi}' ({loc_error}). "
                                    f"Falling back to Strategy C (ActivityStartYear)..."
                                )

                                for year in range(start_year, end_year + 1):
                                    year_filt = f"{loc_filt} and ActivityStartYear eq {year}"

                                    try:
                                        year_res = records({'$top': 5000, '$filter': year_filt})
                                        df_year_chunk = pd.DataFrame(year_res)
                                        year_records = len(df_year_chunk)

                                        if year_records > 0:
                                            total_records_downloaded += year_records
                                            df_year_chunk.to_csv(path_records, index=False, mode='a' if not is_first_chunk else 'w', header=is_first_chunk)
                                            is_first_chunk = False
                                            pbar.set_postfix(total=total_records_downloaded, last=year_records)
                                            
                                        del df_year_chunk

                                    except Exception as year_error:
                                        logger.error(
                                            f"Critical absolute failure at DOI '{doi}', Location '{loc_id}', Year {year}: {year_error}"
                                        )
                                        continue
            
        gc.collect()

        obs_tock = time.time() - obs_tick
        h, m, s = obs_tock // 3600, (obs_tock % 3600) // 60, obs_tock % 60
        logger.info(f"Finished downloading records for variable: '{variable}'. Total rows written: {total_records_downloaded}")
        logger.info(f"Time taken: {int(h)}h {int(m)}m {s:.2f}s")
        logger.info(f"Records file verified: {path_records.name}")

if __name__ == "__main__":
    main()
