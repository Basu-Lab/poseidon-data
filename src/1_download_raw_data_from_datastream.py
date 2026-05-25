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

from datastream_py import set_api_key, locations, metadata, observations
import pandas as pd
import os
from datetime import datetime
from dotenv import load_dotenv
from pathlib import Path
from utils.logger import ReportLogger
import time
from tqdm import tqdm
from tqdm.contrib.logging import logging_redirect_tqdm

load_dotenv()

# List of variables to pull from DataStream
# {Variable name in DataStream: variable name for file naming}
VARIABLES = {
    "Soluble Reactive Phosphorus (SRP)" : 'soluble-reactive-phosphorus-srp',
    "Orthophosphate": 'orthophosphate',
    "Total Phosphorus, mixed forms": 'total-phosphorus-mixed-forms',
    "Inorganic nitrogen (ammonia, nitrate and nitrite)": 'inorganic-nitrogen-ammonia-nitrate-and-nitrite',
    "Organic Nitrogen": 'organic-nitrogen',
    "Total Nitrogen, mixed forms": 'total-nitrogen-mixed-forms',
    "Nitrite": 'nitrite',
    "Inorganic nitrogen (nitrate and nitrite)": 'inorganic-nitrogen-nitrate-and-nitrite',
    "Nitrate": 'nitrate',
}


def main():
    # Create the output folder
    path_output = Path("data") / f"{datetime.now().strftime('%Y-%m-%d')}" / "raw"
    path_output.mkdir(parents=True, exist_ok=True)

    # Create a logger instance
    logger = ReportLogger(output_dir=path_output)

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
        filt = f"CharacteristicName eq '{variable}'"
        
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
        # Observations can be very large, so we will pull them in chunks based on unique DOIs from the metadata
        logger.info("-" * 10)
        logger.info(f'Starting chunked download for observations of: {variable}')

        # Get unique DOIs from the metadata we just pulled
        if df_metas.empty or 'DOI' not in df_metas.columns:
            logger.warning(f"No DOI metadata found for variable '{variable}'. Skipping observations...")
            continue

        dataset_dois = df_metas['DOI'].dropna().unique()
        total_datasets = len(dataset_dois)
        logger.info(f"Found {total_datasets} unique datasets for variable '{variable}'.")

        path_observations = path_output / f"observations_{VARIABLES[variable]}.csv"
        total_records_downloaded = 0
        is_first_chunk = True
        tick = time.time()

        # Looping through each DOI to pull observations in chunks and write to CSV
        with logging_redirect_tqdm():
            pbar = tqdm(dataset_dois, desc=f"Downloading {variable}...", total=total_datasets, ascii=True)

            for doi in pbar:
                pbar.set_postfix(doi=doi[:15] + "...", total_rec=total_records_downloaded)
                chunk_filt = f"CharacteristicName eq '{variable}' and DOI eq '{doi}'"

                try:
                    obs = observations({'$top': 5000, '$filter': chunk_filt}) # Pull observations
                    df_chunk = pd.DataFrame(obs)
                    chunk_records = len(df_chunk)

                    if chunk_records == 0:
                        continue

                    total_records_downloaded += chunk_records

                    if is_first_chunk:
                        df_chunk.to_csv(path_observations, index=False, mode='w')
                        is_first_chunk = False
                    else:
                        df_chunk.to_csv(path_observations, index=False, mode='a', header=False)

                    pbar.set_postfix(total_rec=total_records_downloaded, last_chunk=chunk_records)

                except Exception as e:
                    logger.error(f"Error downloading observations for DOI '{doi}': {e}")
                    continue
        
        # Calculate total time taken for downloading observationss
        tock = time.time() - tick
        h, m, s = tock // 3600, (tock % 3600) // 60, tock % 60
        logger.info(f"Finished downloading observations for variable: '{variable}'. Total records: {total_records_downloaded}")
        logger.info(f"Time taken to download observations: {int(h)}h {int(m)}m {s:.2f}s")
        logger.info(f"Observations for variable '{variable}' written to {path_observations.name}")

if __name__ == "__main__":
    main()
