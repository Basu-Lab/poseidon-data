"""
Merge raw data pulls from DataStream into a consolidated dataset.
This script crawls all <date>/raw folders in the specified data directory,
merges observations, locations, and metadata, and deduplicates records 
by retaining the most recently downloaded version.

Usage
-----
    merge-pulls <path_to_data_dir>
    uv run merge-pulls data/ --run-date 2026-10-07
"""

import argparse
from datetime import datetime
from pathlib import Path

import pandas as pd

# Map standard new solute names to the legacy variable strings
SOLUTE_MAPPING = {
    # 'inorganic-nitrogen-ammonia-nitrate-and-nitrite': 'Inorganic_nitrogen_(ammonia,_nitrate_and_nitrite)',
    'inorganic-nitrogen-nitrate-and-nitrite': 'Inorganic_nitrogen_(nitrate_and_nitrite)',
    'nitrate': 'Nitrate',
    'nitrite': 'Nitrite',
    # 'organic-nitrogen': 'Organic_Nitrogen',
    'orthophosphate': 'Orthophosphate',
    # 'soluble-reactive-phosphorus-srp': 'Soluble_Reactive_Phosphorus_(SRP)',
    'total-nitrogen-mixed-forms': 'Total_Nitrogen,_mixed_forms',
    'total-phosphorus-mixed-forms': 'Total_Phosphorus,_mixed_forms'
}

def consolidate_historical_pulls(data_dir: Path, run_date: str):
    """
    Crawls all <date>/raw folders in the data_dir.
    Merges observations, locations, and metadata into a clean consolidated dataset.
    Output: data/consolidated/<run_date>/raw_compiled/
    """
    output_dir = data_dir / "consolidated" / run_date / "raw_compiled"
    output_dir.mkdir(parents=True, exist_ok=True)
    
    log_file_path = output_dir / "report.log"
    
    # Helper function to write to the log file
    def write_log(msg: str):
        with open(log_file_path, "a", encoding="utf-8") as f:
            f.write(msg + "\n")
            
    # Clear out the log file if it already exists from a previous run today
    with open(log_file_path, "w", encoding="utf-8") as f:
        f.write(f"Consolidation Report - Run Date: {run_date}\n")
        f.write("=" * 65 + "\n\n")

    # Discover all <date>/raw directories (excluding the consolidated folder itself)
    raw_dirs = sorted([
        p for p in data_dir.glob("*/raw") 
        if p.is_dir() and "consolidated" not in p.parts
    ])
    
    if not raw_dirs:
        print(f"No raw directories found in {data_dir}")
        write_log(f"Error: No raw directories found in {data_dir}")
        return
        
    print(f"Found {len(raw_dirs)} data pulls. Consolidating into {output_dir}")
    print(f"Detailed logs will be written to: {log_file_path}\n")
    write_log(f"Found {len(raw_dirs)} data pulls in '{data_dir}'\n")

    for standard_solute, legacy_solute in SOLUTE_MAPPING.items():
        print(f"Processing '{standard_solute}'...")
        write_log(f"Processing '{standard_solute}'")
        write_log("-" * 65)
        
        obs_list, loc_list, meta_list = [], [], []
        
        for raw_dir in raw_dirs:
            pull_date = raw_dir.parent.name
            
            # File name definitions (New vs Legacy)
            files_to_check = {
                'observations': [
                    raw_dir / f"observations_{standard_solute}.csv",
                    raw_dir / f"Observations_for_variable_{legacy_solute}.csv"
                ],
                'locations': [
                    raw_dir / f"locations_{standard_solute}.csv",
                    raw_dir / f"Locations_for_variable_{legacy_solute}.csv"
                ],
                'metadata': [
                    raw_dir / f"metadata_{standard_solute}.csv",
                    raw_dir / f"Metadata_for_variable_{legacy_solute}.csv"
                ]
            }
            
            # Load Observations
            for file_path in files_to_check['observations']:
                if file_path.exists():
                    df = pd.read_csv(file_path, low_memory=False)
                    df['DownloadDate'] = pull_date
                    obs_list.append(df)
                    break 
                    
            # Load Locations
            for file_path in files_to_check['locations']:
                if file_path.exists():
                    df = pd.read_csv(file_path, low_memory=False)
                    df['DownloadDate'] = pull_date
                    loc_list.append(df)
                    break
                    
            # Load Metadata
            for file_path in files_to_check['metadata']:
                if file_path.exists():
                    df = pd.read_csv(file_path, low_memory=False)
                    df['DownloadDate'] = pull_date
                    meta_list.append(df)
                    break

        obs_counts, loc_counts, meta_counts = {}, {}, {}

        # --- Consolidate Observations ---
        if obs_list:
            df_obs = pd.concat(obs_list, ignore_index=True)
            df_obs.sort_values('DownloadDate', ascending=False, inplace=True)
            
            df_obs.drop_duplicates(subset=['Id'], keep='first', inplace=True)
            
            out_obs = output_dir / f"observations_{standard_solute}.csv"
            df_obs.to_csv(out_obs, index=False)
            
            obs_counts = df_obs['DownloadDate'].value_counts().to_dict()
            write_log(f"    * Observations: Retained {len(df_obs):,} unique records.")
        else:
            write_log("    * Observations: None found.")

        # --- Consolidate Locations ---
        if loc_list:
            df_loc = pd.concat(loc_list, ignore_index=True)
            df_loc.sort_values('DownloadDate', ascending=False, inplace=True)
            
            df_loc.drop_duplicates(subset=['Id'], keep='first', inplace=True)
            
            out_loc = output_dir / f"locations_{standard_solute}.csv"
            df_loc.to_csv(out_loc, index=False)
            
            loc_counts = df_loc['DownloadDate'].value_counts().to_dict()
            write_log(f"    * Locations: Retained {len(df_loc):,} unique stations.")

        # --- Consolidate Metadata ---
        if meta_list:
            df_meta = pd.concat(meta_list, ignore_index=True)
            df_meta.sort_values('DownloadDate', ascending=False, inplace=True)
            
            dedupe_col = 'DOI' if 'DOI' in df_meta.columns else df_meta.columns[0]
            df_meta.drop_duplicates(subset=[dedupe_col], keep='first', inplace=True)
            
            out_meta = output_dir / f"metadata_{standard_solute}.csv"
            df_meta.to_csv(out_meta, index=False)
            
            meta_counts = df_meta['DownloadDate'].value_counts().to_dict()
            write_log(f"    * Metadata: Retained {len(df_meta):,} unique datasets.")

        # --- Summary Table ---
        all_dates = sorted(set(list(obs_counts) + list(loc_counts) + list(meta_counts)), reverse=True)
        
        if all_dates:
            write_log("\n")
            write_log(f"    {'Pull Date':<12} | {'Observations':<12} | {'Locations':<12} | {'Metadata':<12}")
            write_log(f"    {'-'*12}-+-{'-'*12}-+-{'-'*12}-+-{'-'*12}")
            
            for d in all_dates:
                o_c = f"{obs_counts.get(d, 0):,}"
                l_c = f"{loc_counts.get(d, 0):,}"
                m_c = f"{meta_counts.get(d, 0):,}"
                write_log(f"    {d:<12} | {o_c:<12} | {l_c:<12} | {m_c:<12}")
                
        write_log("\n")
        
    print("Consolidation complete.")


def main():
    parser = argparse.ArgumentParser(description="Consolidate raw DataStream pulls into a single deduplicated dataset.")
    parser.add_argument("data_dir", type=Path, help="Path to the base data directory containing <date>/raw folders.")
    parser.add_argument("--run-date", type=str, default=datetime.today().strftime('%Y-%m-%d'), 
                        help="The date identifier for the consolidated output folder (default: today's date).")
    
    args = parser.parse_args()
    
    if not args.data_dir.is_dir():
        print(f"Error: Directory '{args.data_dir}' does not exist.")
        return

    consolidate_historical_pulls(args.data_dir, args.run_date)


if __name__ == "__main__":
    main()
