"""
Apply the appropiate filters to the raw data from DataSream.
The filtering process is documented in the README.md file at `src/utils/filters/README.md`.
This is a CLI script that takes the path to the raw observations .csv as an argument and outputs the filtered data to
`data/<date>/filtered/` with the same filename. A log is saved in the same folder.

Metadata:
    Original author: Juliane Mai (July 28, 2025)
    Maintainer: Manuel Álvarez Chaves (since June 3, 2026)

Usage
-----
    python src/2_filter_raw_data_from_datastream.py <path_to_observations_csv>
"""

import argparse
import json
import sys
from pathlib import Path

import pandas as pd

from poseidon_data.utils.filters import BaseDataFilter, NitrogenFilter, PhosphorusFilter
from poseidon_data.utils.logger import ReportLogger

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

_STEM_TO_VAR = {v: k for k, v in VARIABLES.items()}

PHOSPHORUS_VARIABLES = PhosphorusFilter.VARIABLES
NITROGEN_VARIABLES   = NitrogenFilter.VARIABLES

def get_filter(name: str, logger: ReportLogger, verbose: bool = False) -> BaseDataFilter:
    """Return the correct filter instance for a given variable."""
    if name in PHOSPHORUS_VARIABLES:
        return PhosphorusFilter(name, logger, verbose=verbose)
    elif name in NITROGEN_VARIABLES:
        return NitrogenFilter(name, logger, verbose=verbose)
    else:
        raise ValueError(f"Variable '{name}' not recognized. No filter available.")
    
def infer_variable_from_path(path_to_csv: Path) -> str:
    """Infer the variable from the name of the .csv file. Observations conform to the naming convention of
    `<variable-stem>_observations.csv`."""
    stem = path_to_csv.stem
    stem = stem.split("_")[1]  # Get the part after the first underscore
    if stem in _STEM_TO_VAR:
        return _STEM_TO_VAR[stem]
    else:
        raise ValueError(f"Could not infer variable from filename '{path_to_csv.name}'. Expected one of: {list(_STEM_TO_VAR.keys())}")
    
def main():
    parser = argparse.ArgumentParser(description="Filter raw observations from DataStream.")
    parser.add_argument("path_csv", type=str, help="Path to the raw observations .csv file.")
    parser.add_argument("--verbose", action="store_true", help="Enable verbose logging of filtering steps.")
    args = parser.parse_args()

    path_csv = Path(args.path_csv)
    if not path_csv.is_file():
        print(f"Error: File '{path_csv}' does not exist.")
        sys.exit(1)

    # 1. Set up logger
    output_dir = path_csv.parent.parent / "filtered"
    output_dir.mkdir(exist_ok=True)
    logger = ReportLogger(output_dir)

    logger.info("-" * 100)
    logger.info(f"Starting filtering process for file: {path_csv}")

    # 2. Infer variable
    try:
        variable = infer_variable_from_path(path_csv)
        logger.info(f"Inferred variable: {variable}")
    except ValueError as e:
        logger.error(str(e))
        sys.exit(1)
    
    # 3. Load data
    logger.info("Loading data...")
    df = pd.read_csv(path_csv, low_memory=False)
    if 'ResultValue' not in df.columns:
        logger.error("Error: 'ResultValue' not found in .csv. This is not an `observations` file.")
        sys.exit(1)
    logger.info(f"Loaded {len(df)} observations.")

    # 4. Get filter and apply
    flt = get_filter(variable, logger, verbose=args.verbose)
    df_filtered = flt.apply(df)

    # Output JSON stats
    if hasattr(flt, "stats") and flt.stats:
        file_suffix = VARIABLES[variable]
        stats_path = output_dir / f"stats_{file_suffix}.json"

        with stats_path.open("w") as f:
            json.dump(flt.stats, f, indent=4)
        logger.info(f"Filtering statistics saved to: {stats_path}")

    if df_filtered.empty:
        logger.warning("Filtering resulted in an empty dataset. No output file will be saved.")
        sys.exit(0)

    # 5. Save filtered data
    output_path = output_dir / path_csv.name
    df_filtered.to_csv(output_path, index=False)
    logger.info(f"Filtering complete. Filtered data saved to: {output_path}")

if __name__ == "__main__":
    main()
    