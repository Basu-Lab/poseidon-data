"""
Export one CSV time series per WQ station, combining discrete concentrations with the daily streamflow of the
co-located Q station. Output columns are `Date,Q,Conc,Uncen` (`Uncen = False` for censored values), as expected by
`run_wrtds.py`.

Metadata:
    Author: Manuel Álvarez Chaves (Sep. 3, 2026)

Usage
-----
    uv run python src/poseidon_data/create_timeseries.py <daily-concentration_<solute>.json>
        [-m <colocation-map.json>] [-q <streamflow.nc>] [--only-colocated]

The streamflow dataset must be readable by xarray and contain a `q_cms` variable indexed by `gauge_id` (HYDAT ID).

Example
-------
    uv run python src/poseidon_data/create_timeseries.py data/consolidated/2026-10-07/merged/daily-concentration_nitrate.json \\
        -m data/consolidated/2026-10-07/gis/colocation-map_final.json -q <streamflow.nc> --only-colocated
    -> data/consolidated/2026-10-07/timeseries/nitrate/<wq_id>.csv
"""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr
from tqdm import tqdm


def process_daily_json(
    json_file_path: Path,
    colocation_map_path: Path | None = None,
    q_dataset_path: Path | None = None,
    only_colocated: bool = False,
) -> None:
    json_path = json_file_path.resolve()
    if not json_path.exists():
        raise FileNotFoundError(f"Source file not found: {json_path}")

    # Extract solute name (e.g., 'daily-concentration_nitrate.json' -> 'nitrate')
    file_stem = json_path.stem
    if "_" not in file_stem:
        raise ValueError(
            f"Filename '{json_path.name}' does not follow '<prefix>_<solute>.json'"
        )
    solute = file_stem.split("_")[-1]

    # Target directory: data/<date>/timeseries/<solute>
    out_dir = json_path.parent.parent / "timeseries" / solute
    out_dir.mkdir(parents=True, exist_ok=True)

    print("Loading data...")

    # Load colocation mapping if provided
    colocation_map = {}
    if colocation_map_path:
        coloc_path = colocation_map_path.resolve()
        if not coloc_path.exists():
            raise FileNotFoundError(f"Colocation map not found: {coloc_path}")
        with coloc_path.open("r", encoding="utf-8") as f:
            colocation_map = json.load(f)

    if only_colocated and not colocation_map:
        raise ValueError(
            "Flag '--only-colocated' was passed, but no colocation map was provided or the map is empty."
        )

    # Open xarray dataset lazily if provided
    ds_q = None
    if q_dataset_path:
        q_path = q_dataset_path.resolve()
        if not q_path.exists():
            raise FileNotFoundError(f"Streamflow dataset not found: {q_path}")
        ds_q = xr.open_dataset(q_path)

    with json_path.open("r", encoding="utf-8") as f:
        data = json.load(f)

    print(f"Exporting station time series to: {out_dir}")
    stations_exported = 0

    try:
        pbar = tqdm(data.items(), desc="Processing stations", ascii=True, unit="station")
        for station_id, station_info in pbar:
            station_id_str = str(station_id)

            # Skip non-colocated stations if requested
            if only_colocated and station_id_str not in colocation_map:
                continue

            data_obs = station_info.get("data_obs", {})

            # Build WQ DataFrame from observation entries
            if data_obs:
                df_wq = pd.DataFrame.from_dict(data_obs, orient="index")
                df_wq.index.name = "Date"
                df_wq = df_wq.reset_index()
                df_wq["Date"] = pd.to_datetime(df_wq["Date"]).dt.normalize()
                df_wq["Conc"] = pd.to_numeric(df_wq["val"], errors="coerce")
                df_wq["Uncen"] = df_wq["remark"].fillna("").astype(str).str.strip() != "<"
                df_wq = df_wq[["Date", "Conc", "Uncen"]]
            else:
                df_wq = pd.DataFrame(columns=["Date", "Conc", "Uncen"])

            # Check for linked Q gauge and extract continuous flow series
            df_q = None
            q_gauge_id = colocation_map.get(station_id_str)
            if q_gauge_id is not None and ds_q is not None:
                try:
                    q_da = ds_q["q_cms"].sel(gauge_id=str(q_gauge_id))
                    s_q = q_da.to_series().rename("Q")
                    df_q = s_q.reset_index()
                    
                    # Assume primary time coordinate name or fallback to first non-Q column
                    time_col = "time" if "time" in df_q.columns else "date" if "date" in df_q.columns else df_q.columns[0]
                    df_q = df_q.rename(columns={time_col: "Date"})
                    df_q["Date"] = pd.to_datetime(df_q["Date"]).dt.normalize()
                    df_q = df_q[["Date", "Q"]]
                except KeyError:
                    print(f"Warning: gauge_id '{q_gauge_id}' not found in streamflow dataset.")
                except Exception as e:
                    print(f"Warning: Failed to fetch Q for gauge '{q_gauge_id}': {e}")

            # Outer join to incorporate full Q time horizon alongside discrete WQ samples
            if df_q is not None and not df_q.empty:
                df_merged = pd.merge(df_q, df_wq, on="Date", how="outer")
            else:
                df_merged = df_wq.copy()
                df_merged["Q"] = np.nan

            df_merged = df_merged.sort_values("Date").reset_index(drop=True)

            # Export standardized columns
            cols_to_export = ["Date", "Q", "Conc", "Uncen"]
            csv_path = out_dir / f"{station_id}.csv"
            df_merged[cols_to_export].to_csv(csv_path, index=False, date_format="%Y-%m-%d")
            stations_exported += 1

    finally:
        if ds_q is not None:
            ds_q.close()

    print(f"Generated {stations_exported} CSV time series in '{out_dir}'.")


def main():
    parser = argparse.ArgumentParser(
        description="Export full station time series combining continuous Q and discrete WQ observations."
    )
    parser.add_argument(
        "json_file",
        type=str,
        help="Path to daily-concentration_<solute>.json",
    )
    parser.add_argument(
        "--map",
        "-m",
        type=str,
        default=None,
        help="Optional path to WQ-to-Q colocation map JSON",
    )
    parser.add_argument(
        "--streamflow",
        "-q",
        type=str,
        default=None,
        help="Optional path to xarray dataset containing 'q_cms'",
    )
    parser.add_argument(
        "--only-colocated",
        action="store_true",
        help="Only export stations that exist as keys in the colocation map",
    )

    args = parser.parse_args()

    coloc_path = Path(args.map) if args.map else None
    q_path = Path(args.streamflow) if args.streamflow else None

    process_daily_json(
        Path(args.json_file),
        colocation_map_path=coloc_path,
        q_dataset_path=q_path,
        only_colocated=args.only_colocated,
    )


if __name__ == "__main__":
    main()
