"""
Export one CSV time series per WQ station combining discrete concentrations with
daily streamflow of the co-located HYDAT Q gauge.

Output columns are ``Date,Q,Conc,Uncen`` (``Uncen = False`` for censored values),
as expected by ``run_wrtds.py``.

Accepts either:
- A single ``daily-concentration_<solute>.json`` file, or
- A ``merged/`` directory (or run directory containing ``merged/``), exporting all
  available species in one command while reusing a single open xarray streamflow
  dataset and caching extracted Q series per HYDAT gauge.

Metadata:
    Author: Manuel Álvarez Chaves (Sep. 3, 2026)

Usage
-----
    uv run python -m poseidon_data.create_timeseries <merged_json_or_dir>
        [-m <colocation-map.json>] [-q <streamflow.nc>] [--only-colocated] [--clean]
"""

import argparse
import json
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import xarray as xr
from tqdm import tqdm

from poseidon_data.utils.layout import RunLayout
from poseidon_data.utils.logger import ReportLogger
from poseidon_data.utils.paths import PATH_STREAMFLOW_NC

EXPORT_COLUMNS: list[str] = ["Date", "Q", "Conc", "Uncen"]


def _extract_q_series(
    ds_q: xr.Dataset,
    q_gauge_id: str,
    q_cache: dict[str, pd.DataFrame | None],
    logger: ReportLogger | None = None,
) -> pd.DataFrame | None:
    """Extract and cache a daily Q DataFrame (``Date, Q``) for ``q_gauge_id``."""
    if q_gauge_id in q_cache:
        return q_cache[q_gauge_id]

    try:
        q_da = ds_q["q_cms"].sel(gauge_id=q_gauge_id)
        s_q = q_da.to_series().rename("Q")
        df_q = s_q.reset_index()

        if "time" in df_q.columns:
            time_col = "time"
        elif "date" in df_q.columns:
            time_col = "date"
        else:
            time_col = next(c for c in df_q.columns if c != "Q")

        df_q = df_q.rename(columns={time_col: "Date"})
        df_q["Date"] = pd.to_datetime(df_q["Date"]).dt.normalize()
        df_q = df_q[["Date", "Q"]].copy()
        q_cache[q_gauge_id] = df_q
        return df_q
    except KeyError:
        msg = f"Warning: gauge_id '{q_gauge_id}' not found in streamflow dataset."
        if logger is not None:
            logger.warning(msg)
        else:
            print(msg)
        q_cache[q_gauge_id] = None
        return None
    except Exception as err:
        msg = f"Warning: Failed to extract Q for gauge '{q_gauge_id}': {err}"
        if logger is not None:
            logger.warning(msg)
        else:
            print(msg)
        q_cache[q_gauge_id] = None
        return None


def _build_wq_dataframe(data_obs: dict[str, Any]) -> pd.DataFrame:
    if not data_obs:
        return pd.DataFrame(columns=["Date", "Conc", "Uncen"])

    df_wq = pd.DataFrame.from_dict(data_obs, orient="index")
    df_wq.index.name = "Date"
    df_wq = df_wq.reset_index()
    df_wq["Date"] = pd.to_datetime(df_wq["Date"]).dt.normalize()
    df_wq["Conc"] = pd.to_numeric(df_wq["val"], errors="coerce")
    df_wq["Uncen"] = df_wq["remark"].fillna("").astype(str).str.strip() != "<"
    return df_wq[["Date", "Conc", "Uncen"]]


def process_daily_json(
    json_file_path: Path,
    *,
    colocation_map_path: Path | None = None,
    q_dataset_path: Path | None = None,
    only_colocated: bool = False,
    clean: bool = False,
    output_dir: Path | None = None,
    ds_q: xr.Dataset | None = None,
    q_cache: dict[str, pd.DataFrame | None] | None = None,
    colocation_map: dict[str, str] | None = None,
    logger: ReportLogger | None = None,
    show_progress: bool = True,
) -> int:
    """Export per-station CSV time series for one ``daily-concentration_<solute>.json``."""
    json_path = Path(json_file_path).resolve()
    if not json_path.is_file():
        raise FileNotFoundError(f"Source file not found: {json_path}")

    file_stem = json_path.stem
    if "_" not in file_stem:
        raise ValueError(
            f"Filename '{json_path.name}' does not follow '<prefix>_<solute>.json'."
        )
    solute = file_stem.split("_")[-1]

    layout = RunLayout.from_stage_dir(json_path)
    out_dir = Path(output_dir).resolve() if output_dir is not None else (layout.timeseries / solute)
    out_dir.mkdir(parents=True, exist_ok=True)

    # Resolve colocation map (default to <run_dir>/gis/colocation-map_final.json if present)
    resolved_map: dict[str, str]
    if colocation_map is not None:
        resolved_map = colocation_map
    else:
        map_path = colocation_map_path
        if map_path is None and layout.colocation_map_final.is_file():
            map_path = layout.colocation_map_final
        if map_path is not None:
            map_path = Path(map_path).resolve()
            if not map_path.is_file():
                raise FileNotFoundError(f"Colocation map not found: {map_path}")
            with map_path.open("r", encoding="utf-8") as fh:
                raw_map = json.load(fh)
            resolved_map = {str(k).strip(): str(v).strip() for k, v in raw_map.items()}
        else:
            resolved_map = {}

    if only_colocated and not resolved_map:
        raise ValueError(
            "Flag '--only-colocated' requires a non-empty colocation map."
        )

    # Open xarray dataset lazily if not passed in by caller
    owns_ds_q = False
    active_ds_q = ds_q
    if active_ds_q is None:
        q_path = q_dataset_path if q_dataset_path is not None else PATH_STREAMFLOW_NC
        if q_path is not None:
            q_resolved = Path(q_path).resolve()
            if not q_resolved.is_file():
                raise FileNotFoundError(f"Streamflow dataset not found: {q_resolved}")
            active_ds_q = xr.open_dataset(q_resolved)
            owns_ds_q = True

    cache = q_cache if q_cache is not None else {}

    with json_path.open("r", encoding="utf-8") as fh:
        data: dict[str, Any] = json.load(fh)

    def _log_info(msg: str) -> None:
        if logger is not None:
            logger.info(msg)
        else:
            print(msg)

    def _log_warn(msg: str) -> None:
        if logger is not None:
            logger.warning(msg)
        else:
            print(msg)

    _log_info(f"Exporting '{solute}' time series to: {out_dir}")
    exported_ids: set[str] = set()

    try:
        for station_id, station_info in tqdm(
            data.items(),
            desc=f"Exporting {solute:<16}",
            ascii=True,
            unit="station",
            disable=not show_progress,
        ):
            station_id_str = str(station_id).strip()
            if only_colocated and station_id_str not in resolved_map:
                continue

            df_wq = _build_wq_dataframe(station_info.get("data_obs", {}))

            df_q = None
            q_gauge_id = resolved_map.get(station_id_str)
            if q_gauge_id is not None and active_ds_q is not None:
                df_q = _extract_q_series(active_ds_q, q_gauge_id, cache, logger=logger)

            if df_q is not None and not df_q.empty:
                df_merged = pd.merge(df_q, df_wq, on="Date", how="outer")
            else:
                df_merged = df_wq.copy()
                df_merged["Q"] = np.nan

            df_merged = df_merged.sort_values("Date").reset_index(drop=True)
            csv_path = out_dir / f"{station_id_str}.csv"
            df_merged[EXPORT_COLUMNS].to_csv(csv_path, index=False, date_format="%Y-%m-%d")
            exported_ids.add(station_id_str)
    finally:
        if owns_ds_q and active_ds_q is not None:
            active_ds_q.close()

    # Check for stale CSVs from prior runs
    stale_files = [p for p in out_dir.glob("*.csv") if p.stem not in exported_ids]
    if stale_files:
        if clean:
            for p in stale_files:
                p.unlink()
            _log_info(f"Cleaned {len(stale_files):,} stale CSV file(s) from '{out_dir}'.")
        else:
            _log_warn(
                f"Warning: {len(stale_files):,} stale CSV file(s) remain in '{out_dir}' "
                f"from earlier runs (pass --clean to remove them)."
            )

    _log_info(f"Generated {len(exported_ids):,} CSV time series in '{out_dir}'.")
    return len(exported_ids)


def create_timeseries(
    input_path: Path,
    *,
    colocation_map_path: Path | None = None,
    q_dataset_path: Path | None = None,
    only_colocated: bool = False,
    clean: bool = False,
    show_progress: bool = True,
) -> dict[str, int]:
    """Export station CSVs for a single merged JSON or all species in a merged/run dir."""
    resolved = Path(input_path).resolve()
    if not resolved.exists():
        raise FileNotFoundError(f"Input path not found: {resolved}")

    layout = RunLayout.from_stage_dir(resolved)

    if resolved.is_file():
        json_files = [resolved]
    else:
        merged_dir = resolved if resolved.name == "merged" else layout.merged
        if not merged_dir.is_dir():
            merged_dir = resolved
        json_files = sorted(merged_dir.glob("daily-concentration_*.json"))
        if not json_files:
            raise FileNotFoundError(
                f"No 'daily-concentration_*.json' files found in '{merged_dir}'."
            )

    # Load colocation map once
    map_path = colocation_map_path
    if map_path is None and layout.colocation_map_final.is_file():
        map_path = layout.colocation_map_final

    colocation_map: dict[str, str] = {}
    if map_path is not None:
        map_resolved = Path(map_path).resolve()
        if not map_resolved.is_file():
            raise FileNotFoundError(f"Colocation map not found: {map_resolved}")
        with map_resolved.open("r", encoding="utf-8") as fh:
            raw_map = json.load(fh)
        colocation_map = {str(k).strip(): str(v).strip() for k, v in raw_map.items()}

    if only_colocated and not colocation_map:
        raise ValueError(
            "Flag '--only-colocated' was passed, but no colocation map was found or map is empty."
        )

    # Open streamflow NetCDF once and share cache across all species
    q_path = q_dataset_path if q_dataset_path is not None else PATH_STREAMFLOW_NC
    ds_q = None
    if q_path is not None:
        q_resolved = Path(q_path).resolve()
        if not q_resolved.is_file():
            raise FileNotFoundError(f"Streamflow dataset not found: {q_resolved}")
        ds_q = xr.open_dataset(q_resolved)

    ts_root = layout.timeseries
    ts_root.mkdir(parents=True, exist_ok=True)
    q_cache: dict[str, pd.DataFrame | None] = {}
    counts: dict[str, int] = {}

    try:
        with ReportLogger(ts_root) as logger:
            if map_path is not None:
                logger.info(f"Using colocation map: {Path(map_path).resolve()}")
            if q_path is not None:
                logger.info(f"Using streamflow dataset: {Path(q_path).resolve()}")

            for jf in json_files:
                solute = jf.stem.split("_")[-1]
                counts[solute] = process_daily_json(
                    jf,
                    only_colocated=only_colocated,
                    clean=clean,
                    ds_q=ds_q,
                    q_cache=q_cache,
                    colocation_map=colocation_map,
                    logger=logger,
                    show_progress=show_progress,
                )
    finally:
        if ds_q is not None:
            ds_q.close()

    return counts


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Export station time series combining continuous Q and discrete WQ samples."
    )
    parser.add_argument(
        "input_path",
        type=Path,
        help="Path to a daily-concentration_<solute>.json file, merged/ dir, or run directory.",
    )
    parser.add_argument(
        "--map",
        "-m",
        type=Path,
        default=None,
        help="Co-location map JSON (default: <run_dir>/gis/colocation-map_final.json if present).",
    )
    parser.add_argument(
        "--streamflow",
        "-q",
        type=Path,
        default=None,
        help="Streamflow NetCDF dataset with 'q_cms' (default: PATH_STREAMFLOW_NC from .env).",
    )
    parser.add_argument(
        "--only-colocated",
        action="store_true",
        help="Only export stations present as keys in the co-location map.",
    )
    parser.add_argument(
        "--clean",
        action="store_true",
        help="Remove stale station CSVs left over from previous runs.",
    )
    return parser


def main() -> None:
    parser = build_parser()
    args = parser.parse_args()
    try:
        create_timeseries(
            args.input_path,
            colocation_map_path=args.map,
            q_dataset_path=args.streamflow,
            only_colocated=args.only_colocated,
            clean=args.clean,
        )
    except Exception as err:
        print(f"Error: {err}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
