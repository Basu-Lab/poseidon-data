"""
Apply the 7-step water-quality filter to raw/preprocessed DataStream observations.

The filtering process is documented in ``docs/1_Filtering.md``. Accepts either:
- A single ``observations_<stem>.csv`` file, or
- A run directory (e.g. ``data/consolidated/2026-12-14/``) — automatically resolves
  each variable via ``preprocessed -> raw_compiled -> raw`` so TP/OP use preprocessed
  files while nitrogen variables use ``raw_compiled/`` or ``raw/``, or
- A single stage directory (e.g. ``raw_compiled/`` or ``preprocessed/``).

Before running ``BaseDataFilter.apply()``, this script joins ``MonitoringLocationType``
from the matching ``locations_<stem>.csv`` onto the observations via ``LocationId`` so
that the ``River/Stream`` filter is strictly enforced.

Metadata:
    Original author: Juliane Mai (July 28, 2025)
    Maintainer: Manuel Álvarez Chaves (since June 3, 2026)

Usage
-----
    uv run 2-filter <observations_csv_or_run_dir> [--start-date YYYY-MM-DD]
        [--end-date YYYY-MM-DD] [--variables nitrate ...] [--verbose]
"""

import argparse
import json
import sys
from contextlib import nullcontext
from pathlib import Path

import pandas as pd

from poseidon_data.utils.config import DATE_END, DATE_START
from poseidon_data.utils.filters import BaseDataFilter, NitrogenFilter, PhosphorusFilter
from poseidon_data.utils.layout import SOURCE_PRIORITY, RunLayout
from poseidon_data.utils.logger import ReportLogger
from poseidon_data.utils.variables import DOWNLOAD_VARIABLES, STEM_TO_VARIABLE, VARIABLES

PHOSPHORUS_VARIABLES = PhosphorusFilter.VARIABLES
NITROGEN_VARIABLES = NitrogenFilter.VARIABLES


def get_filter(
    name: str,
    logger: ReportLogger | None = None,
    *,
    verbose: bool = False,
    start_date: str = DATE_START,
    end_date: str = DATE_END,
) -> BaseDataFilter:
    """Return the nutrient-specific filter instance for ``name``."""
    if name in PHOSPHORUS_VARIABLES:
        return PhosphorusFilter(
            name, logger, verbose=verbose, start_date=start_date, end_date=end_date
        )
    if name in NITROGEN_VARIABLES:
        return NitrogenFilter(
            name, logger, verbose=verbose, start_date=start_date, end_date=end_date
        )
    raise ValueError(f"Variable '{name}' not recognized. No filter available.")


def infer_variable_from_path(path_to_csv: Path) -> str:
    """Infer DataStream CharacteristicName from ``observations_<stem>.csv``."""
    stem = path_to_csv.stem.split("_", 1)[-1]
    if stem in STEM_TO_VARIABLE:
        return STEM_TO_VARIABLE[stem]
    raise ValueError(
        f"Could not infer variable from filename '{path_to_csv.name}'. "
        f"Expected one of: {list(STEM_TO_VARIABLE.keys())}"
    )


def attach_monitoring_location_type(
    df: pd.DataFrame,
    locations_path: Path,
    logger: ReportLogger | None = None,
) -> pd.DataFrame:
    """Join ``MonitoringLocationType`` from ``locations_<stem>.csv`` onto ``df``."""
    if "LocationId" not in df.columns:
        raise KeyError("Observations file is missing required column 'LocationId'.")

    loc_header = pd.read_csv(locations_path, nrows=0).columns
    required = {"Id", "MonitoringLocationType"}
    missing = required - set(loc_header)
    if missing:
        raise KeyError(
            f"Locations file '{locations_path}' is missing required column(s): {sorted(missing)}"
        )

    df_loc = pd.read_csv(
        locations_path,
        usecols=["Id", "MonitoringLocationType"],
        low_memory=False,
    )
    df_loc["Id"] = df_loc["Id"].astype("string").str.strip()
    df_loc = df_loc.dropna(subset=["Id"]).drop_duplicates(subset=["Id"], keep="first")
    loc_type_map = df_loc.set_index("Id")["MonitoringLocationType"]

    df_out = df.copy()
    obs_loc_ids = df_out["LocationId"].astype("string").str.strip()
    matched = obs_loc_ids.isin(loc_type_map.index)
    n_unmatched = int((~matched).sum())
    if n_unmatched > 0:
        msg = (
            f"Locations join ({locations_path.name}): {n_unmatched:,} observation(s) "
            f"have no matching LocationId and will be dropped in location filtering."
        )
        if logger is not None:
            logger.warning(msg)
        else:
            print(msg)

    df_out["MonitoringLocationType"] = obs_loc_ids.map(loc_type_map)
    return df_out


def filter_file(
    path_csv: Path,
    *,
    output_dir: Path | None = None,
    locations_path: Path | None = None,
    start_date: str = DATE_START,
    end_date: str = DATE_END,
    verbose: bool = False,
    logger: ReportLogger | None = None,
) -> pd.DataFrame:
    """Filter a single ``observations_<stem>.csv`` and write outputs to ``filtered/``."""
    path_csv = Path(path_csv).resolve()
    if not path_csv.is_file():
        raise FileNotFoundError(f"Observations file '{path_csv}' does not exist.")

    layout = RunLayout.from_stage_dir(path_csv)
    target_dir = Path(output_dir).resolve() if output_dir is not None else layout.filtered
    target_dir.mkdir(parents=True, exist_ok=True)

    logger_ctx = nullcontext(logger) if logger is not None else ReportLogger(target_dir)

    with logger_ctx as active_logger:
        active_logger.info("-" * 80)
        active_logger.info(f"Starting filtering process for file: {path_csv}")

        variable = infer_variable_from_path(path_csv)
        stem = VARIABLES[variable]
        active_logger.info(f"Inferred variable: {variable}")

        # Locate matching locations_<stem>.csv (same folder first, then RunLayout priority)
        resolved_loc = locations_path
        if resolved_loc is None:
            resolved_loc = layout.find_locations_file(stem, preferred_dir=path_csv.parent)
        if resolved_loc is None or not resolved_loc.is_file():
            raise FileNotFoundError(
                f"Could not find 'locations_{stem}.csv' next to '{path_csv}' or in "
                f"{layout.source_dirs()}. Locations are required for River/Stream filtering."
            )
        active_logger.info(f"Using locations file: {resolved_loc}")

        df = pd.read_csv(path_csv, low_memory=False)
        if "ResultValue" not in df.columns:
            raise KeyError(
                f"'ResultValue' not found in '{path_csv.name}'. Not an observations file."
            )
        active_logger.info(f"Loaded {len(df):,} observations.")

        df = attach_monitoring_location_type(df, resolved_loc, logger=active_logger)

        flt = get_filter(
            variable,
            active_logger,
            verbose=verbose,
            start_date=start_date,
            end_date=end_date,
        )
        df_filtered = flt.apply(df)

        if flt.stats:
            stats_path = target_dir / f"stats_{stem}.json"
            with stats_path.open("w", encoding="utf-8") as fh:
                json.dump(flt.stats, fh, indent=4)
            active_logger.info(f"Filtering statistics saved to: {stats_path}")

        output_path = target_dir / path_csv.name
        if df_filtered.empty:
            if output_path.is_file():
                output_path.unlink()
                active_logger.warning(
                    f"Removed stale output file '{output_path.name}' (0 rows retained)."
                )
            active_logger.warning(
                "Filtering resulted in an empty dataset. No output CSV saved."
            )
            return df_filtered

        df_filtered.to_csv(output_path, index=False)
        active_logger.info(f"Filtering complete. Filtered data saved to: {output_path}")
        return df_filtered


def _resolve_target_variables(requested: list[str] | None) -> list[str]:
    if not requested:
        return list(DOWNLOAD_VARIABLES)
    resolved: list[str] = []
    for item in requested:
        if item in VARIABLES:
            var_name = item
        elif item in STEM_TO_VARIABLE:
            var_name = STEM_TO_VARIABLE[item]
        else:
            valid = ", ".join(sorted(VARIABLES.values()))
            raise ValueError(f"Unknown variable {item!r}. Valid stems: {valid}")
        if var_name not in resolved:
            resolved.append(var_name)
    return resolved


def filter_directory(
    input_dir: Path,
    *,
    output_dir: Path | None = None,
    variables: list[str] | None = None,
    start_date: str = DATE_START,
    end_date: str = DATE_END,
    verbose: bool = False,
) -> dict[str, int]:
    """Filter all target variables in a run directory or source stage directory."""
    resolved = Path(input_dir).resolve()
    if not resolved.is_dir():
        raise FileNotFoundError(f"Directory '{resolved}' does not exist.")

    layout = RunLayout.from_stage_dir(resolved)
    target_dir = Path(output_dir).resolve() if output_dir is not None else layout.filtered
    target_dir.mkdir(parents=True, exist_ok=True)
    target_vars = _resolve_target_variables(variables)

    is_explicit_stage = resolved.name in SOURCE_PRIORITY
    retained_counts: dict[str, int] = {}

    with ReportLogger(target_dir) as logger:
        if (
            is_explicit_stage
            and resolved.name in ("raw", "raw_compiled")
            and layout.preprocessed.is_dir()
        ):
            logger.warning(
                f"Filtering directly from '{resolved.name}/', but sibling 'preprocessed/' "
                f"exists. Pass the run directory '{layout.run_dir}' to automatically prefer "
                f"preprocessed TP/OP files."
            )

        found_any = False
        for variable in target_vars:
            stem = VARIABLES[variable]
            if is_explicit_stage:
                obs_path = resolved / f"observations_{stem}.csv"
                if not obs_path.is_file():
                    obs_path = None
            else:
                obs_path = layout.find_observations_file(stem)

            if obs_path is None:
                logger.warning(f"Observations file for '{stem}' not found; skipping.")
                continue

            found_any = True
            df_filtered = filter_file(
                obs_path,
                output_dir=target_dir,
                start_date=start_date,
                end_date=end_date,
                verbose=verbose,
                logger=logger,
            )
            retained_counts[stem] = len(df_filtered)

        if not found_any:
            raise FileNotFoundError(
                f"No observations_*.csv files found for requested variables under '{resolved}'."
            )

    return retained_counts


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Filter raw or preprocessed DataStream observations."
    )
    parser.add_argument(
        "path",
        type=Path,
        help=(
            "Path to a single observations_<stem>.csv file, a run directory "
            "(auto-resolving preprocessed -> raw_compiled -> raw), or a source directory."
        ),
    )
    parser.add_argument(
        "-o",
        "--output-dir",
        type=Path,
        default=None,
        help="Optional output directory (default: <run_dir>/filtered).",
    )
    parser.add_argument(
        "--variables",
        nargs="+",
        default=None,
        help="Optional variable subset when filtering a directory (CharacteristicName or stem).",
    )
    parser.add_argument(
        "--start-date",
        type=str,
        default=DATE_START,
        help=f"Inclusive lower date bound YYYY-MM-DD (default: {DATE_START}).",
    )
    parser.add_argument(
        "--end-date",
        type=str,
        default=DATE_END,
        help=f"Inclusive upper date bound YYYY-MM-DD (default: {DATE_END}).",
    )
    parser.add_argument(
        "--verbose",
        action="store_true",
        help="Enable verbose per-rule logging.",
    )
    return parser


def main() -> None:
    parser = build_parser()
    args = parser.parse_args()

    target: Path = args.path
    if not target.exists():
        print(f"Error: Path '{target}' does not exist.", file=sys.stderr)
        sys.exit(1)

    try:
        if target.is_file():
            filter_file(
                target,
                output_dir=args.output_dir,
                start_date=args.start_date,
                end_date=args.end_date,
                verbose=args.verbose,
            )
        else:
            filter_directory(
                target,
                output_dir=args.output_dir,
                variables=args.variables,
                start_date=args.start_date,
                end_date=args.end_date,
                verbose=args.verbose,
            )
    except Exception as err:
        print(f"Error: {err}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
