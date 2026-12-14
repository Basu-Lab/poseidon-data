"""Unified command-line interface for the poseidon-data pipeline.

Exposes every pipeline stage under ``poseidon <subcommand>`` plus two convenience
multi-step pipelines (``run-wq`` and ``run-loads``). Individual stage modules are
imported lazily so ``poseidon --help`` stays instant.

Usage
-----
    uv run poseidon --help
    uv run poseidon download --full-pull
    uv run poseidon run-wq data/consolidated/2026-12-14
    uv run poseidon run-loads data/consolidated/2026-12-14 -q <streamflow.nc> -w 8
"""

import argparse
import importlib
import sys
from pathlib import Path

from poseidon_data.utils.config import DATE_END, DATE_START
from poseidon_data.utils.layout import RunLayout
from poseidon_data.utils.paths import PATH_HYDAT_STATIONS, PATH_STREAMFLOW_NC

# {subcommand: (module_path, description)}
STAGE_COMMANDS: dict[str, tuple[str, str]] = {
    "download": (
        "poseidon_data.download",
        "Step 1:  Download raw water-quality data from DataStream",
    ),
    "merge-pulls": (
        "poseidon_data.merge_pulls",
        "Step 1b: Consolidate raw pulls using DOI-level replacement",
    ),
    "preprocess": (
        "poseidon_data.preprocessing.tp",
        "Step 1c: Reassign filtered Total Phosphorus to Orthophosphate",
    ),
    "filter": (
        "poseidon_data.filter",
        "Step 2:  Apply 7-step water-quality filter (River/Stream, 1980-2025)",
    ),
    "merge": (
        "poseidon_data.merge",
        "Step 3:  Merge filtered variables into daily species JSONs",
    ),
    "build-wq-geojson": (
        "poseidon_data.build_geojson_from_merged",
        "Step 4:  Build WQ station locations GeoJSON from merged JSONs",
    ),
    "colocate-basin": (
        "poseidon_data.basin_colocation",
        "Step 5a: Co-locate WQ and unregulated HYDAT Q stations by basin overlap",
    ),
    "colocate-river": (
        "poseidon_data.river_colocation",
        "Step 5b: Co-locate WQ and unregulated HYDAT Q stations along river networks",
    ),
    "harmonize-colocation": (
        "poseidon_data.harmonize_colocation",
        "Step 5c: Compare basin/river maps and build colocation-map_final.json",
    ),
    "build-map-geojson": (
        "poseidon_data.build_geojson_from_map",
        "Step 6:  Build co-located WQ-Q GeoJSON from a co-location map",
    ),
    "create-timeseries": (
        "poseidon_data.create_timeseries",
        "Step 7:  Export daily Q + WQ CSV time series per station",
    ),
    "run-wrtds": (
        "poseidon_data.run_wrtds",
        "Step 8:  Fit WRTDS & WRTDS-K models and compute loads/diagnostics",
    ),
    "build-publication": (
        "poseidon_data.build_publication",
        "Step 9:  Compile publication/ dataset with integrity checks",
    ),
    "benchmark-egret": (
        "poseidon_data.benchmark_egret",
        "Aux:     Benchmark wrtds-py against R EGRET",
    ),
}


def run_wq_pipeline(argv: list[str]) -> None:
    """Convenience pipeline: preprocess -> filter -> merge -> build-wq-geojson."""
    parser = argparse.ArgumentParser(
        prog="poseidon run-wq",
        description=(
            "Run the water-quality preparation pipeline on a run directory: "
            "preprocess (TP->OP) -> filter -> merge -> build-wq-geojson."
        ),
    )
    parser.add_argument(
        "run_dir",
        type=Path,
        help="Run directory containing raw_compiled/ or raw/ (e.g. data/consolidated/<date>).",
    )
    parser.add_argument(
        "--skip-preprocess",
        action="store_true",
        help="Skip Step 1c (TP->OP reassignment).",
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
        help="Enable verbose filtering and merging logs.",
    )
    args = parser.parse_args(argv)

    layout = RunLayout(args.run_dir)
    if not layout.run_dir.is_dir():
        print(f"Error: Run directory '{layout.run_dir}' does not exist.", file=sys.stderr)
        sys.exit(1)

    if not args.skip_preprocess:
        from poseidon_data.preprocessing.tp import reassign_tp_to_op

        raw_dir = layout.best_raw_dir()
        if raw_dir is None:
            print(
                f"Error: Neither raw_compiled/ nor raw/ found in '{layout.run_dir}'.",
                file=sys.stderr,
            )
            sys.exit(1)
        print("=== Step 1c: Preprocessing (TP -> OP) ===")
        reassign_tp_to_op(raw_dir=raw_dir, output_dir=layout.preprocessed, verbose=args.verbose)

    from poseidon_data.build_geojson_from_merged import build_wq_geojson
    from poseidon_data.filter import filter_directory
    from poseidon_data.merge import run_merge

    print("\n=== Step 2: Filtering ===")
    filter_directory(
        layout.run_dir,
        start_date=args.start_date,
        end_date=args.end_date,
        verbose=args.verbose,
    )

    print("\n=== Step 3: Merging ===")
    run_merge(layout.filtered, verbose=args.verbose)

    print("\n=== Step 4: Building WQ Station GeoJSON ===")
    build_wq_geojson(layout.merged)


def run_loads_pipeline(argv: list[str]) -> None:
    """Convenience pipeline: create-timeseries -> run-wrtds -> build-publication."""
    parser = argparse.ArgumentParser(
        prog="poseidon run-loads",
        description=(
            "Run the load-modeling and publication pipeline on a run directory: "
            "create-timeseries -> run-wrtds -> build-publication."
        ),
    )
    parser.add_argument(
        "run_dir",
        type=Path,
        help="Run directory containing merged/ and gis/colocation-map_final.json.",
    )
    parser.add_argument(
        "-q",
        "--streamflow",
        type=Path,
        default=PATH_STREAMFLOW_NC,
        help="Streamflow NetCDF dataset with 'q_cms' (default: PATH_STREAMFLOW_NC from .env).",
    )
    parser.add_argument(
        "-m",
        "--map",
        type=Path,
        default=None,
        help="Co-location map JSON (default: <run_dir>/gis/colocation-map_final.json).",
    )
    parser.add_argument(
        "--hydat",
        type=Path,
        default=PATH_HYDAT_STATIONS,
        help="HYDAT Q stations GeoJSON for locations.csv and unregulated verification.",
    )
    parser.add_argument(
        "-w",
        "--workers",
        type=int,
        default=1,
        help="Parallel worker processes for WRTDS fitting (default: 1).",
    )
    parser.add_argument(
        "--no-expansion",
        action="store_true",
        help="Keep WRTDS windows fixed at sparse nodes.",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Force re-fitting all stations in run_wrtds.",
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Overwrite existing publication/ directory.",
    )
    args = parser.parse_args(argv)

    layout = RunLayout(args.run_dir)
    if not layout.run_dir.is_dir():
        print(f"Error: Run directory '{layout.run_dir}' does not exist.", file=sys.stderr)
        sys.exit(1)

    from poseidon_data.build_publication import build_publication
    from poseidon_data.create_timeseries import create_timeseries
    from poseidon_data.run_wrtds import resolve_solute_targets, run_solute

    print("=== Step 7: Creating Station Time Series ===")
    create_timeseries(
        layout.merged,
        colocation_map_path=args.map,
        q_dataset_path=args.streamflow,
        only_colocated=True,
        clean=True,
    )

    print("\n=== Step 8: Fitting WRTDS / WRTDS-K ===")
    targets = resolve_solute_targets(layout.timeseries)
    for ts_dir, files_ts, is_single in targets:
        run_solute(
            ts_dir,
            files_ts=files_ts,
            single_station=is_single,
            allow_expansion=not args.no_expansion,
            workers=args.workers,
            force=args.force,
        )

    print("\n=== Step 9: Building Publication Dataset ===")
    build_publication(
        layout.run_dir,
        colocation_map_path=args.map,
        hydat_path=args.hydat,
        overwrite=args.overwrite,
    )


def _format_help() -> str:
    lines = [
        "usage: poseidon <subcommand> [options]",
        "",
        "Unified CLI for the poseidon-data pipeline.",
        "",
        "Pipeline stage subcommands:",
    ]
    for name, (_, desc) in STAGE_COMMANDS.items():
        lines.append(f"  {name:<22} {desc}")
    lines.extend(
        [
            "",
            "Convenience multi-step pipelines:",
            f"  {'run-wq':<22} Run preprocess -> filter -> merge -> build-wq-geojson",
            f"  {'run-loads':<22} Run create-timeseries -> run-wrtds -> build-publication",
            "",
            "Run 'poseidon <subcommand> --help' for subcommand-specific options.",
        ]
    )
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> None:
    args = list(sys.argv[1:] if argv is None else argv)
    if not args or args[0] in {"-h", "--help"}:
        print(_format_help())
        return

    subcommand = args[0]
    sub_args = args[1:]

    if subcommand == "run-wq":
        run_wq_pipeline(sub_args)
        return
    if subcommand == "run-loads":
        run_loads_pipeline(sub_args)
        return

    if subcommand not in STAGE_COMMANDS:
        print(f"Error: Unknown subcommand {subcommand!r}.\n", file=sys.stderr)
        print(_format_help(), file=sys.stderr)
        sys.exit(2)

    module_path, _ = STAGE_COMMANDS[subcommand]
    module = importlib.import_module(module_path)

    orig_argv = sys.argv
    try:
        sys.argv = [f"poseidon {subcommand}", *sub_args]
        module.main()
    finally:
        sys.argv = orig_argv


if __name__ == "__main__":
    main()
