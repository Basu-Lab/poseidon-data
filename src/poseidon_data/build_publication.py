"""
Prepare WRTDS results and merged daily observations for publication, with integrity checks.

Copies accepted fits from ``results/`` (summaries and daily results) into ``publication/``,
dropping rejected fits and accepted fits without any valid monthly loads, stripping years
listed in ``years_rejected``, and compiling:

- ``results/monthly_loads.csv``: monthly loads of accepted stations
  (``station_id, nutrient, year, month, load_kg, days_missing_pred, days_missing_flow``).
- ``observations.csv``: all merged daily observations
  (``station_id, date, nutrient, concentration_mg_L, censored, detection_limit_mg_L,
  num_samples, combination_method``), reading daily provenance directly from ``merged/``
  (falling back to ``utils.solutes`` on ``filtered/`` if older merged JSONs lack provenance).
- ``sources.csv``: ``DOI, DatasetName, Version`` of every contributing dataset from metadata
  files resolved in ``RunLayout`` priority order (``preprocessed -> raw_compiled -> raw``).
- ``locations.csv``: one row per WQ station from ``merged/`` paired with its co-located
  HYDAT Q gauge from ``gis/colocation-map_final.json``.

After writing all outputs, runs an automated integrity check verifying:
1. All observation dates fall within ``DATE_START..DATE_END`` (``1980-01-01..2025-12-31``).
2. Zero missing/NaN values in required ID, date, concentration, and censoring columns.
3. Referential integrity across ``results/``, ``observations.csv``, ``locations.csv``,
   and ``sources.csv``.
4. Unregulated HYDAT compliance (every co-located Q gauge has ``regulated == False``) when
   ``HYDAT_Stations.geojson`` is available.

Metadata:
    Maintainer: Manuel Álvarez Chaves (since November 19, 2026)

Usage
-----
    uv run python -m poseidon_data.build_publication <run_dir> [-o OUT] [--overwrite]
"""

import argparse
import json
import shutil
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import geopandas as gpd
import pandas as pd
from tqdm import tqdm

from poseidon_data.run_wrtds import compute_monthly_loads, write_summary
from poseidon_data.utils.config import DATE_END, DATE_START, EPSG_WGS84
from poseidon_data.utils.layout import RunLayout
from poseidon_data.utils.paths import PATH_HYDAT_STATIONS
from poseidon_data.utils.solutes import collapse_variable_daily, combine_species_daily
from poseidon_data.utils.spatial import load_hydat_stations
from poseidon_data.utils.variables import SPECIES, VARIABLES

PUBLICATION_DIR: str = "publication"
METADATA_COLUMNS: list[str] = ["DOI", "DatasetName", "Version"]

MONTHLY_COLUMNS: list[str] = [
    "station_id",
    "nutrient",
    "year",
    "month",
    "load_kg",
    "days_missing_pred",
    "days_missing_flow",
]

OBSERVATION_COLUMNS: list[str] = [
    "station_id",
    "date",
    "nutrient",
    "concentration_mg_L",
    "censored",
    "detection_limit_mg_L",
    "num_samples",
    "combination_method",
]

LOCATION_COLUMNS: list[str] = [
    "wq_station_id",
    "wq_name",
    "wq_latitude",
    "wq_longitude",
    "wq_crs",
    "q_station_id",
    "q_name",
    "q_latitude",
    "q_longitude",
    "q_crs",
]


@dataclass
class IntegrityReport:
    """Result of post-build publication integrity checks."""

    errors: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)
    stats: dict[str, Any] = field(default_factory=dict)

    @property
    def ok(self) -> bool:
        return len(self.errors) == 0


# =============================================================================
# Results and Monthly Loads
# =============================================================================


def copy_results(
    results_dir: Path,
    out_dir: Path,
    *,
    show_progress: bool = True,
) -> tuple[list[pd.DataFrame], dict[str, dict[str, Any]]]:
    """Copy accepted stations without rejected years; return monthly frames and kept records."""
    out_dir.mkdir(parents=True, exist_ok=True)
    monthly: list[pd.DataFrame] = []
    kept_by_solute: dict[str, dict[str, Any]] = {}

    for summary_path in sorted(results_dir.glob("summary_*.json")):
        solute = summary_path.stem.removeprefix("summary_")
        summary = json.loads(summary_path.read_text(encoding="utf-8"))
        accepted = {k: r for k, r in summary.items() if r.get("status") == "accepted"}
        out_solute_dir = out_dir / solute
        out_solute_dir.mkdir(parents=True, exist_ok=True)

        kept: dict[str, Any] = {}
        for station_id, record in tqdm(
            accepted.items(),
            desc=f"Results {solute:<16}",
            unit="station",
            ascii=True,
            disable=not show_progress,
        ):
            csv_in = results_dir / solute / f"{station_id}.csv"
            if not csv_in.is_file():
                print(f"Warning: Missing daily results CSV '{csv_in}'; skipping.")
                continue

            df = pd.read_csv(csv_in, index_col="Date", parse_dates=["Date"])
            rejected = [int(y) for y in str(record.get("years_rejected", "")).split(",") if y]
            if rejected:
                df = df[~df.index.year.isin(rejected)]

            loads = compute_monthly_loads(df)
            if loads.empty:
                continue

            df.to_csv(out_solute_dir / f"{station_id}.csv", date_format="%Y-%m-%d")
            loads.insert(0, "nutrient", solute)
            loads.insert(0, "station_id", str(station_id))
            monthly.append(loads)
            kept[str(station_id)] = record

        n_rejected = len(summary) - len(accepted)
        n_no_loads = len(accepted) - len(kept)
        n_monthly_only = sum(1 for r in kept.values() if not r.get("annual_load_kg"))
        print(
            f"{solute}: {len(kept):,} of {len(summary):,} stations kept "
            f"({n_rejected:,} rejected fits and {n_no_loads:,} accepted fits without "
            f"valid monthly loads dropped; {n_monthly_only:,} with monthly loads only)"
        )
        write_summary(out_dir / summary_path.name, kept)
        kept_by_solute[solute] = kept

    return monthly, kept_by_solute


# =============================================================================
# Observations (Reading Provenance from merged/, with filtered/ Fallback)
# =============================================================================


def _has_embedded_provenance(merged: dict[str, Any]) -> bool:
    """Return True if merged JSON records already carry daily provenance fields."""
    for station in merged.values():
        for obs in station.get("data_obs", {}).values():
            return {"num_samples", "combination_method", "dois"} <= set(obs.keys())
    return True


def _fallback_species_details(
    species: str,
    filtered_dir: Path,
    stations: set[str],
) -> pd.DataFrame:
    """Recompute daily provenance via shared ``utils.solutes`` for legacy merged JSONs."""
    daily_by_var: dict[str, pd.DataFrame] = {}
    for var in SPECIES[species]:
        path = filtered_dir / f"observations_{VARIABLES[var]}.csv"
        if not path.is_file():
            continue
        df = pd.read_csv(path, low_memory=False, dtype={"LocationId": str})
        df = df.loc[df["LocationId"].astype("string").str.strip().isin(stations)]
        daily_by_var[var] = collapse_variable_daily(df)
    combined, _ = combine_species_daily(species, daily_by_var)
    return combined[["num_samples", "detection_limit_mg_L", "combination_method", "dois"]]


def build_observations(
    project_dir: Path,
    *,
    show_progress: bool = True,
) -> tuple[pd.DataFrame, set[str]]:
    """Compile all merged daily observations and return ``(df_observations, contributing_dois)``."""
    layout = RunLayout(project_dir)
    merged_dir = layout.merged
    filtered_dir = layout.filtered

    frames: list[pd.DataFrame] = []
    dois: set[str] = set()

    for species in tqdm(
        SPECIES,
        desc="Observations",
        unit="species",
        ascii=True,
        disable=not show_progress,
    ):
        merged_path = merged_dir / f"daily-concentration_{species}.json"
        if not merged_path.is_file():
            print(f"Warning: '{merged_path}' not found. Skipping {species}.")
            continue

        merged = json.loads(merged_path.read_text(encoding="utf-8"))
        if not merged:
            continue

        if _has_embedded_provenance(merged):
            rows: list[dict[str, Any]] = []
            for station_id, station in merged.items():
                st_str = str(station_id).strip()
                for dt, obs in station.get("data_obs", {}).items():
                    obs_dois = obs.get("dois") or []
                    for d in obs_dois:
                        if d:
                            dois.add(str(d).strip())
                    rows.append(
                        {
                            "station_id": st_str,
                            "date": str(dt),
                            "nutrient": species,
                            "concentration_mg_L": obs.get("val"),
                            "censored": obs.get("remark") == "<",
                            "detection_limit_mg_L": obs.get("detection_limit_mg_L"),
                            "num_samples": obs.get("num_samples"),
                            "combination_method": obs.get("combination_method"),
                        }
                    )
            if rows:
                df_sp = pd.DataFrame(rows, columns=OBSERVATION_COLUMNS)
                df_sp["num_samples"] = df_sp["num_samples"].astype("Int64")
                frames.append(df_sp)
        else:
            # Legacy merged JSON fallback: join provenance via shared utils.solutes
            base_rows = [
                (str(st_id).strip(), str(dt), obs.get("val"), obs.get("remark") == "<")
                for st_id, station in merged.items()
                for dt, obs in station.get("data_obs", {}).items()
            ]
            if not base_rows:
                continue
            obs_df = pd.DataFrame(
                base_rows,
                columns=["station_id", "date", "concentration_mg_L", "censored"],
            ).set_index(["station_id", "date"])
            stations = set(obs_df.index.get_level_values("station_id"))
            details = _fallback_species_details(species, filtered_dir, stations)
            obs_df = obs_df.join(details, how="left")

            for d_list in obs_df["dois"].dropna():
                if isinstance(d_list, (list, set, tuple)):
                    dois.update(str(d).strip() for d in d_list if d)

            obs_df = obs_df.drop(columns=["dois"])
            obs_df["num_samples"] = obs_df["num_samples"].astype("Int64")
            obs_df.insert(0, "nutrient", species)
            frames.append(obs_df.reset_index()[OBSERVATION_COLUMNS])

    if not frames:
        return pd.DataFrame(columns=OBSERVATION_COLUMNS), dois

    return pd.concat(frames, ignore_index=True)[OBSERVATION_COLUMNS], dois


# =============================================================================
# Sources
# =============================================================================


def build_sources(project_dir: Path, dois: set[str]) -> pd.DataFrame:
    """Build ``sources.csv`` (DOI, DatasetName, Version) using ``RunLayout`` priority."""
    layout = RunLayout(project_dir)
    source_dirs = layout.source_dirs()

    frames: list[pd.DataFrame] = []
    for priority_idx, folder in enumerate(source_dirs):
        for path in sorted(folder.glob("metadata_*.csv")):
            header = set(pd.read_csv(path, nrows=0).columns)
            if "DOI" not in header:
                continue
            usecols = [c for c in METADATA_COLUMNS if c in header]
            has_dl_date = "DownloadDate" in header
            if has_dl_date:
                usecols.append("DownloadDate")

            df = pd.read_csv(path, usecols=usecols, low_memory=False)
            for col in METADATA_COLUMNS:
                if col not in df.columns:
                    df[col] = pd.NA
            if not has_dl_date:
                df["DownloadDate"] = ""
            df["_priority"] = priority_idx
            frames.append(df)

    if not frames:
        print(
            f"Warning: No metadata_*.csv files found in {source_dirs} of '{project_dir}'."
        )
        return pd.DataFrame(columns=METADATA_COLUMNS)

    meta = pd.concat(frames, ignore_index=True)
    meta["DOI"] = meta["DOI"].astype("string").str.strip()
    meta["DownloadDate"] = meta["DownloadDate"].fillna("").astype(str)

    # Prefer highest-priority dir (preprocessed -> raw_compiled -> raw), then newest DownloadDate
    meta = meta.sort_values(
        by=["_priority", "DownloadDate"],
        ascending=[True, False],
        kind="stable",
    ).drop_duplicates(subset=["DOI"], keep="first")

    meta = meta.loc[meta["DOI"].isin(dois)]

    missing = dois - set(meta["DOI"].dropna())
    if missing:
        print(
            f"Warning: {len(missing)} DOI(s) without metadata: {', '.join(sorted(missing)[:10])}"
        )

    return meta[METADATA_COLUMNS].sort_values("DOI").reset_index(drop=True)


# =============================================================================
# Locations
# =============================================================================


def load_wq_locations(merged_dir: Path) -> dict[str, dict[str, Any]]:
    """Station metadata (name, coordinates, CRS) from the merged species JSONs."""
    stations: dict[str, dict[str, Any]] = {}
    for species in SPECIES:
        merged_path = merged_dir / f"daily-concentration_{species}.json"
        if not merged_path.is_file():
            continue
        merged = json.loads(merged_path.read_text(encoding="utf-8"))
        for station_id, info in merged.items():
            st_key = str(station_id).strip()
            if st_key not in stations:
                stations[st_key] = {
                    "wq_name": info.get("name"),
                    "wq_latitude": info.get("latitude"),
                    "wq_longitude": info.get("longitude"),
                    "wq_crs": info.get("crs") or "UNKWN",
                }
    return stations


def load_q_locations(project_dir: Path, hydat_path: Path | None) -> dict[str, dict[str, Any]]:
    """Q station metadata (name, WGS84 coordinates) from HYDAT or colocated GeoJSON."""
    layout = RunLayout(project_dir)
    has_hydat = False
    try:
        has_hydat = hydat_path is not None and Path(hydat_path).is_file()
    except OSError:
        has_hydat = False

    if has_hydat and hydat_path is not None:
        gdf = load_hydat_stations(hydat_path, crs=EPSG_WGS84, unregulated_only=False)
        return {
            str(row["StationNum"]).strip(): {
                "q_name": row.get("NameNom"),
                "q_latitude": float(row.geometry.y),
                "q_longitude": float(row.geometry.x),
                "q_crs": "WGS84",
            }
            for _, row in gdf.iterrows()
        }

    geojson_path = layout.colocated_geojson
    if geojson_path.is_file():
        gdf = gpd.read_file(geojson_path).to_crs(EPSG_WGS84)
        gdf = gdf[gdf["type"] == "Q"]
        return {
            str(row["gauge_id"]).strip(): {
                "q_name": row.get("name"),
                "q_latitude": float(row.geometry.y),
                "q_longitude": float(row.geometry.x),
                "q_crs": "WGS84",
            }
            for _, row in gdf.iterrows()
        }

    print(
        f"Warning: Neither HYDAT stations ('{hydat_path}') nor '{geojson_path}' found; "
        "Q station coordinates will be empty."
    )
    return {}


def build_locations(
    project_dir: Path,
    *,
    colocation_map_path: Path | None = None,
    hydat_path: Path | None = PATH_HYDAT_STATIONS,
) -> pd.DataFrame:
    """Build ``locations.csv`` pairing WQ stations from ``merged/`` with co-located Q gauges."""
    layout = RunLayout(project_dir)
    wq_meta = load_wq_locations(layout.merged)

    map_path = Path(colocation_map_path) if colocation_map_path else layout.colocation_map_final
    if map_path.is_file():
        raw_map = json.loads(map_path.read_text(encoding="utf-8"))
        coloc_map = {str(k).strip(): str(v).strip() for k, v in raw_map.items()}
        q_meta = load_q_locations(project_dir, hydat_path)
    else:
        print(
            f"Warning: '{map_path}' not found. Writing WQ stations without Q co-location."
        )
        coloc_map = {}
        q_meta = {}

    rows: list[dict[str, Any]] = []
    missing_wq, missing_q = 0, 0
    for wq_id in sorted(set(wq_meta) | set(coloc_map)):
        wq_info = wq_meta.get(wq_id)
        if wq_info is None:
            missing_wq += 1
            wq_info = {}

        q_id = coloc_map.get(wq_id)
        q_info: dict[str, Any] = {}
        if q_id is not None:
            q_info = q_meta.get(q_id) or {}
            if not q_info:
                missing_q += 1

        rows.append(
            {
                "wq_station_id": wq_id,
                "wq_name": wq_info.get("wq_name"),
                "wq_latitude": wq_info.get("wq_latitude"),
                "wq_longitude": wq_info.get("wq_longitude"),
                "wq_crs": wq_info.get("wq_crs"),
                "q_station_id": q_id,
                "q_name": q_info.get("q_name"),
                "q_latitude": q_info.get("q_latitude"),
                "q_longitude": q_info.get("q_longitude"),
                "q_crs": q_info.get("q_crs"),
            }
        )

    if missing_wq:
        print(
            f"Warning: {missing_wq:,} WQ station(s) from '{map_path.name}' not found in 'merged/'."
        )
    if missing_q:
        print(
            f"Warning: {missing_q:,} Q station(s) from '{map_path.name}' not found in Q metadata."
        )
    return pd.DataFrame(rows, columns=LOCATION_COLUMNS)


# =============================================================================
# Post-Build Integrity Verification
# =============================================================================


def verify_publication(
    *,
    observations: pd.DataFrame,
    sources: pd.DataFrame,
    locations: pd.DataFrame,
    kept_by_solute: dict[str, dict[str, Any]],
    contributing_dois: set[str],
    hydat_path: Path | None = PATH_HYDAT_STATIONS,
    start_date: str = DATE_START,
    end_date: str = DATE_END,
) -> IntegrityReport:
    """Verify temporal bounds, non-null invariants, referential integrity, and unregulated Q."""
    report = IntegrityReport()

    # 1. Required non-null checks in observations & locations
    if not observations.empty:
        for col in ("station_id", "date", "nutrient", "concentration_mg_L", "censored"):
            n_null = int(observations[col].isna().sum())
            if n_null > 0:
                report.errors.append(
                    f"observations.csv has {n_null:,} null value(s) in required column '{col}'."
                )

        # 2. Temporal window check (1980-01-01..2025-12-31)
        dates_str = observations["date"].dropna().astype(str)
        out_of_range = dates_str[(dates_str < start_date) | (dates_str > end_date)]
        if not out_of_range.empty:
            report.errors.append(
                f"observations.csv has {len(out_of_range):,} row(s) outside "
                f"[{start_date}, {end_date}] (min={dates_str.min()}, max={dates_str.max()})."
            )

    if not locations.empty:
        n_null_wq = int(locations["wq_station_id"].isna().sum())
        if n_null_wq > 0:
            report.errors.append(
                f"locations.csv has {n_null_wq:,} null value(s) in 'wq_station_id'."
            )

    # 3. Referential integrity: observations & results stations -> locations.csv
    loc_wq_ids = (
        set(locations["wq_station_id"].dropna().astype(str).str.strip())
        if not locations.empty
        else set()
    )
    obs_wq_ids = (
        set(observations["station_id"].dropna().astype(str).str.strip())
        if not observations.empty
        else set()
    )
    missing_obs_locs = sorted(obs_wq_ids - loc_wq_ids)
    if missing_obs_locs:
        report.errors.append(
            f"{len(missing_obs_locs):,} station(s) in observations.csv missing from "
            f"locations.csv (sample: {missing_obs_locs[:5]})."
        )

    result_wq_ids = {
        str(st_id).strip()
        for records in kept_by_solute.values()
        for st_id in records
    }
    missing_res_locs = sorted(result_wq_ids - loc_wq_ids)
    if missing_res_locs:
        report.errors.append(
            f"{len(missing_res_locs):,} station(s) in results/ missing from "
            f"locations.csv (sample: {missing_res_locs[:5]})."
        )

    # 4. Referential integrity: contributing DOIs -> sources.csv
    source_dois = (
        set(sources["DOI"].dropna().astype(str).str.strip()) if not sources.empty else set()
    )
    missing_dois = sorted(contributing_dois - source_dois)
    if missing_dois:
        report.warnings.append(
            f"{len(missing_dois):,} contributing DOI(s) absent from sources.csv "
            f"(sample: {missing_dois[:5]})."
        )

    # 5. Unregulated HYDAT compliance check when HYDAT_Stations.geojson is available
    has_hydat = False
    try:
        has_hydat = hydat_path is not None and Path(hydat_path).is_file()
    except OSError:
        has_hydat = False

    if has_hydat and hydat_path is not None:
        unreg_gdf = load_hydat_stations(hydat_path, unregulated_only=True)
        unreg_ids = set(unreg_gdf["StationNum"].astype(str).str.strip())

        loc_q_ids = (
            set(locations["q_station_id"].dropna().astype(str).str.strip())
            if not locations.empty
            else set()
        )
        res_q_ids = {
            str(rec["Q_station_id"]).strip()
            for records in kept_by_solute.values()
            for rec in records.values()
            if rec.get("Q_station_id") is not None and not pd.isna(rec.get("Q_station_id"))
        }
        all_used_q = {q for q in (loc_q_ids | res_q_ids) if q}
        bad_q = sorted(all_used_q - unreg_ids)
        if bad_q:
            report.errors.append(
                f"{len(bad_q):,} co-located HYDAT Q gauge(s) in publication are regulated or "
                f"unknown (expected regulated=False): {bad_q[:10]}"
            )

    report.stats = {
        "observations": len(observations),
        "sources": len(sources),
        "locations": len(locations),
        "result_stations_by_solute": {k: len(v) for k, v in kept_by_solute.items()},
    }
    return report


def build_publication(
    project_dir: Path,
    *,
    out_dir: Path | None = None,
    colocation_map_path: Path | None = None,
    hydat_path: Path | None = PATH_HYDAT_STATIONS,
    overwrite: bool = False,
    verify: bool = True,
    warn_only: bool = False,
    show_progress: bool = True,
) -> IntegrityReport:
    """Build the complete ``publication/`` dataset and run post-build integrity checks."""
    project_dir = Path(project_dir).resolve()
    layout = RunLayout(project_dir)
    results_dir = layout.results
    if not results_dir.is_dir():
        raise FileNotFoundError(f"Results directory '{results_dir}' does not exist.")

    target_dir = Path(out_dir).resolve() if out_dir is not None else layout.publication
    if target_dir.exists():
        if not overwrite:
            raise FileExistsError(
                f"Output directory '{target_dir}' already exists. Pass --overwrite to replace it."
            )
        shutil.rmtree(target_dir)
    target_dir.mkdir(parents=True)

    # Step 1: accepted results without rejected years, plus monthly_loads.csv
    out_results_dir = target_dir / "results"
    monthly, kept_by_solute = copy_results(
        results_dir, out_results_dir, show_progress=show_progress
    )
    monthly_loads = (
        pd.concat(monthly, ignore_index=True)
        if monthly
        else pd.DataFrame(columns=MONTHLY_COLUMNS)
    )
    monthly_loads_path = out_results_dir / "monthly_loads.csv"
    monthly_loads.to_csv(monthly_loads_path, index=False)
    print(f"Wrote {len(monthly_loads):,} monthly loads to '{monthly_loads_path}'")

    # Step 2: observations.csv
    observations, dois = build_observations(project_dir, show_progress=show_progress)
    observations.to_csv(target_dir / "observations.csv", index=False)
    print(f"Wrote {len(observations):,} observations to '{target_dir / 'observations.csv'}'")

    # Step 3: sources.csv
    sources = build_sources(project_dir, dois)
    sources.to_csv(target_dir / "sources.csv", index=False)
    print(f"Wrote {len(sources):,} sources to '{target_dir / 'sources.csv'}'")

    # Step 4: locations.csv
    locations = build_locations(
        project_dir,
        colocation_map_path=colocation_map_path,
        hydat_path=hydat_path,
    )
    locations.to_csv(target_dir / "locations.csv", index=False)
    print(f"Wrote {len(locations):,} locations to '{target_dir / 'locations.csv'}'")

    # Step 5: post-build integrity verification
    report = IntegrityReport()
    if verify:
        report = verify_publication(
            observations=observations,
            sources=sources,
            locations=locations,
            kept_by_solute=kept_by_solute,
            contributing_dois=dois,
            hydat_path=hydat_path,
        )
        print("\nPublication integrity check:")
        for warn in report.warnings:
            print(f"  [WARN]  {warn}")
        for err in report.errors:
            print(f"  [ERROR] {err}")
        if report.ok:
            print("  [OK]    All integrity checks passed.")
        elif not warn_only:
            raise ValueError(
                f"Publication integrity check failed with {len(report.errors)} error(s)."
            )

    return report


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Prepare WRTDS results and merged observations for publication."
    )
    parser.add_argument(
        "project_dir",
        type=Path,
        help="Run directory with results/, merged/, gis/, and raw_compiled/ or raw/.",
    )
    parser.add_argument(
        "-o",
        "--output",
        type=Path,
        default=None,
        help=f"Output folder (default: <project_dir>/{PUBLICATION_DIR}).",
    )
    parser.add_argument(
        "--colocation-map",
        type=Path,
        default=None,
        help="Co-location map JSON (default: <project_dir>/gis/colocation-map_final.json).",
    )
    parser.add_argument(
        "-q",
        "--hydat",
        type=Path,
        default=PATH_HYDAT_STATIONS,
        help="HYDAT Q stations GeoJSON (falls back to gis/colocated-stations_wq-q.geojson).",
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Replace the output folder if it already exists.",
    )
    parser.add_argument(
        "--skip-verify",
        action="store_true",
        help="Skip post-build integrity checks.",
    )
    parser.add_argument(
        "--warn-only",
        action="store_true",
        help="Report integrity errors as warnings without exiting non-zero.",
    )
    return parser


def main() -> None:
    parser = build_parser()
    args = parser.parse_args()
    try:
        build_publication(
            args.project_dir,
            out_dir=args.output,
            colocation_map_path=args.colocation_map,
            hydat_path=args.hydat,
            overwrite=args.overwrite,
            verify=not args.skip_verify,
            warn_only=args.warn_only,
        )
    except Exception as err:
        print(f"Error: {err}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
