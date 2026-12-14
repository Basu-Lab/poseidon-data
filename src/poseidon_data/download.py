"""
Download raw water-quality data from the DataStream API.

Incremental sync is state-based: each pull writes a ``manifest.json`` in
``data/<YYYY-MM-DD>/raw/`` recording downloaded DOIs, versions, publication
timestamps, row counts, and failure status. On subsequent runs, live metadata
from DataStream is diffed against prior pulls (manifests or legacy metadata
CSVs) so only new, updated, or previously incomplete DOIs are downloaded.

Raw downloads are intentionally unfiltered (all water-body types and years);
``River/Stream`` and ``1980-2025`` filtering are applied in Step 2 (``filter.py``).

To obtain an API key, complete the DataStream request form and set
``API_KEY=your_api_key_here`` in ``.env`` at the repository root.

Metadata:
    Original author: Meghan McLeod (DataStream; Jan. 18, 2024)
    Last update: Juliane Mai (Oct. 2, 2025)
    Maintainer: Manuel Álvarez Chaves (since May 22, 2026)

Usage
-----
    uv run 1-download [--full-pull] [--resume] [--since YYYY-MM-DD]
        [--variables nitrate ...] [--data-dir data] [--run-date YYYY-MM-DD]
"""

import argparse
import gc
import hashlib
import os
import re
import sys
import time
from collections.abc import Callable, Iterable
from dataclasses import dataclass, field
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import pandas as pd
from datastream_py import locations, metadata, observations, set_api_key
from dotenv import load_dotenv
from requests.exceptions import RequestException, Timeout
from tqdm import tqdm
from tqdm.contrib.logging import logging_redirect_tqdm

from poseidon_data.utils.config import YEAR_END, YEAR_START
from poseidon_data.utils.logger import ReportLogger
from poseidon_data.utils.pulls import (
    DATE_DIR_RE,
    MANIFEST_SCHEMA_VERSION,
    discover_raw_pulls,
    find_pull_file,
    load_manifest,
    save_manifest_atomic,
)
from poseidon_data.utils.variables import (
    DOWNLOAD_VARIABLES,
    STEM_TO_VARIABLE,
    VARIABLES,
    legacy_name,
)

load_dotenv()

LOCATION_PAGE_SIZES: tuple[int, ...] = (5000, 1000, 250)
YEAR_PAGE_SIZES: tuple[int, ...] = (1000, 250)
STAGING_CHUNK_ROWS: int = 50_000
RETRY_BACKOFF_SECONDS: float = 2.0


@dataclass
class DOIDiff:
    """Result of comparing live DataStream metadata against local pull state."""

    to_download: list[str] = field(default_factory=list)
    reasons: dict[str, str] = field(default_factory=dict)
    unchanged: list[str] = field(default_factory=list)
    retired: list[str] = field(default_factory=list)


class SchemaSafeCSVWriter:
    """Append DataFrames to a CSV while enforcing a single locked column schema."""

    def __init__(self, path: Path, logger: ReportLogger | None = None) -> None:
        self.path = path
        self.logger = logger
        self.columns: list[str] | None = None
        if self.path.is_file() and self.path.stat().st_size > 0:
            self.columns = pd.read_csv(self.path, nrows=0).columns.tolist()

    def write(self, df: pd.DataFrame) -> int:
        """Append ``df`` using the locked column order. Returns number of rows written."""
        if df.empty:
            return 0

        if self.columns is None:
            self.columns = list(df.columns)
            df.to_csv(self.path, index=False, mode="w")
            return len(df)

        extra_cols = [c for c in df.columns if c not in self.columns]
        if extra_cols and self.logger is not None:
            self.logger.warning(
                f"Dropping unexpected columns {extra_cols} when appending to {self.path.name}"
            )
        aligned = df.reindex(columns=self.columns)
        aligned.to_csv(self.path, index=False, mode="a", header=False)
        return len(aligned)

    def append_csv(self, source_csv: Path, *, chunksize: int = STAGING_CHUNK_ROWS) -> int:
        """Stream rows from ``source_csv`` into ``self.path`` with schema alignment."""
        if not source_csv.is_file() or source_csv.stat().st_size == 0:
            return 0
        total = 0
        for chunk in pd.read_csv(source_csv, chunksize=chunksize, low_memory=False):
            total += self.write(chunk)
        return total


def _clean_str(value: Any) -> str | None:
    if value is None or (isinstance(value, float) and pd.isna(value)):
        return None
    if pd.isna(value):
        return None
    text = str(value).strip()
    return text if text else None


def _parse_utc_timestamp(value: str | None) -> pd.Timestamp | None:
    if not value:
        return None
    try:
        ts = pd.Timestamp(value)
        if pd.isna(ts):
            return None
        return ts.tz_localize("UTC") if ts.tzinfo is None else ts.tz_convert("UTC")
    except (ValueError, TypeError):
        return None


def _format_location_filter(loc_id: Any) -> str:
    text = str(loc_id).strip()
    if re.fullmatch(r"\d+", text):
        return f"LocationId eq {text}"
    return f"LocationId eq '{text}'"


def _safe_doi_filename(doi: str) -> str:
    digest = hashlib.sha256(doi.encode("utf-8")).hexdigest()[:16]
    return f"{digest}.csv"


def load_local_doi_state(
    data_dir: Path,
    stem: str,
    legacy_stem: str,
    *,
    before_date: str | None = None,
) -> tuple[dict[str, dict[str, Any]], list[str]]:
    """Build the latest known local state per DOI from prior ``<date>/raw`` pulls.

    Reads ``manifest.json`` when present, falling back to ``metadata_<stem>.csv``
    and finally ``locations_<stem>.csv`` for legacy pulls.
    """
    state: dict[str, dict[str, Any]] = {}
    used_pulls: list[str] = []

    for raw_dir in discover_raw_pulls(data_dir, require_content=True):
        pull_date = raw_dir.parent.name
        if before_date is not None and pull_date >= before_date:
            continue

        manifest = load_manifest(raw_dir)
        if manifest and stem in manifest.get("variables", {}):
            var_entry = manifest["variables"][stem]
            dois_map = var_entry.get("dois", {})
            if dois_map or var_entry.get("status") == "complete":
                used_pulls.append(pull_date)
            for doi, info in dois_map.items():
                state[str(doi)] = {
                    "version": _clean_str(info.get("version")),
                    "published_timestamp": _clean_str(info.get("published_timestamp")),
                    "status": info.get("status", "ok"),
                    "pull_date": pull_date,
                }
            continue

        meta_file = find_pull_file(raw_dir, "metadata", stem, legacy_stem)
        if meta_file is not None:
            df_meta = pd.read_csv(meta_file, low_memory=False)
            if "DOI" in df_meta.columns:
                used_pulls.append(pull_date)
                has_ver = "Version" in df_meta.columns
                has_pub = "PublishedTimestamp" in df_meta.columns
                for _, row in df_meta.iterrows():
                    doi = _clean_str(row["DOI"])
                    if doi is None:
                        continue
                    state[doi] = {
                        "version": _clean_str(row["Version"]) if has_ver else None,
                        "published_timestamp": (
                            _clean_str(row["PublishedTimestamp"]) if has_pub else None
                        ),
                        "status": "ok",
                        "pull_date": pull_date,
                    }
            continue

        loc_file = find_pull_file(raw_dir, "locations", stem, legacy_stem)
        if loc_file is not None:
            header = pd.read_csv(loc_file, nrows=0).columns
            if "DOI" in header:
                df_loc = pd.read_csv(loc_file, usecols=["DOI"], low_memory=False)
                used_pulls.append(pull_date)
                for doi_raw in df_loc["DOI"].dropna().unique():
                    doi = _clean_str(doi_raw)
                    if doi is not None:
                        state.setdefault(
                            doi,
                            {
                                "version": None,
                                "published_timestamp": None,
                                "status": "ok",
                                "pull_date": pull_date,
                            },
                        )

    return state, used_pulls


def _is_doi_updated(
    live_version: str | None,
    live_published: str | None,
    local_entry: dict[str, Any],
) -> bool:
    local_version = _clean_str(local_entry.get("version"))
    if live_version != local_version:
        return True

    local_published = _clean_str(local_entry.get("published_timestamp"))
    if live_published is None:
        return False
    if local_published is None:
        return True

    live_ts = _parse_utc_timestamp(live_published)
    local_ts = _parse_utc_timestamp(local_published)
    if live_ts is not None and local_ts is not None:
        return live_ts > local_ts
    return live_published != local_published


def select_dois_to_download(
    df_live_meta: pd.DataFrame,
    local_state: dict[str, dict[str, Any]],
    *,
    full_pull: bool = False,
    since_date: str | None = None,
    completed_in_run: set[str] | None = None,
) -> DOIDiff:
    """Compare live metadata against local state to decide which DOIs to fetch."""
    diff = DOIDiff()
    completed = completed_in_run or set()

    if df_live_meta.empty or "DOI" not in df_live_meta.columns:
        diff.retired = sorted(local_state.keys())
        return diff

    # Deduplicate live metadata by DOI while preserving order
    df_meta = df_live_meta.dropna(subset=["DOI"]).drop_duplicates(subset=["DOI"], keep="last")
    live_dois: set[str] = set()
    since_ts = _parse_utc_timestamp(since_date) if since_date else None

    has_ver = "Version" in df_meta.columns
    has_pub = "PublishedTimestamp" in df_meta.columns
    has_create = "CreateTimestamp" in df_meta.columns

    for _, row in df_meta.iterrows():
        doi = _clean_str(row["DOI"])
        if doi is None:
            continue
        live_dois.add(doi)

        if doi in completed:
            diff.unchanged.append(doi)
            continue

        if full_pull:
            diff.to_download.append(doi)
            diff.reasons[doi] = "full"
            continue

        live_ver = _clean_str(row["Version"]) if has_ver else None
        live_pub = _clean_str(row["PublishedTimestamp"]) if has_pub else None
        live_create = _clean_str(row["CreateTimestamp"]) if has_create else None

        if since_ts is not None:
            pub_ts = _parse_utc_timestamp(live_pub)
            create_ts = _parse_utc_timestamp(live_create)
            if (
                (pub_ts is not None and pub_ts >= since_ts)
                or (create_ts is not None and create_ts >= since_ts)
                or (pub_ts is None and create_ts is None)
            ):
                diff.to_download.append(doi)
                diff.reasons[doi] = "since"
            else:
                diff.unchanged.append(doi)
            continue

        local_entry = local_state.get(doi)
        if local_entry is None:
            diff.to_download.append(doi)
            diff.reasons[doi] = "new"
        elif local_entry.get("status") != "ok":
            diff.to_download.append(doi)
            diff.reasons[doi] = "retry"
        elif _is_doi_updated(live_ver, live_pub, local_entry):
            diff.to_download.append(doi)
            diff.reasons[doi] = "updated"
        else:
            diff.unchanged.append(doi)

    diff.retired = sorted(doi for doi in local_state if doi not in live_dois)
    return diff


def _fetch_with_page_sizes(
    fetch_obs: Callable[[dict[str, Any]], Iterable[dict[str, Any]]],
    odata_filter: str,
    page_sizes: tuple[int, ...],
    *,
    retry_backoff: float = RETRY_BACKOFF_SECONDS,
) -> tuple[list[dict[str, Any]] | None, Exception | None]:
    """Fetch all records for ``odata_filter``, stepping down ``$top`` on 413/Timeout."""
    last_error: Exception | None = None
    for attempt, top in enumerate(page_sizes):
        if attempt > 0 and retry_backoff > 0:
            time.sleep(retry_backoff * (2 ** (attempt - 1)))
        try:
            records = list(fetch_obs({"$top": top, "$filter": odata_filter}))
            return records, None
        except (Timeout, RequestException) as err:
            last_error = err
    return None, last_error


def download_doi_observations(
    *,
    variable: str,
    doi: str,
    location_ids: list[Any],
    staging_path: Path,
    start_year: int,
    end_year: int,
    logger: ReportLogger,
    fetch_obs: Callable[[dict[str, Any]], Iterable[dict[str, Any]]] = observations,
    retry_backoff: float = RETRY_BACKOFF_SECONDS,
) -> tuple[int, list[dict[str, Any]]]:
    """Download all observations for a single DOI into ``staging_path``.

    Iterates directly over known ``location_ids`` (avoiding wasted full-DOI work
    when a single large location triggers 413), stepping down ``$top`` first and
    falling back to year-by-year ``ActivityStartYear`` chunking if needed.

    Returns ``(num_rows_written, failed_chunks)``.
    """
    if staging_path.exists():
        staging_path.unlink()
    staging_path.parent.mkdir(parents=True, exist_ok=True)

    writer = SchemaSafeCSVWriter(staging_path, logger=logger)
    total_rows = 0
    failed_chunks: list[dict[str, Any]] = []

    if not location_ids:
        doi_filt = f"CharacteristicName eq '{variable}' and DOI eq '{doi}'"
        records, err = _fetch_with_page_sizes(
            fetch_obs, doi_filt, LOCATION_PAGE_SIZES, retry_backoff=retry_backoff
        )
        if err is not None:
            logger.error(f"Failed DOI-level fallback for DOI '{doi}': {err}")
            failed_chunks.append({"location_id": None, "year": None, "error": str(err)})
        elif records:
            total_rows += writer.write(pd.DataFrame(records))
        return total_rows, failed_chunks

    for loc_id in location_ids:
        loc_filt = (
            f"{_format_location_filter(loc_id)} and "
            f"CharacteristicName eq '{variable}' and "
            f"DOI eq '{doi}'"
        )
        records, err = _fetch_with_page_sizes(
            fetch_obs, loc_filt, LOCATION_PAGE_SIZES, retry_backoff=retry_backoff
        )
        if err is None:
            if records:
                total_rows += writer.write(pd.DataFrame(records))
            continue

        # Fallback: year-by-year chunking via ActivityStartYear
        logger.warning(
            f"Location '{loc_id}' in DOI '{doi}' failed across page sizes "
            f"{LOCATION_PAGE_SIZES} ({err}). Falling back to year-by-year "
            f"({start_year}-{end_year})..."
        )
        for year in range(start_year, end_year + 1):
            year_filt = f"{loc_filt} and ActivityStartYear eq {year}"
            year_records, year_err = _fetch_with_page_sizes(
                fetch_obs, year_filt, YEAR_PAGE_SIZES, retry_backoff=retry_backoff
            )
            if year_err is not None:
                logger.error(
                    f"Unrecoverable failure for DOI '{doi}', Location '{loc_id}', "
                    f"Year {year}: {year_err}"
                )
                failed_chunks.append(
                    {"location_id": str(loc_id), "year": year, "error": str(year_err)}
                )
                continue
            if year_records:
                total_rows += writer.write(pd.DataFrame(year_records))

    return total_rows, failed_chunks


def _drop_dois_from_csv(path: Path, dois_to_drop: set[str]) -> int:
    """Remove rows belonging to ``dois_to_drop`` from ``path`` atomically."""
    if not dois_to_drop or not path.is_file() or path.stat().st_size == 0:
        return 0
    tmp = path.with_suffix(".csv.tmp")
    removed = 0
    wrote_header = False
    for chunk in pd.read_csv(path, chunksize=STAGING_CHUNK_ROWS, low_memory=False):
        if "DOI" in chunk.columns:
            mask = ~chunk["DOI"].astype(str).isin(dois_to_drop)
            removed += int((~mask).sum())
            chunk = chunk.loc[mask]
        if not chunk.empty or not wrote_header:
            chunk.to_csv(
                tmp,
                index=False,
                mode="a" if wrote_header else "w",
                header=not wrote_header,
            )
            wrote_header = True
    if tmp.is_file():
        os.replace(tmp, path)
    return removed


def _merge_and_save_csv(
    path: Path,
    df_new: pd.DataFrame,
    *,
    dedup_col: str,
    resume: bool,
) -> int:
    """Save metadata or locations CSV, merging with prior rows on ``--resume``."""
    if resume and path.is_file() and path.stat().st_size > 0:
        df_existing = pd.read_csv(path, low_memory=False)
        if not df_existing.empty:
            df_out = pd.concat([df_existing, df_new], ignore_index=True)
            if dedup_col in df_out.columns:
                df_out = df_out.drop_duplicates(subset=[dedup_col], keep="last")
        else:
            df_out = df_new
    else:
        df_out = df_new

    tmp = path.with_suffix(".csv.tmp")
    df_out.to_csv(tmp, index=False)
    os.replace(tmp, path)
    return len(df_out)


def resolve_variables(requested: list[str] | None) -> list[str]:
    """Resolve CLI variable arguments (full names or kebab stems) to CharacteristicNames."""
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


def run_download(
    *,
    data_dir: Path,
    run_date: str,
    variables: list[str],
    full_pull: bool = False,
    resume: bool = False,
    since_date: str | None = None,
    start_year: int = YEAR_START,
    end_year: int = YEAR_END,
    fetch_metadata: Callable[[dict[str, Any]], Iterable[dict[str, Any]]] = metadata,
    fetch_locations: Callable[[dict[str, Any]], Iterable[dict[str, Any]]] = locations,
    fetch_observations: Callable[[dict[str, Any]], Iterable[dict[str, Any]]] = observations,
    retry_backoff: float = RETRY_BACKOFF_SECONDS,
    show_progress: bool = True,
) -> dict[str, Any]:
    """Execute a full, incremental, or resumed DataStream download."""
    path_output = data_dir / run_date / "raw"
    path_output.mkdir(parents=True, exist_ok=True)
    staging_root = path_output / ".staging"

    existing_manifest = load_manifest(path_output) if resume else None
    mode = "full" if full_pull else ("since" if since_date else "incremental")

    if existing_manifest is not None:
        manifest = existing_manifest
        manifest.setdefault("variables", {})
    else:
        manifest = {
            "schema_version": MANIFEST_SCHEMA_VERSION,
            "run_date": run_date,
            "mode": mode,
            "since_date": since_date,
            "base_pulls": [],
            "start_year": start_year,
            "end_year": end_year,
            "variables": {},
        }

    with ReportLogger(output_dir=path_output) as logger:
        logger.info("Initializing DataStream API download pipeline...")
        logger.info(
            f"Run date: {run_date} | Mode: {mode.upper()} | Resume: {resume} | "
            f"Year fallback range: {start_year}-{end_year}"
        )

        all_base_pulls: set[str] = set(manifest.get("base_pulls", []))

        for variable in variables:
            stem = VARIABLES[variable]
            leg_stem = legacy_name(variable)
            logger.info("-" * 60)
            logger.info(f"Working on variable: {variable} ({stem})")

            local_state: dict[str, dict[str, Any]] = {}
            if not full_pull and since_date is None:
                local_state, used_pulls = load_local_doi_state(
                    data_dir, stem, leg_stem, before_date=run_date
                )
                all_base_pulls.update(used_pulls)
                logger.info(
                    f"Loaded local state for {len(local_state)} DOI(s) "
                    f"from {len(used_pulls)} prior pull(s)."
                )

            manifest["base_pulls"] = sorted(all_base_pulls)

            # Previously completed DOIs in this same run (for --resume)
            var_manifest = manifest["variables"].setdefault(
                stem,
                {
                    "variable": variable,
                    "status": "incomplete",
                    "retired_dois": [],
                    "dois": {},
                },
            )
            completed_in_run = {
                doi
                for doi, info in var_manifest.get("dois", {}).items()
                if info.get("status") == "ok"
            }

            base_filt = f"CharacteristicName eq '{variable}'"

            # 1. Fetch live metadata
            tick = time.time()
            df_live_meta = pd.DataFrame(fetch_metadata({"$top": 5000, "$filter": base_filt}))
            logger.info(
                f"Retrieved {len(df_live_meta)} live metadata record(s) "
                f"in {time.time() - tick:.2f}s"
            )

            diff = select_dois_to_download(
                df_live_meta,
                local_state,
                full_pull=full_pull,
                since_date=since_date,
                completed_in_run=completed_in_run if resume else None,
            )

            var_manifest["retired_dois"] = diff.retired
            if diff.retired:
                logger.info(
                    f"Detected {len(diff.retired)} retired DOI(s) no longer in live DataStream."
                )

            reason_counts: dict[str, int] = {}
            for r in diff.reasons.values():
                reason_counts[r] = reason_counts.get(r, 0) + 1
            logger.info(
                f"DOI diff: {len(diff.to_download)} to download {reason_counts}, "
                f"{len(diff.unchanged)} unchanged, {len(diff.retired)} retired."
            )

            if not diff.to_download:
                var_manifest["status"] = "complete"
                save_manifest_atomic(path_output, manifest)
                logger.info(f"Variable '{variable}' is up to date. Skipping observation pull.")
                continue

            target_doi_set = set(diff.to_download)
            df_meta_target = (
                df_live_meta[df_live_meta["DOI"].isin(target_doi_set)]
                .drop_duplicates(subset=["DOI"], keep="last")
                .copy()
            )
            meta_by_doi = {
                _clean_str(row["DOI"]): {
                    "version": _clean_str(row["Version"]) if "Version" in df_meta_target else None,
                    "published_timestamp": (
                        _clean_str(row["PublishedTimestamp"])
                        if "PublishedTimestamp" in df_meta_target
                        else None
                    ),
                }
                for _, row in df_meta_target.iterrows()
                if _clean_str(row["DOI"]) is not None
            }

            path_metadata = path_output / f"metadata_{stem}.csv"
            n_meta = _merge_and_save_csv(
                path_metadata, df_meta_target, dedup_col="DOI", resume=resume
            )
            logger.info(f"Wrote {n_meta} metadata record(s) to {path_metadata.name}")

            # 2. Fetch live locations and filter to target DOIs
            tick = time.time()
            df_live_locs = pd.DataFrame(fetch_locations({"$top": 5000, "$filter": base_filt}))
            logger.info(
                f"Retrieved {len(df_live_locs)} live location record(s) "
                f"in {time.time() - tick:.2f}s"
            )
            if not df_live_locs.empty and "DOI" in df_live_locs.columns:
                df_locs_target = df_live_locs[df_live_locs["DOI"].isin(target_doi_set)].copy()
            else:
                df_locs_target = df_live_locs.copy()

            path_locations = path_output / f"locations_{stem}.csv"
            n_locs = _merge_and_save_csv(
                path_locations, df_locs_target, dedup_col="Id", resume=resume
            )
            logger.info(f"Wrote {n_locs} location record(s) to {path_locations.name}")

            # Group location IDs by DOI for fast lookup
            locs_by_doi: dict[str, list[Any]] = {}
            if not df_locs_target.empty and {"DOI", "Id"} <= set(df_locs_target.columns):
                for doi_key, group in df_locs_target.groupby("DOI", sort=False):
                    clean_doi = _clean_str(doi_key)
                    if clean_doi is not None:
                        locs_by_doi[clean_doi] = group["Id"].dropna().unique().tolist()

            del df_live_meta, df_live_locs, df_meta_target, df_locs_target
            gc.collect()

            # 3. Download observations per DOI via per-DOI staging CSV
            path_observations = path_output / f"observations_{stem}.csv"
            if not resume and path_observations.is_file():
                path_observations.unlink()
                logger.info(
                    f"Removed existing '{path_observations.name}' for fresh (non-resume) run."
                )
            elif resume:
                partial_retries = {
                    doi
                    for doi in diff.to_download
                    if var_manifest["dois"].get(doi, {}).get("num_obs", 0) > 0
                }
                if partial_retries:
                    n_removed = _drop_dois_from_csv(path_observations, partial_retries)
                    logger.info(
                        f"Cleared {n_removed:,} partial row(s) for {len(partial_retries)} "
                        f"retried DOI(s) before resuming."
                    )
            obs_writer = SchemaSafeCSVWriter(path_observations, logger=logger)
            var_staging_dir = staging_root / stem

            obs_tick = time.time()
            total_records_downloaded = 0
            any_incomplete = False

            with (
                logging_redirect_tqdm(),
                tqdm(
                    diff.to_download,
                    desc=f"Pulling {stem}",
                    total=len(diff.to_download),
                    ascii=True,
                    disable=not show_progress,
                ) as pbar,
            ):
                for doi in pbar:
                    pbar.set_postfix(doi=doi[:16], total_rec=total_records_downloaded)
                    doi_staging = var_staging_dir / _safe_doi_filename(doi)
                    loc_ids = locs_by_doi.get(doi, [])

                    num_obs, failed_chunks = download_doi_observations(
                        variable=variable,
                        doi=doi,
                        location_ids=loc_ids,
                        staging_path=doi_staging,
                        start_year=start_year,
                        end_year=end_year,
                        logger=logger,
                        fetch_obs=fetch_observations,
                        retry_backoff=retry_backoff,
                    )

                    if num_obs > 0:
                        written = obs_writer.append_csv(doi_staging)
                        total_records_downloaded += written
                    if doi_staging.exists():
                        doi_staging.unlink()

                    if not failed_chunks:
                        doi_status = "ok"
                    elif num_obs > 0:
                        doi_status = "partial"
                        any_incomplete = True
                    else:
                        doi_status = "failed"
                        any_incomplete = True

                    doi_meta = meta_by_doi.get(doi, {})
                    var_manifest["dois"][doi] = {
                        "version": doi_meta.get("version"),
                        "published_timestamp": doi_meta.get("published_timestamp"),
                        "num_obs": num_obs,
                        "status": doi_status,
                        "failed_locations": failed_chunks,
                    }
                    save_manifest_atomic(path_output, manifest)

            if var_staging_dir.is_dir() and not any(var_staging_dir.iterdir()):
                var_staging_dir.rmdir()

            # Mark variable complete only if every DOI in manifest is ok
            all_ok = not any_incomplete and all(
                info.get("status") == "ok" for info in var_manifest["dois"].values()
            )
            var_manifest["status"] = "complete" if all_ok else "incomplete"
            save_manifest_atomic(path_output, manifest)

            elapsed = time.time() - obs_tick
            h, rem = divmod(elapsed, 3600)
            m, s = divmod(rem, 60)
            logger.info(
                f"Finished '{variable}': {total_records_downloaded:,} rows written in "
                f"{int(h)}h {int(m)}m {s:.2f}s (status={var_manifest['status']})."
            )

        if staging_root.is_dir() and not any(staging_root.iterdir()):
            staging_root.rmdir()

    return manifest


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Download raw water-quality data from the DataStream API."
    )
    parser.add_argument(
        "--data-dir",
        type=Path,
        default=Path("data"),
        help="Root directory holding <YYYY-MM-DD>/raw pull folders (default: data).",
    )
    parser.add_argument(
        "--run-date",
        type=str,
        default=datetime.now(UTC).strftime("%Y-%m-%d"),
        help="Date label (YYYY-MM-DD) for the output pull directory (default: today UTC).",
    )
    parser.add_argument(
        "--full-pull",
        action="store_true",
        help="Ignore local pull history and download every live DOI.",
    )
    parser.add_argument(
        "--resume",
        action="store_true",
        help="Resume an interrupted pull in <data-dir>/<run-date>/raw.",
    )
    parser.add_argument(
        "--since",
        type=str,
        default=None,
        help="Override state diffing and download DOIs published/created on or after YYYY-MM-DD.",
    )
    parser.add_argument(
        "--variables",
        nargs="+",
        default=None,
        help="Optional subset of variables (CharacteristicName or kebab-case stem).",
    )
    parser.add_argument(
        "--start-year",
        type=int,
        default=YEAR_START,
        help=f"First year for year-by-year 413 fallback (default: {YEAR_START}).",
    )
    parser.add_argument(
        "--end-year",
        type=int,
        default=YEAR_END,
        help=f"Last year for year-by-year 413 fallback (default: {YEAR_END}).",
    )
    return parser


def main() -> None:
    parser = build_parser()
    args = parser.parse_args()

    if not DATE_DIR_RE.match(args.run_date):
        print(f"Error: --run-date must match YYYY-MM-DD, got {args.run_date!r}", file=sys.stderr)
        sys.exit(1)

    if args.since is not None and _parse_utc_timestamp(args.since) is None:
        print(f"Error: --since is not a valid date: {args.since!r}", file=sys.stderr)
        sys.exit(1)

    if args.full_pull and args.since is not None:
        print("Error: --full-pull and --since are mutually exclusive.", file=sys.stderr)
        sys.exit(1)

    try:
        variables = resolve_variables(args.variables)
    except ValueError as err:
        print(f"Error: {err}", file=sys.stderr)
        sys.exit(1)

    api_key = os.getenv("API_KEY")
    if not api_key or not api_key.strip():
        print(
            "Error: API_KEY not found. Set API_KEY in .env at the repository root.",
            file=sys.stderr,
        )
        sys.exit(1)

    set_api_key(api_key.strip())
    run_download(
        data_dir=args.data_dir,
        run_date=args.run_date,
        variables=variables,
        full_pull=args.full_pull,
        resume=args.resume,
        since_date=args.since,
        start_year=args.start_year,
        end_year=args.end_year,
    )


if __name__ == "__main__":
    main()
