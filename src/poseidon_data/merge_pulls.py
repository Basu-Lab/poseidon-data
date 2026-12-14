"""
Consolidate raw DataStream pulls into a single DOI-deduplicated dataset.

Crawls all ``<YYYY-MM-DD>/raw`` pull folders under ``data_dir`` and consolidates
observations, locations, and metadata into
``<data_dir>/consolidated/<run_date>/raw_compiled/``.

When DataStream publishes a new version of a dataset (DOI), it assigns brand-new
observation ``Id`` values to historical samples. Consolidating by ``Id`` across
pulls would keep both versions as duplicates. Instead, this script performs
**DOI-level replacement**: for each ``(variable, DOI)``, it selects the newest
pull that successfully downloaded that DOI and takes all rows for that DOI
strictly from that pull (deduplicating by ``Id`` only within the winning pull).

Older DOIs that no longer appear in live DataStream ("retired DOIs") are retained
by default and reported in the consolidation summary.

Metadata:
    Maintainer: Manuel Álvarez Chaves

Usage
-----
    uv run python -m poseidon_data.merge_pulls <path_to_data_dir> [--run-date YYYY-MM-DD]

Example
-------
    uv run python -m poseidon_data.merge_pulls data/ --run-date 2026-12-14
"""

import argparse
import os
import sys
from dataclasses import dataclass, field
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import pandas as pd

from poseidon_data.utils.logger import ReportLogger
from poseidon_data.utils.pulls import (
    DATE_DIR_RE,
    discover_raw_pulls,
    find_pull_file,
    load_manifest,
)
from poseidon_data.utils.variables import (
    DOWNLOAD_VARIABLES,
    STEM_TO_VARIABLE,
    VARIABLES,
    legacy_name,
)


@dataclass
class TableConsolidationStats:
    """Summary of DOI-level consolidation for a single table (obs/locs/meta)."""

    total_rows: int = 0
    counts_by_date: dict[str, int] = field(default_factory=dict)
    winning_pull: dict[str, str] = field(default_factory=dict)
    pulls_by_doi: dict[str, list[str]] = field(default_factory=dict)
    partial_fallbacks: list[str] = field(default_factory=list)
    skipped_failed: list[tuple[str, str]] = field(default_factory=list)


def _get_doi_status(
    manifest: dict[str, Any] | None,
    stem: str,
    doi: str,
) -> str:
    """Return manifest status ('ok', 'partial', 'failed') for ``doi``, defaulting to 'ok'."""
    if not manifest:
        return "ok"
    var_entry = manifest.get("variables", {}).get(stem)
    if not var_entry:
        return "ok"
    doi_entry = var_entry.get("dois", {}).get(doi)
    if not doi_entry:
        return "ok"
    return str(doi_entry.get("status", "ok"))


def _scan_file_dois(csv_path: Path) -> tuple[set[str], bool]:
    """Read only the ``DOI`` column of ``csv_path`` to discover present DOIs."""
    header = pd.read_csv(csv_path, nrows=0).columns
    if "DOI" not in header:
        return set(), True
    df_doi = pd.read_csv(csv_path, usecols=["DOI"], low_memory=False)
    series = df_doi["DOI"].astype("string").str.strip()
    has_null = bool(series.isna().any() or (series == "").any())
    dois = {str(v) for v in series.dropna().unique() if str(v)}
    return dois, has_null


def _consolidate_table(
    *,
    raw_dirs: list[Path],
    manifests: dict[str, dict[str, Any] | None],
    kind: str,
    stem: str,
    legacy_stem: str,
    id_col: str,
    output_path: Path,
    logger: ReportLogger,
    dedup_across_pulls_by_id: bool = False,
) -> TableConsolidationStats:
    """Consolidate one table (observations, locations, or metadata) by DOI replacement."""
    stats = TableConsolidationStats()

    # Pass 1: lightweight scan of DOIs present in each pull (oldest -> newest)
    pull_files: dict[str, Path] = {}
    pull_has_null_doi: dict[str, bool] = {}
    candidates_ok: dict[str, list[str]] = {}
    candidates_partial: dict[str, list[str]] = {}

    for raw_dir in raw_dirs:
        pull_date = raw_dir.parent.name
        csv_path = find_pull_file(raw_dir, kind, stem, legacy_stem)
        if csv_path is None or csv_path.stat().st_size == 0:
            continue

        dois, has_null = _scan_file_dois(csv_path)
        pull_files[pull_date] = csv_path
        pull_has_null_doi[pull_date] = has_null

        manifest = manifests.get(pull_date)
        for doi in dois:
            status = _get_doi_status(manifest, stem, doi)
            if status == "failed":
                stats.skipped_failed.append((pull_date, doi))
                continue
            stats.pulls_by_doi.setdefault(doi, []).append(pull_date)
            if status == "partial":
                candidates_partial.setdefault(doi, []).append(pull_date)
            else:
                candidates_ok.setdefault(doi, []).append(pull_date)

    if not pull_files:
        return stats

    # Select winning pull per DOI: newest 'ok' pull, falling back to newest 'partial'
    all_dois = set(candidates_ok) | set(candidates_partial)
    dois_for_pull: dict[str, set[str]] = {}
    for doi in sorted(all_dois):
        if doi in candidates_ok:
            winner = candidates_ok[doi][-1]
        else:
            winner = candidates_partial[doi][-1]
            stats.partial_fallbacks.append(doi)
            logger.warning(
                f"  [{kind}] DOI '{doi}' has no complete ('ok') pull; "
                f"using partial pull from {winner}."
            )
        stats.winning_pull[doi] = winner
        dois_for_pull.setdefault(winner, set()).add(doi)

    if stats.skipped_failed:
        logger.warning(
            f"  [{kind}] Ignored {len(stats.skipped_failed)} failed DOI entry/entries "
            f"from incomplete pulls."
        )

    # Pass 2: load only winning DOIs from each pull (newest -> oldest) to minimize RAM
    kept_frames: list[pd.DataFrame] = []
    for raw_dir in reversed(raw_dirs):
        pull_date = raw_dir.parent.name
        csv_path = pull_files.get(pull_date)
        if csv_path is None:
            continue

        keep_dois = dois_for_pull.get(pull_date, set())
        has_null = pull_has_null_doi.get(pull_date, False)
        if not keep_dois and not has_null:
            continue

        df = pd.read_csv(csv_path, low_memory=False)
        if df.empty:
            continue

        if "DOI" in df.columns:
            doi_series = df["DOI"].astype("string").str.strip()
            mask = doi_series.isin(keep_dois)
            if has_null:
                mask = mask | doi_series.isna() | (doi_series == "")
            df = df.loc[mask].copy()
        else:
            df = df.copy()

        if df.empty:
            continue

        # Deduplicate within the winning pull itself
        if id_col in df.columns:
            df = df.drop_duplicates(subset=[id_col], keep="first")

        df["DownloadDate"] = pull_date
        kept_frames.append(df)

    if not kept_frames:
        return stats

    df_out = pd.concat(kept_frames, ignore_index=True)

    # Cross-pull dedup where appropriate:
    # - locations & metadata: ensure unique Id/DOI globally (frames are newest-first)
    # - observations: DOIs are disjoint across pulls; only dedup null-DOI rows across pulls
    if dedup_across_pulls_by_id and id_col in df_out.columns:
        df_out = df_out.drop_duplicates(subset=[id_col], keep="first")
    elif "DOI" in df_out.columns and id_col in df_out.columns:
        doi_series = df_out["DOI"].astype("string").str.strip()
        is_null_doi = doi_series.isna() | (doi_series == "")
        if is_null_doi.any():
            df_with_doi = df_out.loc[~is_null_doi]
            df_null_doi = df_out.loc[is_null_doi].drop_duplicates(subset=[id_col], keep="first")
            df_out = pd.concat([df_with_doi, df_null_doi], ignore_index=True)

    tmp_path = output_path.with_suffix(".csv.tmp")
    df_out.to_csv(tmp_path, index=False)
    os.replace(tmp_path, output_path)

    stats.total_rows = len(df_out)
    stats.counts_by_date = df_out["DownloadDate"].value_counts().to_dict()
    return stats


def _resolve_variables(requested: list[str] | None) -> list[str]:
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


def consolidate_historical_pulls(
    data_dir: Path,
    run_date: str,
    *,
    variables: list[str] | None = None,
    output_dir: Path | None = None,
) -> dict[str, dict[str, Any]]:
    """Consolidate all ``<YYYY-MM-DD>/raw`` pulls under ``data_dir`` into ``raw_compiled/``."""
    raw_dirs = discover_raw_pulls(data_dir, require_content=True)
    if not raw_dirs:
        raise FileNotFoundError(f"No <YYYY-MM-DD>/raw pull directories found in '{data_dir}'.")

    target_vars = _resolve_variables(variables)
    if output_dir is None:
        output_dir = data_dir / "consolidated" / run_date / "raw_compiled"
    output_dir.mkdir(parents=True, exist_ok=True)

    manifests: dict[str, dict[str, Any] | None] = {
        raw_dir.parent.name: load_manifest(raw_dir) for raw_dir in raw_dirs
    }
    latest_pull_date = raw_dirs[-1].parent.name
    latest_manifest = manifests[latest_pull_date]

    summary: dict[str, dict[str, Any]] = {}

    with ReportLogger(output_dir=output_dir) as logger:
        logger.info(f"Consolidation Report - Run Date: {run_date}")
        logger.info("=" * 65)
        logger.info(
            f"Found {len(raw_dirs)} raw pull(s) in '{data_dir}': "
            f"{', '.join(d.parent.name for d in raw_dirs)}"
        )
        logger.info(f"Output directory: {output_dir}")

        for variable in target_vars:
            stem = VARIABLES[variable]
            leg_stem = legacy_name(variable)
            logger.info("-" * 65)
            logger.info(f"Processing '{stem}' ({variable})")

            obs_stats = _consolidate_table(
                raw_dirs=raw_dirs,
                manifests=manifests,
                kind="observations",
                stem=stem,
                legacy_stem=leg_stem,
                id_col="Id",
                output_path=output_dir / f"observations_{stem}.csv",
                logger=logger,
                dedup_across_pulls_by_id=False,
            )
            loc_stats = _consolidate_table(
                raw_dirs=raw_dirs,
                manifests=manifests,
                kind="locations",
                stem=stem,
                legacy_stem=leg_stem,
                id_col="Id",
                output_path=output_dir / f"locations_{stem}.csv",
                logger=logger,
                dedup_across_pulls_by_id=True,
            )
            meta_stats = _consolidate_table(
                raw_dirs=raw_dirs,
                manifests=manifests,
                kind="metadata",
                stem=stem,
                legacy_stem=leg_stem,
                id_col="DOI",
                output_path=output_dir / f"metadata_{stem}.csv",
                logger=logger,
                dedup_across_pulls_by_id=True,
            )

            # DOI lifecycle breakdown (based on consolidated observations)
            updated_dois = sorted(
                doi for doi, pulls in obs_stats.pulls_by_doi.items() if len(pulls) > 1
            )
            carried_forward = sorted(
                doi
                for doi, winner in obs_stats.winning_pull.items()
                if winner != latest_pull_date
            )
            new_in_latest = sorted(
                doi
                for doi, pulls in obs_stats.pulls_by_doi.items()
                if pulls == [latest_pull_date] and len(raw_dirs) > 1
            )

            latest_var_manifest = (
                latest_manifest.get("variables", {}).get(stem) if latest_manifest else None
            )
            if latest_var_manifest is not None and "retired_dois" in latest_var_manifest:
                retired_set = set(latest_var_manifest["retired_dois"])
                retired_retained = sorted(doi for doi in carried_forward if doi in retired_set)
            elif latest_manifest is None or latest_manifest.get("mode") == "full":
                # Without an incremental manifest, older-only DOIs absent from the latest full pull
                retired_retained = list(carried_forward)
            else:
                retired_retained = []

            logger.info(
                f"  * Observations: {obs_stats.total_rows:,} rows across "
                f"{len(obs_stats.winning_pull):,} unique DOI(s)."
            )
            logger.info(
                f"  * DOI breakdown: {len(updated_dois)} updated (superseded older pulls), "
                f"{len(new_in_latest)} new in {latest_pull_date}, "
                f"{len(carried_forward)} carried forward from earlier pulls "
                f"({len(retired_retained)} retired DOI(s) retained)."
            )
            logger.info(f"  * Locations:    {loc_stats.total_rows:,} unique stations.")
            logger.info(f"  * Metadata:     {meta_stats.total_rows:,} unique datasets.")

            all_dates = sorted(
                set(obs_stats.counts_by_date)
                | set(loc_stats.counts_by_date)
                | set(meta_stats.counts_by_date),
                reverse=True,
            )
            if all_dates:
                logger.info(
                    f"    {'Pull Date':<12} | {'Observations':>12} | "
                    f"{'Locations':>12} | {'Metadata':>12}"
                )
                logger.info(f"    {'-' * 12}-+-{'-' * 12}-+-{'-' * 12}-+-{'-' * 12}")
                for d in all_dates:
                    o_c = f"{obs_stats.counts_by_date.get(d, 0):,}"
                    l_c = f"{loc_stats.counts_by_date.get(d, 0):,}"
                    m_c = f"{meta_stats.counts_by_date.get(d, 0):,}"
                    logger.info(f"    {d:<12} | {o_c:>12} | {l_c:>12} | {m_c:>12}")

            summary[stem] = {
                "observations": obs_stats.total_rows,
                "locations": loc_stats.total_rows,
                "metadata": meta_stats.total_rows,
                "unique_dois": len(obs_stats.winning_pull),
                "updated_dois": updated_dois,
                "new_in_latest": new_in_latest,
                "carried_forward": carried_forward,
                "retired_retained": retired_retained,
            }

        logger.info("=" * 65)
        logger.info("Consolidation complete.")

    return summary


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Consolidate raw DataStream pulls using DOI-level replacement."
    )
    parser.add_argument(
        "data_dir",
        type=Path,
        help="Path to the base data directory containing <YYYY-MM-DD>/raw folders.",
    )
    parser.add_argument(
        "--run-date",
        type=str,
        default=datetime.now(UTC).strftime("%Y-%m-%d"),
        help="Date label (YYYY-MM-DD) for the consolidated output folder (default: today UTC).",
    )
    parser.add_argument(
        "--variables",
        nargs="+",
        default=None,
        help="Optional subset of variables (CharacteristicName or kebab-case stem).",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=None,
        help="Optional output dir (default: <data_dir>/consolidated/<run_date>/raw_compiled).",
    )
    return parser


def main() -> None:
    parser = build_parser()
    args = parser.parse_args()

    if not args.data_dir.is_dir():
        print(f"Error: Directory '{args.data_dir}' does not exist.", file=sys.stderr)
        sys.exit(1)

    if not DATE_DIR_RE.match(args.run_date):
        print(f"Error: --run-date must match YYYY-MM-DD, got {args.run_date!r}", file=sys.stderr)
        sys.exit(1)

    try:
        consolidate_historical_pulls(
            args.data_dir,
            args.run_date,
            variables=args.variables,
            output_dir=args.output_dir,
        )
    except (FileNotFoundError, ValueError) as err:
        print(f"Error: {err}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
