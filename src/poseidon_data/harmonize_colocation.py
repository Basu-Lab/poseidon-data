"""
Harmonize basin-overlap and river-network co-location maps into ``colocation-map_final.json``.

Replaces the manual ``notebooks/compare_colocation.ipynb`` workflow with a reproducible
two-step CLI:

1. ``compare``: Compare ``colocation-map_basin.json`` and ``colocation-map_river.json``,
   classify agreements vs conflicts (``Mismatch``, ``Only in Basin``, ``Only in Stream``),
   write ``plots/conflicts.csv`` (safely carrying forward prior review decisions ONLY when
   the ``(Basin_Q_ID, Stream_Q_ID)`` candidate pair is unchanged), and optionally generate
   diagnostic maps in ``plots/``.

2. ``apply``: Validate ``plots/conflicts-resolved.csv`` and optional
   ``colocation-map_manual.json``, verify that every selected HYDAT Q gauge is unregulated
   (``regulated == False``), assemble sorted ``colocation-map_final.json``, and print
   conflict and per-species summary reports.

Metadata:
    Author: Manuel Álvarez Chaves

Usage
-----
    uv run python -m poseidon_data.harmonize_colocation compare <gis_dir> [--skip-plots]
    uv run python -m poseidon_data.harmonize_colocation apply <gis_dir>
"""

import argparse
import json
import os
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import geopandas as gpd
import pandas as pd
from shapely.geometry import MultiPoint
from tqdm import tqdm

from poseidon_data.build_geojson_from_map import flatten_species
from poseidon_data.utils.paths import PATH_HYDAT_STATIONS
from poseidon_data.utils.spatial import load_hydat_stations

DECISION_COL = "Decision (b/s/n)"
CONFLICT_COLUMNS = ["WQ_ID", "Basin_Q_ID", "Stream_Q_ID", "Conflict_Type", DECISION_COL]
VALID_DECISIONS = frozenset({"b", "s", "n"})
EPSG_WEB_MERCATOR = "EPSG:3857"


@dataclass
class ComparisonResult:
    """Structured result of comparing basin and river co-location maps."""

    matches: dict[str, str]
    conflicts: pd.DataFrame
    mismatches: dict[str, dict[str, str]]
    only_in_basin: dict[str, str]
    only_in_stream: dict[str, str]
    carried_forward: int = 0
    invalidated_prior: int = 0


def _norm_id(value: Any) -> str:
    if value is None or (isinstance(value, float) and pd.isna(value)) or pd.isna(value):
        return ""
    text = str(value).strip()
    return "" if text.lower() in {"nan", "none", "<na>"} else text


def _load_json_map(path: Path) -> dict[str, str]:
    with path.open("r", encoding="utf-8") as fh:
        raw = json.load(fh)
    return {str(k).strip(): str(v).strip() for k, v in raw.items()}


def compare_maps(
    basin_map: dict[str, str],
    stream_map: dict[str, str],
    *,
    prior_resolved: pd.DataFrame | None = None,
) -> ComparisonResult:
    """Classify agreements and conflicts, optionally carrying forward unchanged prior decisions."""
    all_wq = sorted(set(basin_map) | set(stream_map))

    matches: dict[str, str] = {}
    mismatches: dict[str, dict[str, str]] = {}
    only_in_basin: dict[str, str] = {}
    only_in_stream: dict[str, str] = {}
    rows: list[dict[str, str]] = []

    for wq_id in all_wq:
        b_id = basin_map.get(wq_id, "")
        s_id = stream_map.get(wq_id, "")
        if b_id and s_id and b_id == s_id:
            matches[wq_id] = b_id
            continue

        if b_id and s_id:
            ctype = "Mismatch"
            mismatches[wq_id] = {"basin_q_id": b_id, "stream_q_id": s_id}
        elif b_id:
            ctype = "Only in Basin"
            only_in_basin[wq_id] = b_id
        else:
            ctype = "Only in Stream"
            only_in_stream[wq_id] = s_id

        rows.append(
            {
                "WQ_ID": wq_id,
                "Basin_Q_ID": b_id,
                "Stream_Q_ID": s_id,
                "Conflict_Type": ctype,
                DECISION_COL: "",
            }
        )

    df_conflicts = pd.DataFrame(rows, columns=CONFLICT_COLUMNS)
    if not df_conflicts.empty:
        df_conflicts = df_conflicts.sort_values(
            by=["Conflict_Type", "WQ_ID"], kind="stable"
        ).reset_index(drop=True)

    carried = 0
    invalidated = 0
    if prior_resolved is not None and not prior_resolved.empty and not df_conflicts.empty:
        # Index prior decisions by WQ_ID along with the exact (Basin_Q_ID, Stream_Q_ID) pair
        prior_lookup: dict[str, tuple[str, str, str]] = {}
        has_pair_cols = {"Basin_Q_ID", "Stream_Q_ID"} <= set(prior_resolved.columns)
        for _, prow in prior_resolved.iterrows():
            pwq = _norm_id(prow.get("WQ_ID"))
            pdec = _norm_id(prow.get(DECISION_COL)).lower()
            if not pwq or pdec not in VALID_DECISIONS:
                continue
            pb = _norm_id(prow.get("Basin_Q_ID")) if has_pair_cols else ""
            ps = _norm_id(prow.get("Stream_Q_ID")) if has_pair_cols else ""
            prior_lookup[pwq] = (pb, ps, pdec)

        decisions: list[str] = []
        for _, row in df_conflicts.iterrows():
            wq_id = row["WQ_ID"]
            prior = prior_lookup.get(wq_id)
            if prior is None:
                decisions.append("")
                continue
            pb, ps, pdec = prior
            if has_pair_cols and (pb, ps) == (row["Basin_Q_ID"], row["Stream_Q_ID"]):
                decisions.append(pdec)
                carried += 1
            else:
                decisions.append("")
                invalidated += 1
        df_conflicts[DECISION_COL] = decisions

    return ComparisonResult(
        matches=matches,
        conflicts=df_conflicts,
        mismatches=mismatches,
        only_in_basin=only_in_basin,
        only_in_stream=only_in_stream,
        carried_forward=carried,
        invalidated_prior=invalidated,
    )


def _add_basemap_safe(ax: Any, zoom: int = 12) -> None:
    import contextily as cx

    try:
        cx.add_basemap(ax, source=cx.providers.OpenTopoMap, zoom=zoom)
    except Exception as err:
        print(f"Warning: Could not load OpenTopoMap basemap tiles: {err}")


def _plot_basin_polygon(ax: Any, path: Path, color: str) -> None:
    if path.is_file():
        basin = gpd.read_file(path).to_crs(EPSG_WEB_MERCATOR)
        basin.plot(ax=ax, color=color, edgecolor="k", alpha=0.4)


def generate_conflict_plots(
    *,
    gis_dir: Path,
    comparison: ComparisonResult,
    q_stations_path: Path,
    dpi: int = 300,
    show_progress: bool = True,
) -> None:
    """Generate diagnostic PNG maps for ``Only in Basin``, ``Only in Stream``, and ``Mismatch``."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    wq_path = gis_dir / "station-locations_wq.geojson"
    wq_gdf = gpd.read_file(wq_path).to_crs(EPSG_WEB_MERCATOR)
    wq_gdf["gauge_id"] = wq_gdf["gauge_id"].astype("string").str.strip()
    q_gdf = load_hydat_stations(
        q_stations_path, crs=EPSG_WEB_MERCATOR, unregulated_only=False
    )

    basins_wq_dir = gis_dir / "basins" / "wq"
    basins_q_dir = gis_dir / "basins" / "q"
    plots_dir = gis_dir / "plots"

    def plot_single_pair_group(station_map: dict[str, str], folder_name: str) -> None:
        if not station_map:
            return
        out_dir = plots_dir / folder_name
        out_dir.mkdir(parents=True, exist_ok=True)
        for idx, (wq_id, q_id) in enumerate(
            tqdm(
                station_map.items(),
                desc=f"Plotting {folder_name}",
                ascii=True,
                disable=not show_progress,
            ),
            start=1,
        ):
            wq_st = wq_gdf.loc[wq_gdf["gauge_id"] == wq_id]
            q_st = q_gdf.loc[q_gdf["StationNum"] == q_id]
            if wq_st.empty or q_st.empty:
                continue

            combined_pts = MultiPoint([wq_st.geometry.iloc[0], q_st.geometry.iloc[0]])
            minx, miny, maxx, maxy = combined_pts.buffer(5000).bounds

            fig, ax = plt.subplots(figsize=(8, 8))
            wq_st.plot(ax=ax, color="green", markersize=80, edgecolor="black", label=f"WQ: {wq_id}")
            q_st.plot(ax=ax, color="blue", markersize=100, edgecolor="black", label=f"Q: {q_id}")
            _plot_basin_polygon(ax, basins_wq_dir / f"{wq_id}.geojson", "lightgreen")
            _plot_basin_polygon(ax, basins_q_dir / f"{q_id}.geojson", "lightblue")

            ax.set_xlim(minx, maxx)
            ax.set_ylim(miny, maxy)
            ax.set_axis_off()
            ax.legend(framealpha=0.8)
            _add_basemap_safe(ax)

            fig.savefig(out_dir / f"{idx:03d}_{wq_id}_{q_id}.png", bbox_inches="tight", dpi=dpi)
            plt.close(fig)

    plot_single_pair_group(comparison.only_in_basin, "only_in_basin")
    plot_single_pair_group(comparison.only_in_stream, "only_in_stream")

    if comparison.mismatches:
        out_dir = plots_dir / "mismatches"
        out_dir.mkdir(parents=True, exist_ok=True)
        for idx, (wq_id, pair) in enumerate(
            tqdm(
                comparison.mismatches.items(),
                desc="Plotting mismatches",
                ascii=True,
                disable=not show_progress,
            ),
            start=1,
        ):
            basin_q_id = pair["basin_q_id"]
            stream_q_id = pair["stream_q_id"]
            wq_st = wq_gdf.loc[wq_gdf["gauge_id"] == wq_id]
            q_basin = q_gdf.loc[q_gdf["StationNum"] == basin_q_id]
            q_stream = q_gdf.loc[q_gdf["StationNum"] == stream_q_id]
            if wq_st.empty or q_basin.empty or q_stream.empty:
                continue

            fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 8))
            fig.suptitle(f"Mismatch Review for WQ Station: {wq_id}", fontsize=16)

            for ax, q_st, q_id, pt_color, poly_color, title in (
                (ax1, q_basin, basin_q_id, "blue", "lightblue", "Basin Map Match"),
                (ax2, q_stream, stream_q_id, "red", "lightcoral", "Stream Map Match"),
            ):
                pts = MultiPoint([wq_st.geometry.iloc[0], q_st.geometry.iloc[0]])
                minx, miny, maxx, maxy = pts.buffer(5000).bounds
                wq_st.plot(
                    ax=ax, color="green", markersize=80, edgecolor="black", label=f"WQ: {wq_id}"
                )
                q_st.plot(
                    ax=ax, color=pt_color, markersize=100, edgecolor="black", label=f"Q: {q_id}"
                )
                _plot_basin_polygon(ax, basins_wq_dir / f"{wq_id}.geojson", "lightgreen")
                _plot_basin_polygon(ax, basins_q_dir / f"{q_id}.geojson", poly_color)
                ax.set_xlim(minx, maxx)
                ax.set_ylim(miny, maxy)
                ax.set_axis_off()
                ax.legend(framealpha=0.8, loc="upper left")
                ax.set_title(title, fontsize=14)
                _add_basemap_safe(ax)

            fig.tight_layout()
            fig.savefig(out_dir / f"{idx:03d}_{wq_id}_mismatch.png", bbox_inches="tight", dpi=dpi)
            plt.close(fig)


def run_compare(
    gis_dir: Path,
    *,
    q_stations_path: Path = PATH_HYDAT_STATIONS,
    prior_resolved_path: Path | None = None,
    skip_plots: bool = False,
    dpi: int = 300,
    show_progress: bool = True,
) -> ComparisonResult:
    """Compare basin & river maps, write ``plots/conflicts.csv``, and optionally plot."""
    gis_dir = Path(gis_dir).resolve()
    path_basin = gis_dir / "colocation-map_basin.json"
    path_stream = gis_dir / "colocation-map_river.json"

    for req in (path_basin, path_stream):
        if not req.is_file():
            raise FileNotFoundError(f"Required co-location map not found: {req}")

    basin_map = _load_json_map(path_basin)
    stream_map = _load_json_map(path_stream)

    plots_dir = gis_dir / "plots"
    plots_dir.mkdir(parents=True, exist_ok=True)

    prior_df: pd.DataFrame | None = None
    if prior_resolved_path is not None:
        if not Path(prior_resolved_path).is_file():
            raise FileNotFoundError(f"Prior resolved CSV not found: {prior_resolved_path}")
        prior_df = pd.read_csv(prior_resolved_path, dtype=str)
    else:
        default_old = plots_dir / "conflicts-resolved_old.csv"
        if default_old.is_file():
            prior_df = pd.read_csv(default_old, dtype=str)

    result = compare_maps(basin_map, stream_map, prior_resolved=prior_df)

    conflicts_csv = plots_dir / "conflicts.csv"
    result.conflicts.to_csv(conflicts_csv, index=False)

    print(f"Basin map stations:       {len(basin_map):,}")
    print(f"River map stations:       {len(stream_map):,}")
    print(f"Exact matches:            {len(result.matches):,}")
    print(f"Mismatches:               {len(result.mismatches):,}")
    print(f"Only in basin:            {len(result.only_in_basin):,}")
    print(f"Only in stream:           {len(result.only_in_stream):,}")
    if prior_df is not None:
        remaining = int((result.conflicts[DECISION_COL] == "").sum())
        print(
            f"Prior decisions:          {result.carried_forward:,} carried forward, "
            f"{result.invalidated_prior:,} invalidated (candidates changed), "
            f"{remaining:,} blank awaiting review."
        )
    print(f"Conflicts written to:     {conflicts_csv}")

    if not skip_plots:
        generate_conflict_plots(
            gis_dir=gis_dir,
            comparison=result,
            q_stations_path=q_stations_path,
            dpi=dpi,
            show_progress=show_progress,
        )

    return result


def compute_species_summary(
    wq_gdf: gpd.GeoDataFrame,
    final_map: dict[str, str],
) -> dict[str, dict[str, int]]:
    """Compute accurate per-species co-location counts (with_q, without_q, total)."""
    summary: dict[str, dict[str, int]] = {}
    for _, row in wq_gdf.iterrows():
        wq_id = _norm_id(row["gauge_id"])
        has_q = wq_id in final_map
        for sp in flatten_species(row.get("species")):
            entry = summary.setdefault(sp, {"with_q": 0, "without_q": 0, "total": 0})
            entry["total"] += 1
            if has_q:
                entry["with_q"] += 1
            else:
                entry["without_q"] += 1
    return dict(sorted(summary.items()))


def run_apply(
    gis_dir: Path,
    *,
    resolved_path: Path | None = None,
    manual_path: Path | None = None,
    q_stations_path: Path | None = PATH_HYDAT_STATIONS,
    allow_blank: bool = False,
    warn_only_regulated: bool = False,
) -> dict[str, str]:
    """Validate resolved conflicts + manual overrides and write ``colocation-map_final.json``."""
    gis_dir = Path(gis_dir).resolve()
    path_basin = gis_dir / "colocation-map_basin.json"
    path_stream = gis_dir / "colocation-map_river.json"
    for req in (path_basin, path_stream):
        if not req.is_file():
            raise FileNotFoundError(f"Required co-location map not found: {req}")

    basin_map = _load_json_map(path_basin)
    stream_map = _load_json_map(path_stream)
    comparison = compare_maps(basin_map, stream_map)

    final_map: dict[str, str] = dict(comparison.matches)

    res_csv = (
        Path(resolved_path).resolve()
        if resolved_path is not None
        else gis_dir / "plots" / "conflicts-resolved.csv"
    )
    df_review = pd.DataFrame(columns=CONFLICT_COLUMNS)
    if not comparison.conflicts.empty:
        if not res_csv.is_file():
            raise FileNotFoundError(
                f"Resolved conflicts file not found: {res_csv}. "
                "Complete 'plots/conflicts.csv' and save as 'plots/conflicts-resolved.csv'."
            )
        df_review = pd.read_csv(res_csv, dtype=str)
        if DECISION_COL not in df_review.columns or "WQ_ID" not in df_review.columns:
            raise KeyError(
                f"'{res_csv.name}' must contain columns 'WQ_ID' and '{DECISION_COL}'."
            )

        invalid_rows: list[tuple[str, str]] = []
        blank_rows: list[str] = []
        incompatible_rows: list[tuple[str, str]] = []

        for _, row in df_review.iterrows():
            wq_id = _norm_id(row["WQ_ID"])
            decision = _norm_id(row[DECISION_COL]).lower()
            if not decision:
                blank_rows.append(wq_id)
                continue
            if decision not in VALID_DECISIONS:
                invalid_rows.append((wq_id, decision))
                continue

            if decision == "b":
                q_id = basin_map.get(wq_id)
                if not q_id:
                    incompatible_rows.append((wq_id, "b (no basin candidate)"))
                else:
                    final_map[wq_id] = q_id
            elif decision == "s":
                q_id = stream_map.get(wq_id)
                if not q_id:
                    incompatible_rows.append((wq_id, "s (no stream candidate)"))
                else:
                    final_map[wq_id] = q_id
            # decision == 'n' -> omit station

        if invalid_rows:
            sample = ", ".join(f"{w}={d!r}" for w, d in invalid_rows[:10])
            raise ValueError(
                f"Found {len(invalid_rows)} invalid decision(s) in '{res_csv.name}' "
                f"(expected b/s/n): {sample}"
            )
        if incompatible_rows:
            sample = ", ".join(f"{w}: {r}" for w, r in incompatible_rows[:10])
            raise ValueError(
                f"Found {len(incompatible_rows)} incompatible decision(s) in '{res_csv.name}': "
                f"{sample}"
            )
        if blank_rows and not allow_blank:
            sample = ", ".join(blank_rows[:10])
            raise ValueError(
                f"Found {len(blank_rows)} blank decision(s) in '{res_csv.name}': {sample}. "
                "Resolve them or pass --allow-blank to skip unresolved conflicts."
            )

    # Optional manual overrides
    man_file = (
        Path(manual_path).resolve()
        if manual_path is not None
        else gis_dir / "colocation-map_manual.json"
    )
    manual_map: dict[str, str] = {}
    if man_file.is_file():
        manual_map = _load_json_map(man_file)
        final_map.update(manual_map)
        print(f"Applied {len(manual_map):,} manual override(s) from {man_file.name}.")
    elif manual_path is not None:
        raise FileNotFoundError(f"Manual co-location map not found: {man_file}")

    final_map = dict(sorted(final_map.items()))

    # Validate that every selected Q gauge is unregulated (regulated == False)
    if q_stations_path is not None and Path(q_stations_path).is_file():
        unreg_gdf = load_hydat_stations(q_stations_path, unregulated_only=True)
        valid_unreg = set(unreg_gdf["StationNum"].astype(str))
        bad_pairs = [
            (wq_id, q_id) for wq_id, q_id in final_map.items() if q_id not in valid_unreg
        ]
        if bad_pairs:
            sample = ", ".join(f"{w}->{q}" for w, q in bad_pairs[:10])
            msg = (
                f"Found {len(bad_pairs)} co-located pair(s) pointing to regulated or unknown "
                f"HYDAT gauge(s): {sample}"
            )
            if warn_only_regulated:
                print(f"Warning: {msg}")
            else:
                raise ValueError(msg)

    # Write colocation-map_final.json atomically
    final_map_path = gis_dir / "colocation-map_final.json"
    tmp_path = final_map_path.with_suffix(".json.tmp")
    with tmp_path.open("w", encoding="utf-8") as fh:
        json.dump(final_map, fh, indent=4)
    os.replace(tmp_path, final_map_path)
    print(f"Final co-location map written to: {final_map_path} ({len(final_map):,} stations)")

    # Print conflict resolution breakdown
    if not df_review.empty and "Conflict_Type" in df_review.columns:
        decisions_norm = df_review[DECISION_COL].map(lambda v: _norm_id(v).lower())
        print("\nConflict resolution summary:")
        for ctype in sorted(df_review["Conflict_Type"].dropna().unique()):
            sub_mask = df_review["Conflict_Type"] == ctype
            total_c = int(sub_mask.sum())
            print(f"  {ctype}: {total_c:,}")
            for dec in ("b", "s", "n"):
                cnt = int((sub_mask & (decisions_norm == dec)).sum())
                pct = (cnt / total_c * 100.0) if total_c > 0 else 0.0
                print(f"    '{dec}': {cnt:,} ({pct:.2f}%)")

    # Print corrected per-species co-location summary
    wq_path = gis_dir / "station-locations_wq.geojson"
    if wq_path.is_file():
        wq_gdf = gpd.read_file(wq_path)
        sp_summary = compute_species_summary(wq_gdf, final_map)
        print("\nPer-species co-location summary:")
        print(f"{'Species':<20} | {'With Q':<20} | {'Without Q':<20} | {'Total':>8}")
        print("-" * 76)
        for sp, counts in sp_summary.items():
            tot = counts["total"]
            pw = counts["with_q"] / tot * 100.0 if tot > 0 else 0.0
            pwo = counts["without_q"] / tot * 100.0 if tot > 0 else 0.0
            print(
                f"{sp:<20} | {counts['with_q']:>5,} ({pw:5.2f}%)     | "
                f"{counts['without_q']:>5,} ({pwo:5.2f}%)     | {tot:>8,}"
            )

    return final_map


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Harmonize basin and river co-location maps into colocation-map_final.json."
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_cmp = sub.add_parser(
        "compare",
        help="Compare basin and river maps, write conflicts.csv, and generate review maps.",
    )
    p_cmp.add_argument("gis_dir", type=Path, help="Path to the GIS directory.")
    p_cmp.add_argument(
        "--q-stations",
        type=Path,
        default=PATH_HYDAT_STATIONS,
        help="Path to HYDAT Q stations GeoJSON (for plotting).",
    )
    p_cmp.add_argument(
        "--prior-resolved",
        type=Path,
        default=None,
        help="Optional previous conflicts-resolved CSV to carry forward unchanged decisions.",
    )
    p_cmp.add_argument(
        "--skip-plots",
        action="store_true",
        help="Only write plots/conflicts.csv without rendering PNG diagnostic maps.",
    )
    p_cmp.add_argument(
        "--dpi",
        type=int,
        default=300,
        help="PNG output DPI for diagnostic maps (default: 300).",
    )

    p_app = sub.add_parser(
        "apply",
        help="Validate resolved conflicts + manual overrides and write colocation-map_final.json.",
    )
    p_app.add_argument("gis_dir", type=Path, help="Path to the GIS directory.")
    p_app.add_argument(
        "--resolved",
        type=Path,
        default=None,
        help="Path to resolved conflicts CSV (default: <gis_dir>/plots/conflicts-resolved.csv).",
    )
    p_app.add_argument(
        "--manual",
        type=Path,
        default=None,
        help="Optional manual map JSON (default: <gis_dir>/colocation-map_manual.json).",
    )
    p_app.add_argument(
        "--q-stations",
        type=Path,
        default=PATH_HYDAT_STATIONS,
        help="Path to HYDAT Q stations GeoJSON for unregulated-gauge verification.",
    )
    p_app.add_argument(
        "--allow-blank",
        action="store_true",
        help="Allow blank decisions in conflicts-resolved.csv (skipped instead of raising).",
    )
    p_app.add_argument(
        "--warn-only-regulated",
        action="store_true",
        help="Warn instead of failing if any final Q gauge is regulated or unknown.",
    )
    return parser


def main() -> None:
    parser = build_parser()
    args = parser.parse_args()
    try:
        if args.command == "compare":
            run_compare(
                args.gis_dir,
                q_stations_path=args.q_stations,
                prior_resolved_path=args.prior_resolved,
                skip_plots=args.skip_plots,
                dpi=args.dpi,
            )
        elif args.command == "apply":
            run_apply(
                args.gis_dir,
                resolved_path=args.resolved,
                manual_path=args.manual,
                q_stations_path=args.q_stations,
                allow_blank=args.allow_blank,
                warn_only_regulated=args.warn_only_regulated,
            )
    except Exception as err:
        print(f"Error: {err}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
