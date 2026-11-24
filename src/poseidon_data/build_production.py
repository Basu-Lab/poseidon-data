"""
Prepare the WRTDS results and the merged observations for publication.

Copies the accepted stations of `results/` (summaries and daily results) to a separate production
folder, dropping the rejected fits and the accepted fits without annual loads (every year in
`years_rejected`), removing the years listed in `years_rejected` from each station's daily
results, and compiles:

- `monthly_loads.csv`: monthly loads of the accepted stations
  (`station_id, nutrient, year, month, load_kg, days_missing, flow_missing_frac`), summed from the
  daily WRTDS-K loads. `days_missing` counts the days of the month without a load prediction
  (incomplete record). `flow_missing_frac` is the share of the month's flow volume (days with Q)
  on days without a load prediction: days with Q but no prediction (NaN grid nodes, often at
  extreme flows) are not covered by the summed load, which can then be strongly underestimated.

The summary JSON gets the same flag per year, `annual_flow_missing_frac` (`{year: frac}`, same
years as `annual_load_kg`); like `annual_load_kg` it is left out of the summary CSV.
- `observations.csv`: all merged daily observations (`station_id, date, nutrient, concentration_mg_L,
  censored, detection_limit_mg_L, num_samples, combination_method`). Values and censoring come from
  `merged/`; the number of samples, detection limit and source datasets of each day are taken from
  the filtered observations that `merge.py` combined.
- `sources.csv`: `DOI, DatasetName, Version` of every dataset contributing to `observations.csv`,
  from the metadata files in `raw_compiled/` or `raw/` (and `preprocessed/`).

`combination_method` is `single sample` or `daily median` (several samples of the variable on that
day) for single-variable species. For nitrate it is `inorganic nitrogen` ("Inorganic nitrogen
(nitrate and nitrite)" used directly), `nitrate + nitrite` (sum of the daily values; detection
limits are summed too) or `nitrate only` (Nitrite missing). The detection limit is the median of the
day's reported limits (empty when none was reported).

Metadata:
    Maintainer: Manuel Álvarez Chaves (since November 19, 2026)

Usage
-----
    uv run python src/poseidon_data/build_production.py <path_to_project_dir> [-o OUT] [--overwrite]

Example
-------
    uv run python src/poseidon_data/build_production.py data/consolidated/2026-11-10
"""

import argparse
import calendar
import json
import shutil
import sys
from pathlib import Path

import pandas as pd
from tqdm import tqdm

from poseidon_data.run_wrtds import write_summary
from poseidon_data.utils.variables import SPECIES, VARIABLES

PRODUCTION_DIR = "production"
METADATA_DIRS = ["raw_compiled", "raw", "preprocessed"]
METADATA_COLUMNS = ["DOI", "DatasetName", "Version"]
FRAC_DECIMALS = 4

NITRATE_VARIABLES = {
    "inorganic": "Inorganic nitrogen (nitrate and nitrite)",
    "nitrate": "Nitrate",
    "nitrite": "Nitrite",
}

FILTERED_COLUMNS = {
    "LocationId": "station_id",
    "ActivityStartDate": "date",
    "ResultDetectionQuantitationLimitMeasure": "dl",
    "DOI": "doi",
}


# =============================================================================
# Results and monthly loads
# =============================================================================


def copy_results(results_dir: Path, out_dir: Path) -> list[pd.DataFrame]:
    """Copies the accepted stations without rejected years; returns their monthly loads."""

    monthly = []
    for summary_path in sorted(results_dir.glob("summary_*.json")):
        solute = summary_path.stem.removeprefix("summary_")
        summary = json.loads(summary_path.read_text(encoding="utf-8"))
        accepted = {k: r for k, r in summary.items() if r["status"] == "accepted"}
        # Accepted fits with every year in `years_rejected` have no usable loads
        no_loads = [k for k, r in accepted.items() if not r["annual_load_kg"]]
        for k in no_loads:
            del accepted[k]
        print(
            f"{solute}: {len(accepted):,} of {len(summary):,} stations kept "
            f"({len(summary) - len(accepted) - len(no_loads):,} rejected fits and "
            f"{len(no_loads):,} accepted fits without annual loads dropped)"
        )
        out_solute_dir = out_dir / solute
        out_solute_dir.mkdir(parents=True)

        for station_id, record in tqdm(
            accepted.items(), desc=f"Results {solute:<16}", unit="station", ascii=True
        ):
            df = pd.read_csv(
                results_dir / solute / f"{station_id}.csv",
                index_col="Date",
                parse_dates=["Date"],
            )
            rejected = [int(y) for y in record["years_rejected"].split(",") if y]
            df = df[~df.index.year.isin(rejected)]
            df.to_csv(out_solute_dir / f"{station_id}.csv", date_format="%Y-%m-%d")

            # Share of the flow volume on days without a load prediction (e.g. NaN grid
            # nodes at extreme flows), which the summed loads do not cover
            q_missing = df["Q"].where(df["Load"].isna(), 0.0)
            annual_frac = flow_missing_frac(
                q_missing.groupby(df.index.year).sum(),
                df["Q"].groupby(df.index.year).sum(),
            )
            record["annual_flow_missing_frac"] = {
                y: float(annual_frac[int(y)]) for y in record["annual_load_kg"]
            }

            by_month = [df.index.year, df.index.month]
            loads = pd.DataFrame(
                {
                    "load_kg": df["Load"].groupby(by_month).sum(min_count=1),
                    "days": df["Load"].groupby(by_month).count(),
                    "q_missing": q_missing.groupby(by_month).sum(),
                    "q_total": df["Q"].groupby(by_month).sum(),
                }
            )
            loads = (
                loads.dropna(subset="load_kg")
                .rename_axis(["year", "month"])
                .reset_index()
            )
            days_in_month = [
                calendar.monthrange(y, m)[1]
                for y, m in zip(loads["year"], loads["month"])
            ]
            loads["days_missing"] = days_in_month - loads.pop("days")
            loads["flow_missing_frac"] = flow_missing_frac(
                loads.pop("q_missing"), loads.pop("q_total")
            )
            loads.insert(0, "nutrient", solute)
            loads.insert(0, "station_id", station_id)
            monthly.append(loads)

        write_summary(out_dir / summary_path.name, accepted)
    return monthly


def flow_missing_frac(q_missing: pd.Series, q_total: pd.Series) -> pd.Series:
    """Share of the flow volume without a load prediction (0 when there is no flow)."""
    frac = (q_missing / q_total.where(q_total > 0)).fillna(0.0)
    return frac.round(FRAC_DECIMALS)


# =============================================================================
# Observations
# =============================================================================


def load_filtered(
    filtered_dir: Path, variable: str, stations: set[str]
) -> pd.DataFrame:
    """Daily sample count, median detection limit and DOIs of a variable at the given stations."""
    path = filtered_dir / f"observations_{VARIABLES[variable]}.csv"
    if not path.exists():
        return pd.DataFrame(columns=["n", "dl", "dois"])
    df = pd.read_csv(path, usecols=list(FILTERED_COLUMNS), dtype={"LocationId": str})
    df = df.rename(columns=FILTERED_COLUMNS)
    df = df[df["station_id"].isin(stations)]
    return df.groupby(["station_id", "date"]).agg(
        n=("dl", "size"), dl=("dl", "median"), dois=("doi", lambda s: set(s.dropna()))
    )


def merged_observations(merged_path: Path) -> pd.DataFrame:
    """Daily observations of a merged species JSON as a DataFrame indexed by (station_id, date)."""
    merged = json.loads(merged_path.read_text(encoding="utf-8"))
    rows = [
        (station_id, date, obs["val"], obs["remark"] == "<")
        for station_id, station in merged.items()
        for date, obs in station["data_obs"].items()
    ]
    df = pd.DataFrame(
        rows, columns=["station_id", "date", "concentration_mg_L", "censored"]
    )
    return df.set_index(["station_id", "date"])


def species_details(
    species: str, filtered_dir: Path, stations: set[str]
) -> pd.DataFrame:
    """Number of samples, detection limit, combination method and DOIs per (station_id, date)."""
    variables = SPECIES[species]
    if len(variables) == 1:
        df = load_filtered(filtered_dir, variables[0], stations)
        df["combination_method"] = "daily median"
        df.loc[df["n"] == 1, "combination_method"] = "single sample"
        return df

    # Nitrate: same precedence as merge.combine_solutes
    inorg, nitrate, nitrite = (
        load_filtered(filtered_dir, NITRATE_VARIABLES[k], stations)
        for k in ("inorganic", "nitrate", "nitrite")
    )
    inorg = inorg.assign(combination_method="inorganic nitrogen")

    nitrate = nitrate[~nitrate.index.isin(inorg.index)]
    pair = nitrate.join(nitrite, how="inner", rsuffix="_ni")
    summed = pd.DataFrame(
        {
            "n": pair["n"] + pair["n_ni"],
            "dl": pair["dl"] + pair["dl_ni"],
            "dois": [a | b for a, b in zip(pair["dois"], pair["dois_ni"])],
            "combination_method": "nitrate + nitrite",
        },
        index=pair.index,
    )
    alone = nitrate[~nitrate.index.isin(pair.index)].assign(
        combination_method="nitrate only"
    )
    return pd.concat([inorg, summed, alone])


def build_observations(project_dir: Path) -> tuple[pd.DataFrame, set[str]]:
    """Compiles all merged observations; returns them with the DOIs they come from."""
    merged_dir = project_dir / "merged"
    filtered_dir = project_dir / "filtered"

    frames, dois = [], set()
    for species in tqdm(SPECIES, desc="Observations", unit="species", ascii=True):
        merged_path = merged_dir / f"daily-concentration_{species}.json"
        if not merged_path.exists():
            print(f"Warning: '{merged_path}' not found. Skipping {species}.")
            continue

        obs = merged_observations(merged_path)
        stations = set(obs.index.get_level_values("station_id"))
        details = species_details(species, filtered_dir, stations)
        obs = obs.join(details, how="left")

        num_missing = obs["n"].isna().sum()
        if num_missing:
            print(
                f"Warning: {num_missing:,} {species} observations not found in '{filtered_dir}'."
            )

        dois.update(*obs["dois"].dropna())
        obs = obs.drop(columns="dois").rename(
            columns={"n": "num_samples", "dl": "detection_limit_mg_L"}
        )
        obs["num_samples"] = obs["num_samples"].astype("Int64")
        obs.insert(0, "nutrient", species)
        frames.append(obs.reset_index())

    columns = [
        "station_id",
        "date",
        "nutrient",
        "concentration_mg_L",
        "censored",
        "detection_limit_mg_L",
        "num_samples",
        "combination_method",
    ]
    return pd.concat(frames, ignore_index=True)[columns], dois


# =============================================================================
# Sources
# =============================================================================


def build_sources(project_dir: Path, dois: set[str]) -> pd.DataFrame:
    """DOI, dataset name and version of the given DOIs from the metadata files."""
    frames = [
        pd.read_csv(path, usecols=METADATA_COLUMNS + ["DownloadDate"])
        for folder in METADATA_DIRS
        for path in sorted((project_dir / folder).glob("metadata_*.csv"))
    ]
    if not frames:
        print(
            f"Warning: no metadata files found in {METADATA_DIRS} of '{project_dir}'."
        )
        return pd.DataFrame(columns=METADATA_COLUMNS)

    # Newest download of each dataset wins
    meta = (
        pd.concat(frames, ignore_index=True)
        .sort_values("DownloadDate", ascending=False)
        .drop_duplicates("DOI")
    )
    meta = meta[meta["DOI"].isin(dois)]

    missing = dois - set(meta["DOI"])
    if missing:
        print(
            f"Warning: {len(missing)} DOIs without metadata: {', '.join(sorted(missing))}"
        )
    return meta[METADATA_COLUMNS].sort_values("DOI").reset_index(drop=True)


# =============================================================================
# Main
# =============================================================================


def main():
    parser = argparse.ArgumentParser(
        description="Prepare the WRTDS results and the merged observations for publication."
    )
    parser.add_argument(
        "project_dir",
        type=Path,
        help="Run folder with 'results/', 'merged/', 'filtered/' and 'raw_compiled/' or 'raw/' "
        "(e.g. data/consolidated/2026-11-10).",
    )
    parser.add_argument(
        "-o",
        "--output",
        type=Path,
        default=None,
        help=f"Output folder (default: <project_dir>/{PRODUCTION_DIR}).",
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Replace the output folder if it exists.",
    )
    args = parser.parse_args()

    project_dir: Path = args.project_dir
    results_dir = project_dir / "results"
    if not results_dir.is_dir():
        print(f"Error: '{results_dir}' is not a directory.")
        sys.exit(1)

    out_dir: Path = args.output or project_dir / PRODUCTION_DIR
    if out_dir.exists():
        if not args.overwrite:
            print(f"Error: '{out_dir}' already exists. Use --overwrite to replace it.")
            sys.exit(1)
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True)

    # Step 1: results without rejected years, and monthly loads
    monthly = copy_results(results_dir, out_dir / "results")
    monthly_loads = pd.concat(monthly, ignore_index=True)
    monthly_loads["load_kg"] = monthly_loads["load_kg"].round(3)
    monthly_loads.to_csv(out_dir / "monthly_loads.csv", index=False)
    print(
        f"Wrote {len(monthly_loads):,} monthly loads to '{out_dir / 'monthly_loads.csv'}'"
    )

    # Step 2: observations
    observations, dois = build_observations(project_dir)
    observations.to_csv(out_dir / "observations.csv", index=False)
    print(
        f"Wrote {len(observations):,} observations to '{out_dir / 'observations.csv'}'"
    )

    # Step 3: sources
    sources = build_sources(project_dir, dois)
    sources.to_csv(out_dir / "sources.csv", index=False)
    print(f"Wrote {len(sources):,} sources to '{out_dir / 'sources.csv'}'")


if __name__ == "__main__":
    main()
