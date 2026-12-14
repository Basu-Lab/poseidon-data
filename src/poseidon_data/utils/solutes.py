"""Shared daily collapse and solute-combination logic for merge.py and build_publication.py."""

from collections.abc import Iterable
from typing import Any

import numpy as np
import pandas as pd

from poseidon_data.utils.variables import SPECIES

# Detection conditions that mark an observation as censored ('<')
BELOW_LIMIT_CONDITIONS: frozenset[str] = frozenset(
    {
        "Below Detection/Quantification Limit",
        "Below Detection/Quantification Limit (Recovered)",
        "Zero value set to median detection limit this method (Recovered)",
        "Zero value set to median detection limit all methods (Recovered)",
        "Imputed from station median detection limit",
        "(Recovered)",
    }
)

NITRATE_CONSTITUENTS: dict[str, str] = {
    "inorganic": "Inorganic nitrogen (nitrate and nitrite)",
    "nitrate": "Nitrate",
    "nitrite": "Nitrite",
}

DAILY_COLUMNS: list[str] = [
    "val",
    "remark",
    "num_samples",
    "detection_limit_mg_L",
    "dois",
]

COMBINED_COLUMNS: list[str] = [
    "val",
    "remark",
    "num_samples",
    "detection_limit_mg_L",
    "combination_method",
    "dois",
]


def get_remark(condition: Any) -> str:
    """Return '<' if ``condition`` indicates a value at or below detection limit, else ''."""
    if condition is None or (isinstance(condition, float) and np.isnan(condition)):
        return ""
    return "<" if str(condition) in BELOW_LIMIT_CONDITIONS else ""


def empty_daily_frame(*, with_method: bool = False) -> pd.DataFrame:
    """Return an empty daily DataFrame indexed by ``(station_id, date)``."""
    cols = COMBINED_COLUMNS if with_method else DAILY_COLUMNS
    index = pd.MultiIndex.from_arrays([[], []], names=["station_id", "date"])
    return pd.DataFrame(columns=cols, index=index)


def collapse_to_daily_median(records: Iterable[dict[str, Any]]) -> dict[str, Any]:
    """Collapse a single station-day's records into one daily median record.

    If **any** record is censored (``remark == '<'``), the collapsed remark is ``'<'``.
    """
    rec_list = list(records)
    vals = [float(r["val"]) for r in rec_list]
    remark = "<" if any(r.get("remark") == "<" for r in rec_list) else ""
    dls = [
        float(r["detection_limit_mg_L"])
        for r in rec_list
        if r.get("detection_limit_mg_L") is not None
        and not pd.isna(r.get("detection_limit_mg_L"))
    ]
    dois = sorted(
        {
            str(r["doi"]).strip()
            for r in rec_list
            if r.get("doi") is not None and not pd.isna(r.get("doi")) and str(r["doi"]).strip()
        }
    )
    return {
        "val": float(np.median(vals)),
        "remark": remark,
        "num_samples": len(rec_list),
        "detection_limit_mg_L": float(np.median(dls)) if dls else None,
        "dois": dois,
    }


def collapse_variable_daily(df: pd.DataFrame) -> pd.DataFrame:
    """Vectorized daily collapse of a filtered variable DataFrame.

    Returns a DataFrame indexed by ``(station_id, date)`` with columns:
    ``val, remark, num_samples, detection_limit_mg_L, dois``.
    """
    if df.empty:
        return empty_daily_frame(with_method=False)

    work = pd.DataFrame(
        {
            "station_id": df["LocationId"].astype("string").str.strip(),
            "date": df["ActivityStartDate"].astype("string").str.strip(),
            "val": pd.to_numeric(df["ResultValue"], errors="coerce"),
        },
        index=df.index,
    )

    if "ResultDetectionCondition" in df.columns:
        work["censored"] = df["ResultDetectionCondition"].isin(BELOW_LIMIT_CONDITIONS)
    else:
        work["censored"] = False

    dl_col = "ResultDetectionQuantitationLimitMeasure"
    if dl_col in df.columns:
        work["dl"] = pd.to_numeric(df[dl_col], errors="coerce")
    else:
        work["dl"] = np.nan

    grouped = work.groupby(["station_id", "date"], sort=True)
    agg = grouped.agg(
        val=("val", "median"),
        censored=("censored", "any"),
        num_samples=("val", "size"),
        detection_limit_mg_L=("dl", "median"),
    )
    agg["remark"] = np.where(agg["censored"], "<", "")
    agg = agg.drop(columns=["censored"])

    # Fast deduplicated DOI aggregation per (station_id, date)
    if "DOI" in df.columns:
        doi_df = pd.DataFrame(
            {
                "station_id": work["station_id"],
                "date": work["date"],
                "doi": df["DOI"].astype("string").str.strip(),
            }
        )
        doi_df = doi_df.dropna(subset=["doi"])
        doi_df = doi_df.loc[doi_df["doi"] != ""].drop_duplicates()
        if not doi_df.empty:
            doi_df = doi_df.sort_values(["station_id", "date", "doi"])
            doi_series = doi_df.groupby(["station_id", "date"], sort=False)["doi"].agg(list)
            agg["dois"] = doi_series.reindex(agg.index)
            agg["dois"] = agg["dois"].apply(lambda x: x if isinstance(x, list) else [])
        else:
            agg["dois"] = [[] for _ in range(len(agg))]
    else:
        agg["dois"] = [[] for _ in range(len(agg))]

    return agg[DAILY_COLUMNS]


def combine_species_daily(
    species: str,
    daily_by_variable: dict[str, pd.DataFrame],
) -> tuple[pd.DataFrame, list[tuple[str, str]]]:
    """Combine daily-collapsed constituent DataFrames for one species.

    For single-variable species, assigns ``combination_method`` to
    ``'single sample'`` (``num_samples == 1``) or ``'daily median'``.

    For ``'nitrate'``, applies the 3-tier precedence:
      1. ``Inorganic nitrogen (nitrate and nitrite)`` -> ``'inorganic nitrogen'``
      2. ``Nitrate`` + ``Nitrite`` on the same station-day -> ``'nitrate + nitrite'``
         (concentrations and available detection limits are summed; remark is ``'<'``
         if either constituent is censored; DOIs are unioned)
      3. ``Nitrate`` alone -> ``'nitrate only'``
      (Dates with ``Nitrite`` alone are discarded.)

    Returns ``(combined_df, nitrate_only_pairs)`` where ``nitrate_only_pairs`` is
    the list of ``(station_id, date)`` tuples where Nitrite was missing.
    """
    constituents = SPECIES[species]
    if len(constituents) == 1:
        var = constituents[0]
        df = daily_by_variable.get(var, empty_daily_frame(with_method=False)).copy()
        if df.empty:
            return empty_daily_frame(with_method=True), []
        df["combination_method"] = np.where(
            df["num_samples"] == 1, "single sample", "daily median"
        )
        return df[COMBINED_COLUMNS].sort_index(), []

    if species != "nitrate":
        raise ValueError(f"Unsupported multi-constituent species: {species!r}")

    inorg = daily_by_variable.get(
        NITRATE_CONSTITUENTS["inorganic"], empty_daily_frame()
    ).copy()
    nitrate = daily_by_variable.get(
        NITRATE_CONSTITUENTS["nitrate"], empty_daily_frame()
    ).copy()
    nitrite = daily_by_variable.get(
        NITRATE_CONSTITUENTS["nitrite"], empty_daily_frame()
    ).copy()

    parts: list[pd.DataFrame] = []

    # Tier 1: Inorganic nitrogen (nitrate and nitrite)
    if not inorg.empty:
        inorg["combination_method"] = "inorganic nitrogen"
        parts.append(inorg[COMBINED_COLUMNS])

    # Filter Nitrate to dates not already covered by inorganic nitrogen
    if not nitrate.empty and not inorg.empty:
        nitrate = nitrate.loc[~nitrate.index.isin(inorg.index)]

    nitrate_only_pairs: list[tuple[str, str]] = []
    if not nitrate.empty:
        if not nitrite.empty:
            pair = nitrate.join(nitrite, how="inner", rsuffix="_ni")
        else:
            pair = pd.DataFrame(index=nitrate.index[:0])

        # Tier 2: Nitrate + Nitrite
        if not pair.empty:
            dl_sum = pd.concat(
                [pair["detection_limit_mg_L"], pair["detection_limit_mg_L_ni"]],
                axis=1,
            ).sum(axis=1, min_count=1)
            summed = pd.DataFrame(
                {
                    "val": pair["val"] + pair["val_ni"],
                    "remark": np.where(
                        (pair["remark"] == "<") | (pair["remark_ni"] == "<"),
                        "<",
                        "",
                    ),
                    "num_samples": pair["num_samples"] + pair["num_samples_ni"],
                    "detection_limit_mg_L": dl_sum,
                    "combination_method": "nitrate + nitrite",
                    "dois": [
                        sorted(set(a) | set(b))
                        for a, b in zip(pair["dois"], pair["dois_ni"], strict=True)
                    ],
                },
                index=pair.index,
            )
            parts.append(summed[COMBINED_COLUMNS])

        # Tier 3: Nitrate only (Nitrite missing)
        alone = (
            nitrate.loc[~nitrate.index.isin(pair.index)].copy()
            if not pair.empty
            else nitrate.copy()
        )
        if not alone.empty:
            alone["combination_method"] = "nitrate only"
            parts.append(alone[COMBINED_COLUMNS])
            nitrate_only_pairs = [(str(s), str(d)) for s, d in alone.index]

    if not parts:
        return empty_daily_frame(with_method=True), []

    combined = pd.concat(parts).sort_index()
    return combined[COMBINED_COLUMNS], nitrate_only_pairs
