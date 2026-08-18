# DataStream Data Merging

This document describes the final merging and aggregation step of the DataStream water quality pipeline.
This process is applied to the **filtered** 'observations' files. It aggregates daily records, merges distinct constituent variables into overarching chemical species, and applies station-level quality gates before exporting final JSON time series.

## Overview

To create unified time series for analysis, the merging logic bridges the gap between individual DataStream variables and standard chemical species:

* **Species Definition**: Overarching categories (e.g., `nitrate`, `total-phosphorus`) mapped to one or more individual DataStream variables (constituents).
* **Daily Aggregation**: Handling cases where a station has multiple sensor readings or samples on the exact same date.
* **Station Quality Gates**: Ensuring only stations with sufficient historical data coverage are retained for final analysis.

> 📌 **Metadata Note:** The logic implemented here is maintained in `3_merge_filtered_data.py`. Station metadata is pulled from the `raw/locations_<var>.csv` sibling files to append coordinates to the final JSON.

---

## Merge Pipeline Reference

### 1. Input & Station Grouping
* Loads the filtered `.csv` observations for all constituent variables mapping to a target species.
* Builds a unified station metadata dictionary (Name, Latitude, Longitude, CRS) matching `LocationId`s across all loaded variables.
* Groups all observations strictly by `LocationId`.

### 2. Daily Median Collapse
* For each distinct constituent variable at a given station, observations occurring on the exact same date are collapsed into a single daily value.
* **Value**: The daily value is calculated as the **median** of the day's records.
* **Remarks (Detection Limits)**: Evaluates the `ResultDetectionCondition` of the day's records. If **any** observation that day was at or below the detection limit (e.g., "Imputed from station median detection limit", "Below Detection/Quantification Limit"), the merged daily remark is flagged as `<`. Otherwise, it uses the remark of the observation closest to the calculated median.

### 3. Solute Combination
* Combines distinct variable time series into a single overarching species time series per day.
* **Standard Species** (e.g., Total Phosphorus, Orthophosphate): 
    * Directly passes the single daily constituent value through.
* **Nitrate Species** (Complex Merger):
    * **Priority 1**: If "Inorganic nitrogen (nitrate and nitrite)" is present for that date, it is used directly.
    * **Priority 2**: If both "Nitrate" and "Nitrite" are present, their values are summed. If either constituent had a `<` remark, the summed value inherits the `<` remark.
    * **Priority 3**: If only "Nitrate" is present, it is used alone (a warning is logged).
    * **Discard**: If only "Nitrite" is present with no Nitrate, the date is discarded.

### 4. Station Quality Gates
Once a continuous, combined daily time series is built for a station, it must pass three strict thresholds to be included in the final dataset:

* **Gate 1: Minimum Observations**
    * The station must have at least `30` total daily observations across its combined time series.
* **Gate 2: Observations Above Limit**
    * The station must have at least `30` observations that are strictly **above** the detection limit (i.e., observations where the remark is NOT `<`).
* **Gate 3: Minimum Years**
    * The station must span more than `0` distinct calendar years of observations (configurable threshold `MIN_YEARS_WITH_OBS`).

### 5. Output and Tracking
* Stations passing all quality gates are written to a final, structured JSON: `merged/daily-concentration_<species>.json`.
* A tracking file `merged/stats_<species>.json` is generated to log the total number of observations and stations retained at each phase of the pipeline.
