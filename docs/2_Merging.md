# DataStream Data Merging

This document describes Step 3 of the `poseidon-data` pipeline (`poseidon merge` / `3-merge`, implemented in `src/poseidon_data/merge.py` and `src/poseidon_data/utils/solutes.py`).

It collapses filtered per-variable observations into daily medians, combines constituent variables into chemical species (`nitrate`, `total-nitrogen`, `total-phosphorus`, `orthophosphate`), applies station-level quality gates, and writes strictly valid JSON time series with embedded daily provenance into `<run_dir>/merged/`.

---

## Merge Pipeline Reference

### 1. Input & Station Metadata Lookup
- Loads filtered CSVs from `<run_dir>/filtered/observations_<stem>.csv` for all available constituents of each species.
- Loads and deduplicates station metadata (`Name`, `Latitude`, `Longitude`, `HorizontalCoordinateReferenceSystem`) via `RunLayout` priority: `preprocessed -> raw_compiled -> raw`.

### 2. Vectorized Daily Collapse (`utils.solutes.collapse_variable_daily`)
- Groups filtered observations by `(LocationId, ActivityStartDate)` per constituent variable:
  - **`val`**: daily median concentration (mg/L).
  - **`remark`**: `"<"` if **any** sample on that day has a `ResultDetectionCondition` in `BELOW_LIMIT_CONDITIONS`; otherwise `""`.
  - **`num_samples`**: number of filtered observations collapsed into that day.
  - **`detection_limit_mg_L`**: median of reported detection limits on that day (`null` if none).
  - **`dois`**: sorted list of unique contributing dataset DOIs for that station-day.

### 3. Solute Combination (`utils.solutes.combine_species_daily`)
- **Single-variable species** (`total-nitrogen`, `total-phosphorus`, `orthophosphate`):
  - Passed through directly with `combination_method` set to `"single sample"` (`num_samples == 1`) or `"daily median"` (`num_samples > 1`).
- **`nitrate`** (3-tier precedence per station-day):
  1. **Inorganic nitrogen (nitrate and nitrite)** present → used directly (`combination_method = "inorganic nitrogen"`).
  2. **Nitrate + Nitrite** both present → concentrations are summed, `num_samples` is summed, available detection limits are summed (`min_count=1`), DOIs are unioned, and `remark` is `"<"` if either constituent is censored (`combination_method = "nitrate + nitrite"`).
  3. **Nitrate only** (Nitrite missing) → used alone (`combination_method = "nitrate only"`); aggregate station-date count is logged (individual dates behind `--verbose`).
  4. **Nitrite only** → discarded.

### 4. Station Quality Gates
Each station must pass all three gates to be retained:
1. **`MIN_OBS = 30`**: at least 30 combined daily observations.
2. **`MIN_OBS_ABOVE_LIMIT = 30`**: at least 30 uncensored (`remark != "<"`) daily observations.
3. **`MIN_YEARS_WITH_OBS = 0`**: when `> 0`, requires at least `MIN_YEARS_WITH_OBS` distinct calendar years (`n_years >= MIN_YEARS_WITH_OBS`).

### 5. Output Schema
Outputs are written with `allow_nan=False` (missing metadata or detection limits serialized as JSON `null`):
- `merged/daily-concentration_<species>.json`: keyed by `location_id`, containing station metadata (`name`, `latitude`, `longitude`, `crs`, `species`, `data_obs_median`) and `data_obs[YYYY-MM-DD]` entries with `val`, `remark`, `num_samples`, `detection_limit_mg_L`, `combination_method`, and `dois`.
- `merged/stats_<species>.json`: station and observation counts at each stage of the merge.
- `merged/report.log`: full run log via `ReportLogger`.
