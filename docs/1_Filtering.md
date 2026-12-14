# DataStream Data Filtering

This document describes Step 2 of the `poseidon-data` pipeline (`poseidon filter` / `2-filter`, implemented in `src/poseidon_data/filter.py` and `src/poseidon_data/utils/filters/`).

Raw DataStream pulls (`raw/` or `raw_compiled/`) intentionally retain all water-body types and years so the raw archive remains reusable. All river-specific, temporal, unit, speciation, imputation, and outlier filtering happens here.

## Architecture

- **`BaseDataFilter`** (`utils/filters/base_filter.py`): implements the complete 7-step filtering pipeline, including shared unit and speciation conversion driven by declarative subclass tables.
- **`NitrogenFilter`** (`utils/filters/n_filter.py`): declares nitrogen variables, accepted sample fractions, valid speciations (`as N`, `as NO2`, `as NO3`, `of NO3`, `of Organic N`), molar masses, and speciation conversion factors to `mg/L as N`.
- **`PhosphorusFilter`** (`utils/filters/p_filter.py`): declares phosphorus variables, accepted sample fractions, valid speciations (`as P`, `as PO4`, `of PO4`), molar masses, and speciation conversion factors to `mg/L as P`.
- **`filter.py`**: joins `MonitoringLocationType` from the matching `locations_<stem>.csv` (resolved via `RunLayout` priority `preprocessed -> raw_compiled -> raw`) onto the observations via `LocationId` before running `BaseDataFilter.apply()`. Accepts either a single `observations_<stem>.csv` or a run/stage directory.

---

## 7-Step Filtering Pipeline

### 1. Remove Incomplete Records (`remove_incomplete`)
- Drops rows missing `ResultValue` or `ResultUnit`, **except** rows with `ResultDetectionCondition == "Below Detection/Quantification Limit"` (which are imputed in Step 5).
- Drops rows missing `ResultSampleFraction` or `ResultValueType`.

### 2. Remove Invalid Categories (`remove_invalid_categories`)
- Drops rows with `ResultStatusID == "rejected"` (case-insensitive).
- Retains only variable-specific `ResultSampleFraction` values:
  - Nitrate / Nitrite / Inorganic N: `Filtered`, `Filtered, lab`, `Filtered, field`, `Dissolved`, `Unfiltered`.
  - Orthophosphate / SRP: `Filtered`, `Filtered, lab`, `Filtered, field`, `Dissolved` (Step 1c moves filtered Total Phosphorus observations into Orthophosphate before filtering).
  - Total Nitrogen / Total Phosphorus: `Unfiltered`, `Total`.
  - Organic Nitrogen: `Unfiltered`.
- Retains only `ResultValueType == "Actual"`.

### 3. Reduce by Location and Time (`reduce_by_location_and_time`)
- Requires `MonitoringLocationType` (joined from `locations_<stem>.csv`) and retains strictly `MonitoringLocationType == "River/Stream"`. Unmatched `LocationId` rows are logged and dropped.
- Parses `ActivityStartDate` and retains strictly **`1980-01-01 <= date <= 2025-12-31`** (configurable via `--start-date` / `--end-date`), logging counts of missing/unparseable, pre-1980, and post-2025 observations separately. Dates are normalized to `YYYY-MM-DD`.

### 4. Convert Units and Speciation (`convert_units_and_speciation`)
- Validates both `ResultUnit` (allowing `NaN` for below-detection-limit rows) and `ResultDetectionQuantitationLimitUnit` against accepted units: `mg/L`, `ug/L`, `ug/m3`, `ppm`, `ppb`, `umol/L`, `mmol/L`.
- Validates `MethodSpeciation`: valid speciation is required whenever either `ResultUnit` or `ResultDetectionQuantitationLimitUnit` is a molar unit (`umol/L` or `mmol/L`); `NaN` speciation is allowed only for non-molar units.
- Converts both `ResultValue` and `ResultDetectionQuantitationLimitMeasure` to **`mg/L`**:
  - `mg/L`, `ppm`: `× 1`
  - `ug/L`, `ppb`: `÷ 1,000`
  - `ug/m3`: `÷ 1,000,000`
  - `umol/L`: `× MOLAR_MASS / 1,000`
  - `mmol/L`: `× MOLAR_MASS`
- Unifies speciation to the target element using the established 3-decimal factors:
  - Nitrogen → `as N`: `as NO2 × 0.304`; `as NO3` / `of NO3 × 0.225`; `of Organic N × 1.0`.
  - Phosphorus → `as P`: `as PO4` / `of PO4 × 0.326`.

### 5. Detection-Limit Imputation (`imputation`)
- Targets rows with `ResultDetectionCondition == "Below Detection/Quantification Limit"` or `ResultValue == 0.0`.
- When a converted detection limit (`ResultDetectionQuantitationLimitMeasure` and unit) is available, replaces `ResultValue` and `ResultUnit` with the detection limit. For imputed `0.0` rows with an empty `ResultDetectionCondition`, sets `ResultDetectionCondition = "Below Detection/Quantification Limit"` so downstream merging marks them as censored (`<`).
- When no detection limit is reported, falls back to the station-wise median of reported detection limits (requiring at least `MIN_LIMIT_OBS_FOR_MEDIAN_IMPUTATION = 3` reported limits at that station, setting condition `"Imputed from station median detection limit"`); unrecoverable rows are dropped.
- Drops rows with invalid detection conditions (`Not Detected`, `Unable to Measure`, `Not Reported`, `Detected Not Quantified`, `Above Detection/Quantification Limit`).

### 6. Remove Non-Positive Values (`remove_non_positive`)
- Keeps strictly `ResultValue > 0.0`.

### 7. Remove Outliers (`remove_outliers`)
- Computes per-station `median` and interquartile range (`IQR = Q75 - Q25`) using vectorized pandas groupby transforms and retains `ResultValue <= median + 6 * IQR`.
