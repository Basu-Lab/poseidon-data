# DataStream Data Filtering

This directory contains modules and classes designed to filter raw datasets fetched from the DataStream API.
These filters are applied to the **raw** 'observations' files from DataStream. Later they are merged to combine different variables and handle multiple observations in a single day.

## Overview

To maintain clean a data pipelines, the filtering logic is structured hierarchically:

* **`BaseDataFilter`**: Contains common filtering methods applied universally across all variables (e.g., handling missing data). All feature-specific filters must inherit from this base class.
* **Species Filters**: Independent child classes that depend on `MethodSpeciation` i.e. 'as P' or 'as N'. These classes implement thresholds and rules unique to that specific parameter.

> 📌 **Legacy Note:** The logic implemented here is refactored from the original script `2_filter_raw_data_data_from_datastream.py` before May 22nd, 2026.

---

## Filter Reference

### 1. Missing Values
* Checks the columns `ResultValue`, `ResultUnit`, `ResultSampleFraction`, `ResultValueType` and `MethodSpeciation` and removes rows with `None` or `''`.
* `ResultValue` is all float64 with valid values and NaNs.
* `ResultUnit` is all valid str except NaN which are float64.
* `ResultSampleFraction` is all valid str.
* `ResultValueType` is all valid str except NaN which are float64.
* `MethodSpeciation` is all valid str except NaN which are float64.

### 2. Handles detection limits and zero values
* Pre-processing step
* Checks `ResultDetectionCondition`, if 'Below Detection/Quantification Limit' or 0.0, the `ResultValue` field is set to the the value in the `ResultDetectionQuantitationLimitMeasure` field, and the `ResultUnit` field is set to the value in the `ResultDetectionQuantitationLimitUnit` field.
* Drops anything with `ResultDetectionQuantitationLimitMeasure` that is: 'Not Detected', 'Unable to Measure', 'Not Reported' or 'Detected Not Quantified'  is dropped.

> NOTE: This is handled differently between the 'P' groups and the 'N' groups.

### 3. Check status of measurement
* Records where `ResultStatusID == 'rejected'` are dropped
* 'rejected' appears to be no longer ar category, replaced by NaN

### 4. Check units
* Keep only records with `ResultUnit` in 'mg/L', 'ug/L', 'ug/m3', 'ppm', 'ppb', 'umol/L' and 'mmol/L'.
* After dropping, all values are converted to 'mg/L'

### 5. Check sample fraction
* Check the `ResultSampleFraction` field
    * Keep: 'Filtered', 'Filtered, lab', 'Filtered, field', 'Unfiltered', 'Dissolved', 'Total'
    * Drop: 'Non-Filterable (Particle)', 'Unspecified', 'Suspended'

### 6. Check result type
* Check the `ResultValueType` field
    * Keep: 'Actual'
    * Drop: 'Blank Corrected', 'Calculated', 'Estimated', NaN

### 7. Categorize based on species
* Check the `MethodSpeciation` field
    * Keep: 'as N', 'as NO2', 'as NO3', 'as P', 'as PO4'
    * Drop: 'as Unspecified', NaN
    * Missing: 'of Organic N', 'of NO3', 'of PO4'??
* Convert to 'as N'
    * 'as NO2' x 0.304
    * 'as NO3' x 0.225
* Convert to 'as P'
    * 'as PO4' x 0.326

### 8. Only values > 0
* Remove anything that is not strictly positive i.e. > 0, in `ResultValue`

### 9. Keep only rivers and streams
* Drop anything that is not 'River/Stream' in the `MonitoringLocationType` field

### 10. Data range records
* Drop anything before '1980-01-01' in field `ActivityStartDate`

### 11. Remove outliers
* Remove outliers based on a threshold e.g. > meadian + 6 * std. dev. or IQR
* Statistics calculated per station
* Threshold is a parameter i.e. threshold = 6

## New Filters

Considering that there are operations that are similar, we can simplify the filters and arrange them in a more logical sequence:

### 1. Remove incomplete records
* Checks the columns `ResultValue`, `ResultUnit`, `ResultSampleFraction`, `ResultValueType` and `MethodSpeciation` and removes records with NaNs.
    * `ResultValue` is all float64 with valid values and NaNs.
    * `ResultUnit` is all valid str except NaN which are float64.
    * `ResultSampleFraction` is all valid str.
    * `ResultValueType` is all valid str except NaN which are float64.
    * `MethodSpeciation` is all valid str except NaN which are float64.

### 2. Remove invalid categorical values
* Drop records with ivalid:
    * `ResultStatusID`: 'NaN'
    * `ResultSampleFraction`: 'Non-Filterable (Particle)', 'Unspecified', 'Suspended'
    * `ResultValueType`: 'Blank Corrected', 'Calculated', 'Estimated', NaN

### 3. Reduce by location and time
    * `MonitoringLocationType` == 'River/Stream'
    * `ActivityStartDate` >= '1980-01-01'


### 4. Categorize based on species and convert units
* Check the `MethodSpeciation` field
    * Keep: 'as N', 'as NO2', 'as NO3', 'as P', 'as PO4'
    * Drop: 'as Unspecified', NaN
    * Missing: 'of Organic N', 'of NO3', 'of PO4'??

* Keep only records with `ResultUnit` in 'mg/L', 'ug/L', 'ug/m3', 'ppm', 'ppb', 'umol/L' and 'mmol/L'.
* After dropping, all values are converted to 'mg/L' <- depends on species for 'umol' and 'mmol'

* Convert to 'as N'
    * 'as NO2' x 0.304
    * 'as NO3' x 0.225
* Convert to 'as P'
    * 'as PO4' x 0.326

### 5. Imputation
* Checks `ResultDetectionCondition`, if 'Below Detection/Quantification Limit' or 0.0, the `ResultValue` field is set to the the value in the `ResultDetectionQuantitationLimitMeasure` field, and the `ResultUnit` field is set to the value in the `ResultDetectionQuantitationLimitUnit` field.
* Drops anything with `ResultDetectionCondition` that is: 'Not Detected', 'Unable to Measure', 'Not Reported' or 'Detected Not Quantified'  is dropped.

> NOTE: This is handled differently between the 'P' groups and the 'N' groups.

### 6. Remove non-positive values
* Remove anything that is not > 0 in `ResultValue`

### 7. Handle outliers
* Remove outliers based on a threshold using IQR.
