# DataStream Data Filtering

This directory contains modules and classes designed to filter raw datasets fetched from the DataStream API. 

## Overview

To maintain clean and scalable data pipelines, the filtering logic is structured hierarchically:

* **`BaseDataFilter`**: Contains common filtering methods applied universally across all variables (e.g., handling missing data). All feature-specific filters must inherit from this base class.
* **Feature-Specific Filters**: Independent child classes tailored to individual features (`CharacteristicName` in the DataStream schema, such as "Nitrate"). These classes implement thresholds and rules unique to that specific parameter.

> 📌 **Legacy Note:** The logic implemented here is refactored from the original script `2_filter_raw_data_data_from_datastream.py`. For historical tracking and auditability, the original line reference from the file is written here.

---

## Filter Reference

### 1. Missing Values
* Checks the columns `ResultValue`, `ResultUnit`, `ResultSampleFraction`, `ResultValueType` and `MethodSpeciation` and removes rows with `None` or `''`.

### 2. Handles detection limits and zero values
* Pre-processing step
* Checks `ResultDetectionCondition`, if `Below Detection/Quantification Limit` or `0.0`, the `ResultValue` field is set to the `ResultDetectionQuantitationLimitMeasure` field, and the `ResultUnit` field is set to the `ResultDetectionQuantitationLimitUnit` field.
* Drops anything with `ResultDetectionQuantitationLimitMeasure` that is: `Not Detected`, `Unable to Measure` or `Not Reported` is dropped.

> NOTE: This is handled differently between the 'P' groups and the 'N' groups.

### 3. Check status of measurement
* Records where `ResultStatusID == 'rejected'` are dropped

### 4. Check units
* Keep only records with `ResultUnit` in `mg/L`, `ug/L`, `ug/m3`, `ppm`, `ppb`, `umol/L` and `mmol/L`.

