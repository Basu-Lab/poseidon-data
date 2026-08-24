from typing import ClassVar

import pandas as pd


class BaseDataFilter:
    ACCEPTED_FRACTIONS_BY_VARIABLE: ClassVar[dict[str, list[str]]] = None  # To be defined in subclasses
    ACCEPTED_VALUE_TYPES: ClassVar[list[str]] = ["Actual"]
    ACCEPTED_UNITS: ClassVar[list[str]]       = ["mg/L", "ug/L", "ug/m3", "ppm", "ppb", "umol/L", "mmol/L"]

    MONITORING_LOCATION_TYPE: ClassVar[str] = "River/Stream"
    DATE_START: ClassVar[str] = "1980-01-01"

    INVALID_DETECTION_CONDITIONS: ClassVar[list[str]] = [
        "Not Detected",
        "Unable to Measure",
        "Not Reported",
        "Detected Not Quantified",
        "Above Detection/Quantification Limit",
    ]

    # Minimum number of stations required to compute a median for the deterction limit in the imputation fallback.
    NUM_STATIONS_FOR_MEDIAN_IMPUTATION: ClassVar[int] = 3

    def __init__(self, variable_name: str, logger=None, verbose: bool = False):
        self.variable_name = variable_name
        self.logger = logger
        self.verbose = verbose

    def _log(self, msg: str):
        if self.logger:
            self.logger.info(msg)
        else:
            print(msg)
    
    def _log_verbose(self, msg: str):
        if self.verbose:
            if self.logger:
                self._log(f"        -> {msg}")
            else:
                print(f"        -> {msg}")

    # ----------------
    # Filters
    # ----------------

    # Filter 1
    def remove_incomplete(self, df: pd.DataFrame) -> pd.DataFrame:
        below_limit_mask = pd.Series(False, index=df.index)
        if "ResultDetectionCondition" in df.columns:
            below_limit_mask = df["ResultDetectionCondition"] == "Below Detection/Quantification Limit"

        # Check ResultValue, allow NaN for observations below detection limit
        if "ResultValue" in df.columns:
            valid_value = df["ResultValue"].notna() | below_limit_mask
            num_invalid_values = (~valid_value).sum()
            if num_invalid_values > 0:
                self._log_verbose(f"Column 'ResultValue': {num_invalid_values} missing values dropped.")
            df = df[valid_value]
            below_limit_mask = below_limit_mask[valid_value]

        # Check ResultUnit, allow NaN for observations below detection limit
        if "ResultUnit" in df.columns:
            valid_unit = df["ResultUnit"].notna() | below_limit_mask
            num_invalid_units = (~valid_unit).sum()
            if num_invalid_units > 0:
                self._log_verbose(f"Column 'ResultUnit': {num_invalid_units} missing values dropped.")
            df = df[valid_unit]

        # Check required categorical columns
        required_cols = ["ResultSampleFraction", "ResultValueType"]
        cols_present  = [c for c in required_cols if c in df.columns]

        for c in cols_present:
            num_missing = df[c].isna().sum()
            if num_missing > 0:
                self._log_verbose(f"Column '{c}': {num_missing} missing values dropped.")

        df = df.dropna(subset=cols_present)

        return df

    # Filter 2
    def remove_invalid_categories(self, df: pd.DataFrame) -> pd.DataFrame:
        if self.variable_name not in self.ACCEPTED_FRACTIONS_BY_VARIABLE:
            raise ValueError(f"Variable '{self.variable_name}' not recognized in NitrogenFilter.")
        
        accepted_fractions = self.ACCEPTED_FRACTIONS_BY_VARIABLE[self.variable_name]

        if "ResultStatusID" in df.columns:
            rejected_mask = df["ResultStatusID"].astype(str).str.lower() == "rejected"
            num_rejected = rejected_mask.sum()
            if num_rejected > 0:
                self._log_verbose(f"Column 'ResultStatusID': {num_rejected} 'rejected' observations dropped.")
            df = df[~rejected_mask]
    
        if "ResultSampleFraction" in df.columns:
            invalid_fractions = df.loc[~df["ResultSampleFraction"].isin(accepted_fractions), "ResultSampleFraction"]
            if not invalid_fractions.empty:
                for frac, count in invalid_fractions.value_counts().items():
                    self._log_verbose(f"Column 'ResultSampleFraction': {count} observations with invalid fraction '{frac}'.")
            df = df[df["ResultSampleFraction"].isin(accepted_fractions)]
    
        if "ResultValueType" in df.columns:
            invalid_types = df.loc[~df["ResultValueType"].isin(self.ACCEPTED_VALUE_TYPES), "ResultValueType"]
            if not invalid_types.empty:
                for value, count in invalid_types.value_counts().items():
                    self._log_verbose(f"Column 'ResultValueType': {count} observations with invalid value type '{value}'.")
            df = df[df["ResultValueType"].isin(self.ACCEPTED_VALUE_TYPES)]
    
        return df

    # Filter 3
    def reduce_by_location_and_time(self, df: pd.DataFrame) -> pd.DataFrame:
        if "MonitoringLocationType" in df.columns:
            invalid_types = df.loc[df["MonitoringLocationType"] != self.MONITORING_LOCATION_TYPE, "MonitoringLocationType"]
            if not invalid_types.empty:
                for loc_type, count in invalid_types.value_counts().items():
                    self._log_verbose(f"Column 'MonitoringLocationType': {count} observations with invalid location type '{loc_type}'.")
            df = df[df["MonitoringLocationType"] == self.MONITORING_LOCATION_TYPE]

        if "ActivityStartDate" in df.columns:
            num_invalid_dates =(df["ActivityStartDate"] < self.DATE_START).sum()
            if num_invalid_dates > 0:
                self._log_verbose(f"Column 'ActivityStartDate': {num_invalid_dates} observations with invalid dates.")
            df = df[df["ActivityStartDate"] >= self.DATE_START]

        return df

    # Filter 4
    def convert_units_and_speciation(self, df: pd.DataFrame) -> pd.DataFrame:
        raise NotImplementedError("""This method should be implemented in the subclass to apply variable-specific unit
                                  conversions and speciation adjustments.""")

    # Filter 5
    def imputation(self, df: pd.DataFrame) -> pd.DataFrame:
        mask_below = df["ResultDetectionCondition"] == "Below Detection/Quantification Limit"
        mask_zero  = df["ResultValue"] == 0.0
        mask       = mask_below | mask_zero

        if mask_below.sum() > 0:
            self._log_verbose(f"Imputation: {mask_below.sum()} observations below detection limit")
        if mask_zero.sum() > 0:
            self._log_verbose(f"Imputation: {mask_zero.sum()} observations with zero value")

        limit_available = (
            df["ResultDetectionQuantitationLimitMeasure"].notna() &
            df["ResultDetectionQuantitationLimitUnit"].notna()
        )

        replace = mask & limit_available
        if replace.any():
            self._log_verbose(f"Imputation: replacing {replace.sum()} observations with their detection limit values.")
        df.loc[replace, "ResultValue"] = df.loc[replace, "ResultDetectionQuantitationLimitMeasure"]
        df.loc[replace, "ResultUnit"]  = df.loc[replace, "ResultDetectionQuantitationLimitUnit"]

        needs_fallback = mask & ~limit_available
        if needs_fallback.any():
            df = self._imputation_fallback(df, needs_fallback)

        num_invalid = (df["ResultDetectionCondition"].isin(self.INVALID_DETECTION_CONDITIONS)).sum()
        if num_invalid > 0:
            for condition, count in df.loc[df["ResultDetectionCondition"].isin(self.INVALID_DETECTION_CONDITIONS), "ResultDetectionCondition"].value_counts().items():
                self._log_verbose(f"Column 'ResultDetectionCondition': {count} observations with invalid detection condition '{condition}'.")
        df = df[~df["ResultDetectionCondition"].isin(self.INVALID_DETECTION_CONDITIONS)]

        return df

    def _imputation_fallback(self, df: pd.DataFrame, mask: pd.Series) -> pd.DataFrame:
        """Impute missing detection limits using a station-wise median of available detection limits."""

        limit_col = "ResultDetectionQuantitationLimitMeasure"
        condition_col = "ResultDetectionCondition"

        # Compute station-wise medians
        has_limit = df[limit_col].notna()
        station_medians = (
            df[has_limit]
            .groupby("LocationId")[limit_col]
            .agg(["median", "count"])
            .rename(columns={"median": "limit_median", "count": "limit_count"})
        )

        # Only trust stations with enough data points
        reliable = station_medians[station_medians["limit_count"] >= self.NUM_STATIONS_FOR_MEDIAN_IMPUTATION]["limit_median"]

        # Determine which rows need imputation and have a reliable station median
        fallback_rows = df.index[mask]
        can_recover = df.loc[fallback_rows, "LocationId"].isin(reliable.index)
        recover_idx = fallback_rows[can_recover]
        drop_idx = fallback_rows[~can_recover]

        # Impute values for rows that can be recovered
        if len(recover_idx) > 0:
            df.loc[recover_idx, limit_col] = df.loc[recover_idx, "LocationId"].map(reliable)
            df.loc[recover_idx, 'ResultValue'] = df.loc[recover_idx, limit_col]
            df.loc[recover_idx, 'ResultUnit']  = "mg/L"  # Imputation happens after conversion
            df.loc[recover_idx, condition_col] = "Imputed from station median detection limit"

            self._log_verbose(f"Fallback imputation: recovered {len(recover_idx)} observations using the station-wise median for the detection limit.")
            

        if len(drop_idx) > 0:
            self._log_verbose(f"Fallback imputation: could not recover {len(drop_idx)} observations. These will be dropped.")
            df = df.drop(index=drop_idx)

        return df

    # Filter 6
    def remove_non_positive(self, df: pd.DataFrame) -> pd.DataFrame:
        return df[df["ResultValue"] > 0.0]

    # Filter 7
    def remove_outliers(self, df: pd.DataFrame, threshold: int = 6) -> pd.DataFrame:
        # Calculate the median and IQR per station
        medians = df.groupby("LocationId")["ResultValue"].transform("median")
        q75 = df.groupby("LocationId")["ResultValue"].transform(lambda x: x.quantile(0.75))
        q25 = df.groupby("LocationId")["ResultValue"].transform(lambda x: x.quantile(0.25))
        iqr = q75 - q25

        # Remove outliers using a mask
        keep_mask = df["ResultValue"] <= (medians + threshold * iqr)

        return df[keep_mask]

    # ----------------
    # Pipeline
    # ----------------

    def apply(self, df: pd.DataFrame) -> pd.DataFrame:
        if df.empty:
            return df

        self.stats = {} # Initialize stats tracking dictionary

        initial_count = len(df)
        self.stats["0_initial"] = initial_count
        
        self._log(f"Filtering for '{self.variable_name}'")
        self._log("-" * 50)
        self._log(f"{'Step':<4} | {'Filter':<30} | {'Num. obs.':>10}")
        self._log("-" * 50)
        self._log(f"{'0':<4} | {'Initial num. of observations':<30} | {initial_count:>10}")

        df = self.remove_incomplete(df)               # Filter 1
        self.stats["1_remove_incomplete"] = len(df)
        self._log(f"{'1':<4} | {'Remove incomplete':<30} | {len(df):>10}")

        df = self.remove_invalid_categories(df)       # Filter 2
        self.stats["2_remove_invalid_categories"] = len(df)
        self._log(f"{'2':<4} | {'Remove invalid categories':<30} | {len(df):>10}")

        df = self.reduce_by_location_and_time(df)     # Filter 3
        self.stats["3_reduce_by_location_and_time"] = len(df)
        self._log(f"{'3':<4} | {'Reduce by Location and Time':<30} | {len(df):>10}")

        df = self.convert_units_and_speciation(df)    # Filter 4
        self.stats["4_convert_units_and_speciation"] = len(df)
        self._log(f"{'4':<4} | {'Convert units and speciation':<30} | {len(df):>10}")

        df = self.imputation(df)                      # Filter 5
        self.stats["5_imputation"] = len(df)
        self._log(f"{'5':<4} | {'Imputation':<30} | {len(df):>10}")

        df = self.remove_non_positive(df)             # Filter 6
        self.stats["6_remove_non_positive"] = len(df)
        self._log(f"{'6':<4} | {'Remove non-positive':<30} | {len(df):>10}")

        df = self.remove_outliers(df)                 # Filter 7
        self.stats["7_remove_outliers"] = len(df)
        self._log(f"{'7':<4} | {'Remove outliers':<30} | {len(df):>10}")

        self._log("-" * 50)

        percent_retained = len(df) / initial_count * 100        
        self._log(f"Filtering complete. Retained {len(df)} / {initial_count} ({percent_retained:.1f}%) observations.")
        return df
