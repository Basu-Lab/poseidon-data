import pandas as pd


class BaseDataFilter:
    """Base class for DataStream water quality filters. See README.md for filter documentation."""

    ACCEPTED_FRACTIONS   = ["Filtered", "Filtered, lab", "Filtered, field", "Unfiltered", "Dissolved", "Total"]
    ACCEPTED_VALUE_TYPES = ["Actual"]
    ACCEPTED_UNITS       = ["mg/L", "ug/L", "ug/m3", "ppm", "ppb", "umol/L", "mmol/L"]

    MONITORING_LOCATION_TYPE = "River/Stream"
    DATE_START = "1980-01-01"

    INVALID_DETECTION_CONDITIONS = [
        "Not Detected",
        "Unable to Measure",
        "Not Reported",
        "Detected Not Quantified",
        "Above Detection/Quantification Limit",
    ]

    def __init__(self, variable_name: str, logger=None):
        self.variable_name = variable_name
        self.logger = logger

    def _log(self, msg: str):
        if self.logger:
            self.logger.info(msg)
        else:
            print(msg)

    def remove_incomplete(self, df: pd.DataFrame) -> pd.DataFrame:
        required_cols = ["ResultValue", "ResultUnit", "ResultSampleFraction", "ResultValueType", "MethodSpeciation"]
        cols_present  = [c for c in required_cols if c in df.columns]
        return df.dropna(subset=cols_present)

    def remove_invalid_categories(self, df: pd.DataFrame) -> pd.DataFrame:
        if "ResultStatusID" in df.columns:
            df = df.dropna(subset=["ResultStatusID"])
        if "ResultSampleFraction" in df.columns:
            df = df[df["ResultSampleFraction"].isin(self.ACCEPTED_FRACTIONS)]
        if "ResultValueType" in df.columns:
            df = df[df["ResultValueType"].isin(self.ACCEPTED_VALUE_TYPES)]
        return df

    def reduce_by_location_and_time(self, df: pd.DataFrame) -> pd.DataFrame:
        if "MonitoringLocationType" in df.columns:
            df = df[df["MonitoringLocationType"] == self.MONITORING_LOCATION_TYPE]
        if "ActivityStartDate" in df.columns:
            df = df[df["ActivityStartDate"] >= self.DATE_START]
        return df

    def convert_units_and_speciation(self, df: pd.DataFrame) -> pd.DataFrame:
        # NOTE: In this parent class, we only apply species-independent conversions!
        # Subclasses should override this method to apply variable-specific speciation conversions as needed.
        # See README.md for details.

        # Step 1: keep only convertible units
        df = df[df["ResultUnit"].isin(self.ACCEPTED_UNITS)].copy()
 
        # Step 2: convert to mg/L
        # Speciation-independent conversions
        df.loc[df["ResultUnit"] == "ug/L",  "ResultValue"] /= 1_000
        df.loc[df["ResultUnit"] == "ug/m3", "ResultValue"] /= 1_000_000
        df.loc[df["ResultUnit"] == "ppb",   "ResultValue"] /= 1_000
        # ppm and mg/L require no conversion
 
        # Drop rows with unsupported units (e.g. umol/L, mmol/L)
        valid_units = ["mg/L", "ug/L", "ug/m3", "ppm", "ppb"]
        df = df[df["ResultUnit"].isin(valid_units)]

        df["ResultUnit"] = "mg/L"
  
        return df


    def imputation(self, df: pd.DataFrame) -> pd.DataFrame:
        mask_below = df["ResultDetectionCondition"] == "Below Detection/Quantification Limit"
        mask_zero  = df["ResultValue"] == 0.0
        mask       = mask_below | mask_zero

        limit_available = (
            df["ResultDetectionQuantitationLimitMeasure"].notna() &
            df["ResultDetectionQuantitationLimitUnit"].notna()
        )

        replace = mask & limit_available
        df.loc[replace, "ResultValue"] = df.loc[replace, "ResultDetectionQuantitationLimitMeasure"]
        df.loc[replace, "ResultUnit"]  = df.loc[replace, "ResultDetectionQuantitationLimitUnit"]

        needs_fallback = mask & ~limit_available
        if needs_fallback.any():
            df = self._imputation_fallback(df, needs_fallback)

        df = df[~df["ResultDetectionCondition"].isin(self.INVALID_DETECTION_CONDITIONS)]
        return df

    def _imputation_fallback(self, df: pd.DataFrame, mask: pd.Series) -> pd.DataFrame:
        """Override in subclass to apply variable-specific median detection limits. See README.md."""
        n = mask.sum()
        self._log(f"   Warning: {n} rows could not be recovered during imputation and will be dropped.")
        return df[~mask]

    def remove_non_positive(self, df: pd.DataFrame) -> pd.DataFrame:
        return df[df["ResultValue"] > 0.0]

    def remove_outliers(self, df: pd.DataFrame, threshold: int = 6) -> pd.DataFrame:
        def drop_per_station(group):
            median = group["ResultValue"].median()
            iqr    = group["ResultValue"].quantile(0.75) - group["ResultValue"].quantile(0.25)
            return group[group["ResultValue"] <= median + threshold * iqr]
 
        return df.groupby("LocationId", group_keys=False).apply(drop_per_station)


    def apply(self, df: pd.DataFrame) -> pd.DataFrame:
        if df.empty:
            return df

        initial_count = len(df)
        self._log(f"Filtering for '{self.variable_name}'")
        self._log("-" * 50)
        self._log(f"{'Step':<4} | {'Filter':<30} | {'Num. obs.':>10}")
        self._log("-" * 50)
        self._log(f"{'0':<4} | {'Initial num. of observations':<30} | {initial_count:>10}")

        df = self.remove_incomplete(df)               # Filter 1
        self._log(f"{'1':<4} | {'Remove incomplete':<30} | {len(df):>10}")

        df = self.remove_invalid_categories(df)       # Filter 2
        self._log(f"{'2':<4} | {'Remove invalid categories':<30} | {len(df):>10}")

        df = self.reduce_by_location_and_time(df)     # Filter 3
        self._log(f"{'3':<4} | {'Reduce by Location and Time':<30} | {len(df):>10}")

        df = self.convert_units_and_speciation(df)    # Filter 4
        self._log(f"{'4':<4} | {'Convert units and speciation':<30} | {len(df):>10}")

        df = self.imputation(df)                      # Filter 5
        self._log(f"{'5':<4} | {'Imputation':<30} | {len(df):>10}")

        df = self.remove_non_positive(df)             # Filter 6
        self._log(f"{'6':<4} | {'Remove non-positive':<30} | {len(df):>10}")

        df = self.remove_outliers(df)                # Filter 7
        self._log(f"{'7':<4} | {'Remove outliers':<30} | {len(df):>10}")

        self._log("-" * 50)

        percent_retained = len(df) / initial_count * 100
        self._log(f"Filtering complete. Retained {len(df)} / {initial_count} ({percent_retained:.1f}%) observations.")
        return df