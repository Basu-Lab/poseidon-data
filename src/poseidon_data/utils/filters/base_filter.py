"""Base filter implementing the 7-step DataStream water-quality filtering pipeline."""

from typing import ClassVar

import pandas as pd

from poseidon_data.utils.config import DATE_END, DATE_START


class BaseDataFilter:
    """Base class for nutrient-specific DataStream observation filters.

    Subclasses declare variable acceptance lists and unit/speciation conversion
    tables (``ACCEPTED_FRACTIONS_BY_VARIABLE``, ``VALID_SPECIATIONS``,
    ``TARGET_SPECIATION``, ``MOLAR_MASS_BY_SPECIATION``, ``SPECIATION_FACTORS``).
    """

    ACCEPTED_FRACTIONS_BY_VARIABLE: ClassVar[dict[str, list[str]]] = {}
    ACCEPTED_VALUE_TYPES: ClassVar[list[str]] = ["Actual"]
    ACCEPTED_UNITS: ClassVar[list[str]] = [
        "mg/L",
        "ug/L",
        "ug/m3",
        "ppm",
        "ppb",
        "umol/L",
        "mmol/L",
    ]
    MOLAR_UNITS: ClassVar[tuple[str, ...]] = ("umol/L", "mmol/L")

    VALID_SPECIATIONS: ClassVar[list[str]] = []
    TARGET_SPECIATION: ClassVar[str] = ""
    MOLAR_MASS_BY_SPECIATION: ClassVar[dict[str, float]] = {}
    SPECIATION_FACTORS: ClassVar[dict[str, float]] = {}

    MONITORING_LOCATION_TYPE: ClassVar[str] = "River/Stream"
    DATE_START: ClassVar[str] = DATE_START
    DATE_END: ClassVar[str] = DATE_END

    BELOW_LIMIT_CONDITION: ClassVar[str] = "Below Detection/Quantification Limit"
    INVALID_DETECTION_CONDITIONS: ClassVar[list[str]] = [
        "Not Detected",
        "Unable to Measure",
        "Not Reported",
        "Detected Not Quantified",
        "Above Detection/Quantification Limit",
    ]

    # Minimum number of reported detection limits at a station to trust its median fallback
    MIN_LIMIT_OBS_FOR_MEDIAN_IMPUTATION: ClassVar[int] = 3
    NUM_STATIONS_FOR_MEDIAN_IMPUTATION: ClassVar[int] = MIN_LIMIT_OBS_FOR_MEDIAN_IMPUTATION

    LIMIT_COL: ClassVar[str] = "ResultDetectionQuantitationLimitMeasure"
    LIMIT_UNIT_COL: ClassVar[str] = "ResultDetectionQuantitationLimitUnit"

    def __init__(
        self,
        variable_name: str,
        logger=None,
        verbose: bool = False,
        *,
        start_date: str | None = None,
        end_date: str | None = None,
    ) -> None:
        self.variable_name = variable_name
        self.logger = logger
        self.verbose = verbose
        self.start_date = start_date or self.DATE_START
        self.end_date = end_date or self.DATE_END
        self.stats: dict[str, int] = {}

    def _log(self, msg: str) -> None:
        if self.logger:
            self.logger.info(msg)
        else:
            print(msg)

    def _log_verbose(self, msg: str) -> None:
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
        df = df.copy()
        below_limit_mask = pd.Series(False, index=df.index)
        if "ResultDetectionCondition" in df.columns:
            below_limit_mask = df["ResultDetectionCondition"] == self.BELOW_LIMIT_CONDITION

        # Check ResultValue; allow NaN for observations below detection limit
        if "ResultValue" in df.columns:
            valid_value = df["ResultValue"].notna() | below_limit_mask
            num_invalid = int((~valid_value).sum())
            if num_invalid > 0:
                self._log_verbose(f"Column 'ResultValue': {num_invalid} missing values dropped.")
            df = df.loc[valid_value].copy()
            below_limit_mask = below_limit_mask.loc[valid_value]

        # Check ResultUnit; allow NaN for observations below detection limit
        if "ResultUnit" in df.columns:
            valid_unit = df["ResultUnit"].notna() | below_limit_mask
            num_invalid = int((~valid_unit).sum())
            if num_invalid > 0:
                self._log_verbose(f"Column 'ResultUnit': {num_invalid} missing values dropped.")
            df = df.loc[valid_unit].copy()

        # Check required categorical columns
        required_cols = ["ResultSampleFraction", "ResultValueType"]
        cols_present = [c for c in required_cols if c in df.columns]
        for col in cols_present:
            num_missing = int(df[col].isna().sum())
            if num_missing > 0:
                self._log_verbose(f"Column '{col}': {num_missing} missing values dropped.")

        return df.dropna(subset=cols_present).copy()

    # Filter 2
    def remove_invalid_categories(self, df: pd.DataFrame) -> pd.DataFrame:
        if self.variable_name not in self.ACCEPTED_FRACTIONS_BY_VARIABLE:
            raise ValueError(f"Variable '{self.variable_name}' not recognized.")

        df = df.copy()
        accepted_fractions = self.ACCEPTED_FRACTIONS_BY_VARIABLE[self.variable_name]

        if "ResultStatusID" in df.columns:
            rejected_mask = df["ResultStatusID"].astype(str).str.lower() == "rejected"
            num_rejected = int(rejected_mask.sum())
            if num_rejected > 0:
                self._log_verbose(
                    f"Column 'ResultStatusID': {num_rejected} 'rejected' observations dropped."
                )
            df = df.loc[~rejected_mask].copy()

        if "ResultSampleFraction" in df.columns:
            invalid_fracs = df.loc[
                ~df["ResultSampleFraction"].isin(accepted_fractions),
                "ResultSampleFraction",
            ]
            if not invalid_fracs.empty:
                for frac, count in invalid_fracs.value_counts(dropna=False).items():
                    self._log_verbose(
                        f"Column 'ResultSampleFraction': {count} observations with "
                        f"invalid fraction '{frac}'."
                    )
            df = df.loc[df["ResultSampleFraction"].isin(accepted_fractions)].copy()

        if "ResultValueType" in df.columns:
            invalid_types = df.loc[
                ~df["ResultValueType"].isin(self.ACCEPTED_VALUE_TYPES),
                "ResultValueType",
            ]
            if not invalid_types.empty:
                for value, count in invalid_types.value_counts(dropna=False).items():
                    self._log_verbose(
                        f"Column 'ResultValueType': {count} observations with "
                        f"invalid value type '{value}'."
                    )
            df = df.loc[df["ResultValueType"].isin(self.ACCEPTED_VALUE_TYPES)].copy()

        return df

    # Filter 3
    def reduce_by_location_and_time(self, df: pd.DataFrame) -> pd.DataFrame:
        if "MonitoringLocationType" not in df.columns:
            raise KeyError(
                "Column 'MonitoringLocationType' is required for River/Stream filtering. "
                "Join locations metadata before calling apply()."
            )
        if "ActivityStartDate" not in df.columns:
            raise KeyError("Column 'ActivityStartDate' is required for temporal filtering.")

        df = df.copy()

        # 3a. MonitoringLocationType == 'River/Stream'
        loc_mask = df["MonitoringLocationType"] == self.MONITORING_LOCATION_TYPE
        invalid_types = df.loc[~loc_mask, "MonitoringLocationType"]
        if not invalid_types.empty:
            for loc_type, count in invalid_types.value_counts(dropna=False).items():
                self._log_verbose(
                    f"Column 'MonitoringLocationType': {count} observations with "
                    f"invalid location type '{loc_type}'."
                )
        df = df.loc[loc_mask].copy()

        # 3b. ActivityStartDate within [start_date, end_date]
        parsed = pd.to_datetime(df["ActivityStartDate"], format="mixed", errors="coerce")
        start_ts = pd.Timestamp(self.start_date)
        end_ts = pd.Timestamp(self.end_date)

        missing_or_bad = parsed.isna()
        before_start = parsed.notna() & (parsed < start_ts)
        after_end = parsed.notna() & (parsed > end_ts)

        n_bad = int(missing_or_bad.sum())
        n_before = int(before_start.sum())
        n_after = int(after_end.sum())
        if n_bad > 0:
            self._log_verbose(
                f"Column 'ActivityStartDate': {n_bad} observations with missing/unparseable dates."
            )
        if n_before > 0:
            self._log_verbose(
                f"Column 'ActivityStartDate': {n_before} observations before {self.start_date}."
            )
        if n_after > 0:
            self._log_verbose(
                f"Column 'ActivityStartDate': {n_after} observations after {self.end_date}."
            )

        valid_date = parsed.notna() & (parsed >= start_ts) & (parsed <= end_ts)
        df = df.loc[valid_date].copy()
        df["ActivityStartDate"] = parsed.loc[valid_date].dt.strftime("%Y-%m-%d")

        return df

    # Filter 4
    def _convert_column_to_mg_l(
        self,
        df: pd.DataFrame,
        value_col: str,
        unit_col: str,
    ) -> None:
        """Convert ``value_col`` in-place from ``unit_col`` to mg/L."""
        has_val = df[value_col].notna() & df[unit_col].notna()
        if not has_val.any():
            return

        df[value_col] = pd.to_numeric(df[value_col], errors="coerce").astype("float64")
        has_val = df[value_col].notna() & df[unit_col].notna()

        df.loc[has_val & (df[unit_col] == "ug/L"), value_col] /= 1_000.0
        df.loc[has_val & (df[unit_col] == "ug/m3"), value_col] /= 1_000_000.0
        df.loc[has_val & (df[unit_col] == "ppb"), value_col] /= 1_000.0
        # ppm and mg/L require no scaling

        # Molar units:
        #   1 umol/L = 1e-6 mol/L * M g/mol * 1e3 mg/g = M / 1_000 mg/L
        #   1 mmol/L = 1e-3 mol/L * M g/mol * 1e3 mg/g = M mg/L
        for unit, divisor in (("umol/L", 1_000.0), ("mmol/L", 1.0)):
            unit_mask = has_val & (df[unit_col] == unit)
            if not unit_mask.any():
                continue
            for spec, molar_mass in self.MOLAR_MASS_BY_SPECIATION.items():
                spec_mask = unit_mask & (df["MethodSpeciation"] == spec)
                if spec_mask.any():
                    df.loc[spec_mask, value_col] *= molar_mass / divisor

        df[unit_col] = df[unit_col].astype("object")
        df.loc[has_val, unit_col] = "mg/L"

    def convert_units_and_speciation(self, df: pd.DataFrame) -> pd.DataFrame:
        if not self.TARGET_SPECIATION:
            raise NotImplementedError(
                "Subclass must define TARGET_SPECIATION, VALID_SPECIATIONS, "
                "MOLAR_MASS_BY_SPECIATION, and SPECIATION_FACTORS."
            )

        df = df.copy()
        limit_col = self.LIMIT_COL
        limit_unit_col = self.LIMIT_UNIT_COL
        has_limit_cols = limit_col in df.columns and limit_unit_col in df.columns

        # Step 1: validate ResultUnit (NaN allowed for below-DL rows that passed Filter 1)
        valid_unit_mask = df["ResultUnit"].isin(self.ACCEPTED_UNITS) | df["ResultUnit"].isna()
        if int((~valid_unit_mask).sum()) > 0:
            for value, count in (
                df.loc[~valid_unit_mask, "ResultUnit"].value_counts(dropna=False).items()
            ):
                self._log_verbose(
                    f"Column 'ResultUnit' has {count} entries with invalid unit '{value}'"
                )
        df = df.loc[valid_unit_mask].copy()

        # Step 1b: validate ResultDetectionQuantitationLimitUnit against ACCEPTED_UNITS
        if has_limit_cols:
            valid_dl_unit = (
                df[limit_unit_col].isin(self.ACCEPTED_UNITS) | df[limit_unit_col].isna()
            )
            if int((~valid_dl_unit).sum()) > 0:
                for value, count in (
                    df.loc[~valid_dl_unit, limit_unit_col].value_counts(dropna=False).items()
                ):
                    self._log_verbose(
                        f"Column '{limit_unit_col}' has {count} entries with "
                        f"invalid unit '{value}'"
                    )
            df = df.loc[valid_dl_unit].copy()

        # Step 1c: validate MethodSpeciation; require valid speciation whenever either
        # ResultUnit OR ResultDetectionQuantitationLimitUnit is molar.
        uses_molar = df["ResultUnit"].isin(self.MOLAR_UNITS)
        if has_limit_cols:
            has_dl = df[limit_col].notna() & df[limit_unit_col].notna()
            uses_molar = uses_molar | (has_dl & df[limit_unit_col].isin(self.MOLAR_UNITS))

        valid_spec_mask = df["MethodSpeciation"].isin(self.VALID_SPECIATIONS)
        nan_non_molar_mask = df["MethodSpeciation"].isna() & ~uses_molar
        keep_spec_mask = valid_spec_mask | nan_non_molar_mask

        if int((~keep_spec_mask).sum()) > 0:
            for spec, count in (
                df.loc[~keep_spec_mask, "MethodSpeciation"].value_counts(dropna=False).items()
            ):
                self._log_verbose(
                    f"Column 'MethodSpeciation': {count} observations with "
                    f"invalid/missing speciation '{spec}'."
                )
        df = df.loc[keep_spec_mask].copy()

        # Step 2: convert ResultValue to mg/L
        self._convert_column_to_mg_l(df, "ResultValue", "ResultUnit")

        # Step 3: convert detection limit to mg/L
        if has_limit_cols:
            self._convert_column_to_mg_l(df, limit_col, limit_unit_col)

        # Step 4: unify speciation to TARGET_SPECIATION (both ResultValue and DL)
        for spec, factor in self.SPECIATION_FACTORS.items():
            spec_mask = df["MethodSpeciation"] == spec
            if not spec_mask.any():
                continue
            df.loc[spec_mask, "ResultValue"] *= factor
            if has_limit_cols:
                dl_mask = spec_mask & df[limit_col].notna()
                df.loc[dl_mask, limit_col] *= factor

        df["MethodSpeciation"] = df["MethodSpeciation"].astype("object")
        df.loc[df["MethodSpeciation"].isin(self.VALID_SPECIATIONS), "MethodSpeciation"] = (
            self.TARGET_SPECIATION
        )

        return df

    # Filter 5
    def imputation(self, df: pd.DataFrame) -> pd.DataFrame:
        df = df.copy()
        limit_col = self.LIMIT_COL
        limit_unit_col = self.LIMIT_UNIT_COL

        mask_below = df["ResultDetectionCondition"] == self.BELOW_LIMIT_CONDITION
        mask_zero = df["ResultValue"] == 0.0
        mask = mask_below | mask_zero

        if int(mask_below.sum()) > 0:
            self._log_verbose(
                f"Imputation: {int(mask_below.sum())} observations below detection limit"
            )
        if int(mask_zero.sum()) > 0:
            self._log_verbose(f"Imputation: {int(mask_zero.sum())} observations with zero value")

        limit_available = df[limit_col].notna() & df[limit_unit_col].notna()

        replace = mask & limit_available
        if replace.any():
            self._log_verbose(
                f"Imputation: replacing {int(replace.sum())} observations "
                f"with their detection limit values."
            )
            df["ResultUnit"] = df["ResultUnit"].astype("object")
            df.loc[replace, "ResultValue"] = df.loc[replace, limit_col]
            df.loc[replace, "ResultUnit"] = df.loc[replace, limit_unit_col]

            # Ensure zero-value rows imputed to a detection limit are flagged as censored
            cond_empty = df["ResultDetectionCondition"].isna() | (
                df["ResultDetectionCondition"].astype("string").str.strip() == ""
            )
            zero_uncensored = replace & mask_zero & cond_empty
            if zero_uncensored.any():
                df["ResultDetectionCondition"] = df["ResultDetectionCondition"].astype("object")
                df.loc[zero_uncensored, "ResultDetectionCondition"] = self.BELOW_LIMIT_CONDITION

        needs_fallback = mask & ~limit_available
        if needs_fallback.any():
            df = self._imputation_fallback(df, needs_fallback)

        invalid_cond = df["ResultDetectionCondition"].isin(self.INVALID_DETECTION_CONDITIONS)
        if int(invalid_cond.sum()) > 0:
            for condition, count in (
                df.loc[invalid_cond, "ResultDetectionCondition"].value_counts().items()
            ):
                self._log_verbose(
                    f"Column 'ResultDetectionCondition': {count} observations with "
                    f"invalid detection condition '{condition}'."
                )
        df = df.loc[~invalid_cond].copy()

        return df

    def _imputation_fallback(self, df: pd.DataFrame, mask: pd.Series) -> pd.DataFrame:
        """Impute missing detection limits using a station-wise median of reported limits."""
        df = df.copy()
        limit_col = self.LIMIT_COL
        limit_unit_col = self.LIMIT_UNIT_COL
        condition_col = "ResultDetectionCondition"

        has_limit = df[limit_col].notna()
        station_medians = (
            df.loc[has_limit]
            .groupby("LocationId")[limit_col]
            .agg(["median", "count"])
            .rename(columns={"median": "limit_median", "count": "limit_count"})
        )

        reliable = station_medians.loc[
            station_medians["limit_count"] >= self.MIN_LIMIT_OBS_FOR_MEDIAN_IMPUTATION,
            "limit_median",
        ]

        fallback_rows = df.index[mask]
        can_recover = df.loc[fallback_rows, "LocationId"].isin(reliable.index)
        recover_idx = fallback_rows[can_recover]
        drop_idx = fallback_rows[~can_recover]

        if len(recover_idx) > 0:
            df[limit_unit_col] = df[limit_unit_col].astype("object")
            df["ResultUnit"] = df["ResultUnit"].astype("object")
            df[condition_col] = df[condition_col].astype("object")
            df.loc[recover_idx, limit_col] = df.loc[recover_idx, "LocationId"].map(reliable)
            df.loc[recover_idx, limit_unit_col] = "mg/L"
            df.loc[recover_idx, "ResultValue"] = df.loc[recover_idx, limit_col]
            df.loc[recover_idx, "ResultUnit"] = "mg/L"
            df.loc[recover_idx, condition_col] = "Imputed from station median detection limit"
            self._log_verbose(
                f"Fallback imputation: recovered {len(recover_idx)} observations "
                f"using the station-wise median detection limit."
            )

        if len(drop_idx) > 0:
            self._log_verbose(
                f"Fallback imputation: could not recover {len(drop_idx)} observations. "
                f"These will be dropped."
            )
            df = df.drop(index=drop_idx)

        return df

    # Filter 6
    def remove_non_positive(self, df: pd.DataFrame) -> pd.DataFrame:
        return df.loc[df["ResultValue"] > 0.0].copy()

    # Filter 7
    def remove_outliers(self, df: pd.DataFrame, threshold: int = 6) -> pd.DataFrame:
        if df.empty:
            return df.copy()
        grouped = df.groupby("LocationId")["ResultValue"]
        medians = grouped.transform("median")
        q75 = grouped.transform("quantile", 0.75)
        q25 = grouped.transform("quantile", 0.25)
        iqr = q75 - q25

        keep_mask = df["ResultValue"] <= (medians + threshold * iqr)
        return df.loc[keep_mask].copy()

    # ----------------
    # Pipeline
    # ----------------

    def apply(self, df: pd.DataFrame) -> pd.DataFrame:
        self.stats = {}
        if df.empty:
            return df.copy()

        initial_count = len(df)
        self.stats["0_initial"] = initial_count

        self._log(f"Filtering for '{self.variable_name}'")
        self._log("-" * 50)
        self._log(f"{'Step':<4} | {'Filter':<30} | {'Num. obs.':>10}")
        self._log("-" * 50)
        self._log(f"{'0':<4} | {'Initial num. of observations':<30} | {initial_count:>10}")

        df = self.remove_incomplete(df)  # Filter 1
        self.stats["1_remove_incomplete"] = len(df)
        self._log(f"{'1':<4} | {'Remove incomplete':<30} | {len(df):>10}")

        df = self.remove_invalid_categories(df)  # Filter 2
        self.stats["2_remove_invalid_categories"] = len(df)
        self._log(f"{'2':<4} | {'Remove invalid categories':<30} | {len(df):>10}")

        df = self.reduce_by_location_and_time(df)  # Filter 3
        self.stats["3_reduce_by_location_and_time"] = len(df)
        self._log(f"{'3':<4} | {'Reduce by Location and Time':<30} | {len(df):>10}")

        df = self.convert_units_and_speciation(df)  # Filter 4
        self.stats["4_convert_units_and_speciation"] = len(df)
        self._log(f"{'4':<4} | {'Convert units and speciation':<30} | {len(df):>10}")

        df = self.imputation(df)  # Filter 5
        self.stats["5_imputation"] = len(df)
        self._log(f"{'5':<4} | {'Imputation':<30} | {len(df):>10}")

        df = self.remove_non_positive(df)  # Filter 6
        self.stats["6_remove_non_positive"] = len(df)
        self._log(f"{'6':<4} | {'Remove non-positive':<30} | {len(df):>10}")

        df = self.remove_outliers(df)  # Filter 7
        self.stats["7_remove_outliers"] = len(df)
        self._log(f"{'7':<4} | {'Remove outliers':<30} | {len(df):>10}")

        self._log("-" * 50)

        percent_retained = len(df) / initial_count * 100
        self._log(
            f"Filtering complete. Retained {len(df)} / {initial_count} "
            f"({percent_retained:.1f}%) observations."
        )
        return df
