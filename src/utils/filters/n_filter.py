from typing import ClassVar

import pandas as pd

from .base_filter import BaseDataFilter


class NitrogenFilter(BaseDataFilter):
    VARIABLES: ClassVar[list[str]] = [
        "Inorganic nitrogen (ammonia, nitrate and nitrite)",
        "Inorganic nitrogen (nitrate and nitrite)",
        "Nitrate",
        "Nitrite",
        "Organic Nitrogen",
        "Total Nitrogen, mixed forms",
    ]

    ACCEPTED_FRACTIONS_BY_VARIABLE: ClassVar[dict[str, list[str]]] = {
        "Inorganic nitrogen (ammonia, nitrate and nitrite)": ["Filtered", "Filtered, lab", "Filtered, field", "Dissolved", "Unfiltered"],
        "Inorganic nitrogen (nitrate and nitrite)": ["Filtered", "Filtered, lab", "Filtered, field", "Dissolved", "Unfiltered"],
        "Nitrate": ["Filtered", "Filtered, lab", "Filtered, field", "Dissolved", "Unfiltered"],
        "Nitrite": ["Filtered", "Filtered, lab", "Filtered, field", "Dissolved", "Unfiltered"],
        "Organic Nitrogen": ["Unfiltered"],
        "Total Nitrogen, mixed forms": ["Unfiltered", "Total"],
    }

    VALID_SPECIATIONS: ClassVar[list[str]] = ["as N", "as NO2", "as NO3", "of NO3", "of Organic N"]
    DEFAULT_SPECIATION: ClassVar[str] = "as N"

    MOLAR_MASS_N   = 14.01    # g/mol
    MOLAR_MASS_NO2 = 46.005   # g/mol
    MOLAR_MASS_NO3 = 62.004   # g/mol
    NO2_TO_N       = 0.304    # speciation unification factor
    NO3_TO_N       = 0.225    # speciation unification factor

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


    def convert_units_and_speciation(self, df: pd.DataFrame) -> pd.DataFrame:
        # Step 1: keep only convertible units and valid speciations
        valid_unit_mask = df["ResultUnit"].isin(self.ACCEPTED_UNITS) | df["ResultUnit"].isna() # Here we allow NaNs
        # because they passed the initial filter
        num_invalid_units = (~valid_unit_mask).sum()
        if num_invalid_units > 0:
            invalid_units_series = df.loc[~valid_unit_mask, "ResultUnit"]
            for value, count in invalid_units_series.value_counts(dropna=False).items():
                self._log_verbose(f"Column 'ResultUnit' has {count} entries with invalid unit '{value}'")
                
        df = df[valid_unit_mask].copy()

        # Allow NaN speciation for non-molar units
        molar_units = ["umol/L", "mmol/L"]
        valid_spec_mask = df["MethodSpeciation"].isin(self.VALID_SPECIATIONS)
        nan_non_molar_mask = df["MethodSpeciation"].isna() & ~df["ResultUnit"].isin(molar_units)
        keep_mask = valid_spec_mask | nan_non_molar_mask

        num_invalid_speciations = (~keep_mask).sum()
        if num_invalid_speciations > 0:
            invalid_speciations = df.loc[~keep_mask, "MethodSpeciation"]
            for spec, count in invalid_speciations.value_counts(dropna=False).items():
                self._log_verbose(f"Column 'MethodSpeciation': {count} observations with invalid/missing speciation '{spec}'.")
        df = df[keep_mask].copy()

        # Step 2: convert to mg/L
        df.loc[df["ResultUnit"] == "ug/L",  "ResultValue"] /= 1_000
        df.loc[df["ResultUnit"] == "ug/m3", "ResultValue"] /= 1_000_000
        df.loc[df["ResultUnit"] == "ppb",   "ResultValue"] /= 1_000
        # ppm and mg/L require no conversion

        # umol/L and mmol/L: molar mass depends on speciation
        for unit, scale in [("umol/L", 1_000), ("mmol/L", 1_000_000)]:
            df.loc[(df["ResultUnit"] == unit) & (df["MethodSpeciation"] == "as NO2"), "ResultValue"] *= self.MOLAR_MASS_NO2 / scale
            df.loc[(df["ResultUnit"] == unit) & (df["MethodSpeciation"] == "as NO3"), "ResultValue"] *= self.MOLAR_MASS_NO3 / scale
            df.loc[(df["ResultUnit"] == unit) & (df["MethodSpeciation"] == "as N"),   "ResultValue"] *= self.MOLAR_MASS_N   / scale

        df["ResultUnit"] = "mg/L"

        # Step 3: convert ResultDetectionQuantitationLimitMeasure to mg/L
        limit_col = "ResultDetectionQuantitationLimitMeasure"
        unit_col = "ResultDetectionQuantitationLimitUnit"
        if limit_col in df.columns and unit_col in df.columns:
            has_limit = df[limit_col].notna() & df[unit_col].notna()

            df.loc[has_limit & (df[unit_col] == "ug/L"),  limit_col] /= 1_000
            df.loc[has_limit & (df[unit_col] == "ug/m3"), limit_col] /= 1_000_000
            df.loc[has_limit & (df[unit_col] == "ppb"),   limit_col] /= 1_000
            # ppm and mg/L require no conversion

            for unit, scale in [("umol/L", 1_000), ("mmol/L", 1_000_000)]:
                df.loc[has_limit & (df[unit_col] == unit) & (df["MethodSpeciation"] == "as NO2"), limit_col] *= self.MOLAR_MASS_NO2 / scale
                df.loc[has_limit & (df[unit_col] == unit) & (df["MethodSpeciation"] == "as NO3"), limit_col] *= self.MOLAR_MASS_NO3 / scale
                df.loc[has_limit & (df[unit_col] == unit) & (df["MethodSpeciation"] == "as N"),   limit_col] *= self.MOLAR_MASS_N   / scale
            df.loc[has_limit, unit_col] = "mg/L"

        # Step 4: unify speciation to 'as N'
        df.loc[df["MethodSpeciation"] == "as NO2", "ResultValue"] *= self.NO2_TO_N
        df.loc[df["MethodSpeciation"].isin(["as NO3", "of NO3"]), "ResultValue"] *= self.NO3_TO_N

        # Also unify the limit values
        if limit_col in df.columns and unit_col in df.columns:
            has_limit = df[limit_col].notna()
            df.loc[has_limit & (df["MethodSpeciation"] == "as NO2"), limit_col] *= self.NO2_TO_N
            df.loc[has_limit & (df["MethodSpeciation"].isin(["as NO3", "of NO3"])), limit_col] *= self.NO3_TO_N

        df.loc[df["MethodSpeciation"].isin(["as NO2", "as NO3", "of NO3", "of Organic N"]), "MethodSpeciation"] = "as N"

        return df