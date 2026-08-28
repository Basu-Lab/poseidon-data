from typing import ClassVar

import pandas as pd

from poseidon_data.utils.filters.base_filter import BaseDataFilter


class PhosphorusFilter(BaseDataFilter):
    VARIABLES: ClassVar[list[str]] = [
        "Soluble Reactive Phosphorus (SRP)",
        "Orthophosphate",
        "Total Phosphorus, mixed forms",
    ]

    ACCEPTED_FRACTIONS_BY_VARIABLE: ClassVar[dict[str, list[str]]] = {
        "Soluble Reactive Phosphorus (SRP)": ["Filtered", "Filtered, lab", "Filtered, field", "Dissolved"],
        "Orthophosphate": ["Filtered", "Filtered, lab", "Filtered, field", "Dissolved"],
        "Total Phosphorus, mixed forms": ["Unfiltered", "Total"],
    }

    VALID_SPECIATIONS: ClassVar[list[str]]  = ["as P", "as PO4", "of PO4"]
    DEFAULT_SPECIATION: ClassVar[str] = "as P"

    MOLAR_MASS_P   = 30.97    # g/mol
    MOLAR_MASS_PO4 = 94.971   # g/mol
    PO4_TO_P       = 0.326    # speciation unification factor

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
            for value, count in invalid_speciations.value_counts(dropna=False).items():
                self._log_verbose(f"Column 'MethodSpeciation' has {count} entries with invalid/missing speciation '{value}'")
        df = df[keep_mask].copy()

        # Step 2: convert to mg/L
        df.loc[df["ResultUnit"] == "ug/L",  "ResultValue"] /= 1_000
        df.loc[df["ResultUnit"] == "ug/m3", "ResultValue"] /= 1_000_000
        df.loc[df["ResultUnit"] == "ppb",   "ResultValue"] /= 1_000
        # ppm and mg/L require no conversion

        # umol/L and mmol/L: molar mass depends on speciation
        for unit, scale in [("umol/L", 1_000), ("mmol/L", 1_000_000)]:
            df.loc[(df["ResultUnit"] == unit) & (df["MethodSpeciation"].isin(["as PO4", "of PO4"])), "ResultValue"] *= self.MOLAR_MASS_PO4 / scale
            df.loc[(df["ResultUnit"] == unit) & (df["MethodSpeciation"] == "as P"),   "ResultValue"] *= self.MOLAR_MASS_P   / scale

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
                df.loc[has_limit & (df[unit_col] == unit) & (df["MethodSpeciation"].isin(["as PO4", "of PO4"])), limit_col] *= self.MOLAR_MASS_PO4 / scale
                df.loc[has_limit & (df[unit_col] == unit) & (df["MethodSpeciation"] == "as P"),   limit_col] *= self.MOLAR_MASS_P   / scale

            df.loc[has_limit, unit_col] = "mg/L"

        # Step 4: unify speciation to 'as P'
        df.loc[df["MethodSpeciation"].isin(["as PO4", "of PO4"]), "ResultValue"] *= self.PO4_TO_P

        # Do the same for the detection limits
        if limit_col in df.columns and unit_col in df.columns:
            has_limit = df[limit_col].notna()
            df.loc[has_limit & (df["MethodSpeciation"].isin(["as PO4", "of PO4"])), limit_col] *= self.PO4_TO_P

        df.loc[df["MethodSpeciation"].isin(["as PO4", "of PO4"]), "MethodSpeciation"] = "as P"
        
        return df