import pandas as pd
from .base_filter import BaseDataFilter


class PhosphorusFilter(BaseDataFilter):
    """Child filter for phosphorus variables. See README.md."""

    VARIABLES = [
        "Soluble Reactive Phosphorus (SRP)",
        "Orthophosphate",
        "Total Phosphorus, mixed forms",
    ]

    VALID_SPECIATIONS  = ["as P", "as PO4"]
    DEFAULT_SPECIATION = "as P"

    MOLAR_MASS_P   = 30.97    # g/mol
    MOLAR_MASS_PO4 = 94.971   # g/mol
    PO4_TO_P       = 0.326    # speciation unification factor

    def convert_units_and_speciation(self, df: pd.DataFrame) -> pd.DataFrame:
        # Step 1: keep only convertible units and valid speciations
        df = df[df["ResultUnit"].isin(self.ACCEPTED_UNITS)].copy()
        df = df[df["MethodSpeciation"].isin(self.VALID_SPECIATIONS)]

        # Step 2: convert to mg/L
        df.loc[df["ResultUnit"] == "ug/L",  "ResultValue"] /= 1_000
        df.loc[df["ResultUnit"] == "ug/m3", "ResultValue"] /= 1_000_000
        df.loc[df["ResultUnit"] == "ppb",   "ResultValue"] /= 1_000
        # ppm and mg/L require no conversion

        # umol/L and mmol/L: molar mass depends on speciation
        for unit, scale in [("umol/L", 1_000), ("mmol/L", 1_000_000)]:
            df.loc[(df["ResultUnit"] == unit) & (df["MethodSpeciation"] == "as PO4"), "ResultValue"] *= self.MOLAR_MASS_PO4 / scale
            df.loc[(df["ResultUnit"] == unit) & (df["MethodSpeciation"] == "as P"),   "ResultValue"] *= self.MOLAR_MASS_P   / scale

        df["ResultUnit"] = "mg/L"

        # Step 3: unify speciation to 'as P'
        df.loc[df["MethodSpeciation"] == "as PO4", "ResultValue"]     *= self.PO4_TO_P
        df.loc[df["MethodSpeciation"] == "as PO4", "MethodSpeciation"] = "as P"

        return df

    def _imputation_fallback(self, df: pd.DataFrame, mask: pd.Series) -> pd.DataFrame:
        # Assign default speciation as prerequisite for lookup-based recovery
        df.loc[mask, "MethodSpeciation"] = self.DEFAULT_SPECIATION
        # Without a detection limit lookup table, drop remaining unresolved rows
        n = mask.sum()
        self._log(f"   Warning: {n} rows could not be recovered during imputation and will be dropped.")
        return df[~mask]

    def remove_outliers(self, df: pd.DataFrame, threshold: int = 6) -> pd.DataFrame:
        def drop_per_station(group):
            median = group["ResultValue"].median()
            iqr    = group["ResultValue"].quantile(0.75) - group["ResultValue"].quantile(0.25)
            return group[group["ResultValue"] <= median + threshold * iqr]

        return df.groupby("LocationId", group_keys=False).apply(drop_per_station)