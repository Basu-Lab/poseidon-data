import pandas as pd
from .base_filter import BaseDataFilter

class NitrogenFilter(BaseDataFilter):
    """Child filter for nitrogen variables. See README.md."""

    VARIABLES = [
        "Inorganic nitrogen (ammonia, nitrate and nitrite)",
        "Inorganic nitrogen (nitrate and nitrite)",
        "Nitrate",
        "Nitrite",
        "Organic Nitrogen",
        "Total Nitrogen, mixed forms",
    ]

    VALID_SPECIATIONS = ["as N", "as NO2", "as NO3"]
    DEFAULT_SPECIATION = "as N"

    MOLAR_MASS_N   = 14.01    # g/mol
    MOLAR_MASS_NO2 = 46.005   # g/mol
    MOLAR_MASS_NO3 = 62.004   # g/mol
    NO2_TO_N       = 0.304    # speciation unification factor
    NO3_TO_N       = 0.225    # speciation unification factor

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
            df.loc[(df["ResultUnit"] == unit) & (df["MethodSpeciation"] == "as NO2"), "ResultValue"] *= self.MOLAR_MASS_NO2 / scale
            df.loc[(df["ResultUnit"] == unit) & (df["MethodSpeciation"] == "as NO3"), "ResultValue"] *= self.MOLAR_MASS_NO3 / scale
            df.loc[(df["ResultUnit"] == unit) & (df["MethodSpeciation"] == "as N"),   "ResultValue"] *= self.MOLAR_MASS_N   / scale

        df["ResultUnit"] = "mg/L"

        # Step 3: unify speciation to 'as N'
        df.loc[df["MethodSpeciation"] == "as NO2", "ResultValue"]     *= self.NO2_TO_N
        df.loc[df["MethodSpeciation"] == "as NO3", "ResultValue"]     *= self.NO3_TO_N
        df.loc[df["MethodSpeciation"].isin(["as NO2", "as NO3"]), "MethodSpeciation"] = "as N"

        return df