"""Nitrogen-species filter configuration (conversions to mg/L as N)."""

from typing import ClassVar

from poseidon_data.utils.filters.base_filter import BaseDataFilter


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
        "Inorganic nitrogen (ammonia, nitrate and nitrite)": [
            "Filtered",
            "Filtered, lab",
            "Filtered, field",
            "Dissolved",
            "Unfiltered",
        ],
        "Inorganic nitrogen (nitrate and nitrite)": [
            "Filtered",
            "Filtered, lab",
            "Filtered, field",
            "Dissolved",
            "Unfiltered",
        ],
        "Nitrate": ["Filtered", "Filtered, lab", "Filtered, field", "Dissolved", "Unfiltered"],
        "Nitrite": ["Filtered", "Filtered, lab", "Filtered, field", "Dissolved", "Unfiltered"],
        "Organic Nitrogen": ["Unfiltered"],
        "Total Nitrogen, mixed forms": ["Unfiltered", "Total"],
    }

    VALID_SPECIATIONS: ClassVar[list[str]] = ["as N", "as NO2", "as NO3", "of NO3", "of Organic N"]
    TARGET_SPECIATION: ClassVar[str] = "as N"
    DEFAULT_SPECIATION: ClassVar[str] = TARGET_SPECIATION

    MOLAR_MASS_N: ClassVar[float] = 14.01  # g/mol
    MOLAR_MASS_NO2: ClassVar[float] = 46.005  # g/mol
    MOLAR_MASS_NO3: ClassVar[float] = 62.004  # g/mol
    NO2_TO_N: ClassVar[float] = 0.304  # established 3-decimal speciation factor
    NO3_TO_N: ClassVar[float] = 0.225  # established 3-decimal speciation factor

    MOLAR_MASS_BY_SPECIATION: ClassVar[dict[str, float]] = {
        "as N": MOLAR_MASS_N,
        "of Organic N": MOLAR_MASS_N,
        "as NO2": MOLAR_MASS_NO2,
        "as NO3": MOLAR_MASS_NO3,
        "of NO3": MOLAR_MASS_NO3,
    }
    SPECIATION_FACTORS: ClassVar[dict[str, float]] = {
        "as NO2": NO2_TO_N,
        "as NO3": NO3_TO_N,
        "of NO3": NO3_TO_N,
    }
