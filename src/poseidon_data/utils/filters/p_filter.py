"""Phosphorus-species filter configuration (conversions to mg/L as P)."""

from typing import ClassVar

from poseidon_data.utils.filters.base_filter import BaseDataFilter


class PhosphorusFilter(BaseDataFilter):
    VARIABLES: ClassVar[list[str]] = [
        "Soluble Reactive Phosphorus (SRP)",
        "Orthophosphate",
        "Total Phosphorus, mixed forms",
    ]

    ACCEPTED_FRACTIONS_BY_VARIABLE: ClassVar[dict[str, list[str]]] = {
        "Soluble Reactive Phosphorus (SRP)": [
            "Filtered",
            "Filtered, lab",
            "Filtered, field",
            "Dissolved",
        ],
        "Orthophosphate": ["Filtered", "Filtered, lab", "Filtered, field", "Dissolved"],
        "Total Phosphorus, mixed forms": ["Unfiltered", "Total"],
    }

    VALID_SPECIATIONS: ClassVar[list[str]] = ["as P", "as PO4", "of PO4"]
    TARGET_SPECIATION: ClassVar[str] = "as P"
    DEFAULT_SPECIATION: ClassVar[str] = TARGET_SPECIATION

    MOLAR_MASS_P: ClassVar[float] = 30.97  # g/mol
    MOLAR_MASS_PO4: ClassVar[float] = 94.971  # g/mol
    PO4_TO_P: ClassVar[float] = 0.326  # established 3-decimal speciation factor

    MOLAR_MASS_BY_SPECIATION: ClassVar[dict[str, float]] = {
        "as P": MOLAR_MASS_P,
        "as PO4": MOLAR_MASS_PO4,
        "of PO4": MOLAR_MASS_PO4,
    }
    SPECIATION_FACTORS: ClassVar[dict[str, float]] = {
        "as PO4": PO4_TO_P,
        "of PO4": PO4_TO_P,
    }
