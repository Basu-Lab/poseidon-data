"""DataStream variables and the merged species built from them.

Shared by ``download.py``, ``merge_pulls.py``, ``filter.py``, and ``merge.py``. To add a variable,
add it to ``VARIABLES``, to ``DOWNLOAD_VARIABLES`` if it should be pulled from DataStream, and to
a filter in ``utils/filters/``.
"""

# {DataStream CharacteristicName: file stem}
VARIABLES: dict[str, str] = {
    "Inorganic nitrogen (ammonia, nitrate and nitrite)": (
        "inorganic-nitrogen-ammonia-nitrate-and-nitrite"
    ),
    "Inorganic nitrogen (nitrate and nitrite)":          "inorganic-nitrogen-nitrate-and-nitrite",
    "Nitrate":                                           "nitrate",
    "Nitrite":                                           "nitrite",
    "Organic Nitrogen":                                  "organic-nitrogen",
    "Organic phosphorus":                                "organic-phosphorus",
    "Orthophosphate":                                    "orthophosphate",
    "Soluble Reactive Phosphorus (SRP)":                 "soluble-reactive-phosphorus-srp",
    "Total Nitrogen, mixed forms":                       "total-nitrogen-mixed-forms",
    "Total Phosphorus, mixed forms":                     "total-phosphorus-mixed-forms",
}

STEM_TO_VARIABLE: dict[str, str] = {stem: variable for variable, stem in VARIABLES.items()}

# Variables pulled from DataStream (`download.py`) and consolidated across pulls (`merge_pulls.py`)
DOWNLOAD_VARIABLES: list[str] = [
    "Inorganic nitrogen (nitrate and nitrite)",
    "Nitrate",
    "Nitrite",
    "Orthophosphate",
    "Total Nitrogen, mixed forms",
    "Total Phosphorus, mixed forms",
]

# {species: [constituent variables]}
SPECIES: dict[str, list[str]] = {
    # Nitrate is the only multi-constituent species
    "nitrate":          ["Nitrate", "Nitrite", "Inorganic nitrogen (nitrate and nitrite)"],
    "total-nitrogen":   ["Total Nitrogen, mixed forms"],
    "total-phosphorus": ["Total Phosphorus, mixed forms"],
    "orthophosphate":   ["Orthophosphate"],
}


def legacy_name(variable: str) -> str:
    """Legacy pull filename token (e.g. 'Total_Nitrogen,_mixed_forms')."""
    return variable.replace(" ", "_")
