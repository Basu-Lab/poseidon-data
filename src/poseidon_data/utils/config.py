"""Shared study-window and spatial constants for the poseidon-data pipeline."""

# Study temporal window (inclusive)
YEAR_START: int = 1980
YEAR_END: int = 2025
DATE_START: str = f"{YEAR_START}-01-01"
DATE_END: str = f"{YEAR_END}-12-31"

# Spatial reference systems
EPSG_CANADA: str = "EPSG:3978"  # Canada Atlas Lambert (equal-area, metres)
EPSG_WGS84: str = "EPSG:4326"

# Co-location defaults
MAX_COLOCATION_DISTANCE_M: int = 5000
MIN_BASIN_OVERLAP_PCT: float = 95.0
