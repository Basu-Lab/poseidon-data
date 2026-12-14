"""Locations of the external datasets used by co-location and time-series scripts.

Set ``EXTERNAL_DATA_DIR`` (and optionally ``PATH_STREAMFLOW_NC``) in the ``.env`` file
at the repository root:

EXTERNAL_DATA_DIR/
├── HYDAT/polygons/HYDAT_Stations.geojson
├── GEOGLOWSv2/streams/streams_<VPU>.gpkg
└── HydroRIVERS/HydroRIVERS_v10_ar.shp
"""

import os
from pathlib import Path

from dotenv import load_dotenv

load_dotenv()

DEFAULT_EXTERNAL_DATA_DIR = Path("/Users/manuel/Projects/basin-factory/data")


def get_env_path(name: str, default: Path | str | None = None) -> Path | None:
    """Resolve an environment variable to a ``Path``, treating empty values as unset."""
    raw = os.getenv(name)
    if raw is not None and raw.strip():
        return Path(raw.strip())
    return Path(default) if default is not None else None


EXTERNAL_DATA_DIR: Path = (
    get_env_path("EXTERNAL_DATA_DIR", DEFAULT_EXTERNAL_DATA_DIR)
    or DEFAULT_EXTERNAL_DATA_DIR
)

PATH_HYDAT_STATIONS: Path = (
    EXTERNAL_DATA_DIR / "HYDAT" / "polygons" / "HYDAT_Stations.geojson"
)
DIR_GEOGLOWS_STREAMS: Path = EXTERNAL_DATA_DIR / "GEOGLOWSv2" / "streams"
PATH_HYDRORIVERS: Path = EXTERNAL_DATA_DIR / "HydroRIVERS" / "HydroRIVERS_v10_ar.shp"
PATH_STREAMFLOW_NC: Path | None = get_env_path("PATH_STREAMFLOW_NC")
