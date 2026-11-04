"""Locations of the external datasets used for co-location (not part of this repository).

Set `EXTERNAL_DATA_DIR` in the `.env` file at the repository root to the folder that holds them:

EXTERNAL_DATA_DIR/
├── HYDAT/polygons/HYDAT_Stations.geojson
├── GEOGLOWSv2/streams/streams_<VPU>.gpkg
└── HydroRIVERS/HydroRIVERS_v10_ar.shp
"""

import os
from pathlib import Path

from dotenv import load_dotenv

load_dotenv()

EXTERNAL_DATA_DIR = Path(os.getenv("EXTERNAL_DATA_DIR", "/Users/manuel/Projects/basin-factory/data"))

PATH_HYDAT_STATIONS = EXTERNAL_DATA_DIR / "HYDAT" / "polygons" / "HYDAT_Stations.geojson"
DIR_GEOGLOWS_STREAMS = EXTERNAL_DATA_DIR / "GEOGLOWSv2" / "streams"
PATH_HYDRORIVERS = EXTERNAL_DATA_DIR / "HydroRIVERS" / "HydroRIVERS_v10_ar.shp"
