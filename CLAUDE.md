# poseidon-data

*Last modified: 2026-11-03*

Pipeline that downloads Canadian water-quality (WQ) observations of nitrogen and phosphorus species from the
DataStream API, cleans and merges them into daily concentration series, co-locates WQ stations with HYDAT
streamflow (Q) gauges, and runs WRTDS / WRTDS-K to estimate daily and annual loads.

Maintainer: Manuel Álvarez Chaves (original scripts by Juliane Mai and Meghan McLeod, DataStream).

## Environment

- Python >= 3.12, managed with `uv` (`uv sync`, `uv run ...`). Package lives in `src/poseidon_data/`.
- `wrtds-py` is an editable local dependency at `../wrtds-py`; `datastream-py` comes from GitHub.
- `download.py` needs `API_KEY=...` in `.env` at the repo root (DataStream API key).
- External data (not in this repo) is hard-coded under `/Users/manuel/Projects/basin-factory/data/`:
  HYDAT (`HYDAT/polygons/HYDAT_Stations.geojson`, `HYDAT_PourPoints.geojson`, `HYDAT_Basins.geojson`),
  GEOGLOWS v2 streams (`GEOGLOWSv2/streams/streams_<VPU>.gpkg`) and HydroRIVERS (`HydroRIVERS/HydroRIVERS_v10_ar.shp`).
- `delineator` keeps its MERIT data (~16 GB) in `~/Library/Application Support/delineator`.
- No test suite and no linter config. Ruff (`uvx ruff check`) is used ad hoc. Validate changes by running the
  script on real data in a scratch output directory (never overwrite `data/` outputs without asking).
- `data/` is git-ignored. `notebooks/` holds exploratory checks (e.g. `compare_colocation.ipynb`).

## Pipeline

Steps run in order, as separate CLI scripts. Only steps 1–3 are registered entry points (`1-download`,
`2-filter`, `3-merge` in `pyproject.toml`). The rest are run by path, e.g. `uv run python src/poseidon_data/river_co-location.py ...`
(the `*_co-location.py` filenames contain hyphens, so `python -m` does not work for them).

| # | Script | Input | Output |
|---|--------|-------|--------|
| 1 | `download.py` | DataStream API (incremental since the newest `data/<date>/` unless `--full-pull`) | `data/<date>/raw/{observations,locations,metadata}_<stem>.csv` |
| 1b | `merge_pulls.py <data_dir> --run-date D` | all `data/<date>/raw/` pulls (also legacy file names) | `data/consolidated/<D>/raw_compiled/`, deduplicated by `Id`/`DOI`, newest pull wins |
| 1c | `preprocessing/tp.py <raw_dir>` | raw/raw_compiled dir | `preprocessed/`: filtered-fraction TP observations moved to Orthophosphate (inputs never modified) |
| 2 | `filter.py <observations_<stem>.csv>` | one observations CSV | `<parent>/../filtered/observations_<stem>.csv` + `stats_<stem>.json` |
| 3 | `merge.py <filtered_dir>` | filtered CSVs + locations from `preprocessed/` → `raw/` → `raw_compiled/` | `merged/daily-concentration_<species>.json` + `stats_<species>.json` |
| 4 | `build_geojson_from_merged.py <merged_dir>` | merged JSONs | `gis/station_locations-wq.geojson` (WGS84) |
| 5a | `basin_co-location.py <gis_dir>` | WQ stations + HYDAT | `gis/colocated_map-basin.json`, `colocated_report-basin.txt`, `basins/{wq,q}/<id>.geojson` |
| 5b | `river_co-location.py <gis_dir>` | WQ stations + HYDAT + GEOGLOWS/HydroRIVERS | `gis/colocated_map-stream.json`, `gis/colocated_stations.geojson` |
| 6 | `build_geojson_from_map.py <map.json>` | a co-location map (basin, stream or harmonized) | `colocated_stations_wq-q.geojson` next to the map |
| 7 | `create_timeseries.py <daily-concentration_X.json> -m <map> -q <q.nc>` | merged JSON + map + xarray Q (`q_cms`, `gauge_id`) | `timeseries/<solute>/<wq_id>.csv` (`Date,Q,Conc,Uncen`) |
| 8 | `run_wrtds.py <timeseries/<solute>>` | station CSVs | `results/<solute>/<id>.csv`, `results/summary_<solute>.json`, `results/report.txt` |

The basin and stream maps are harmonized into a final map outside these scripts (notebooks); step 6 builds the
GeoJSON for any map. Most scripts derive their output location from the input path, so the `data/<date>/`
(or `data/consolidated/<date>/`) folder layout matters: `raw|raw_compiled`, `preprocessed`, `filtered`, `merged`,
`gis`, `timeseries`, `results`.

## Domain notes

- **Variables vs species.** DataStream `CharacteristicName`s ("Nitrate", "Total Phosphorus, mixed forms", ...)
  map to file stems (`nitrate`, `total-phosphorus-mixed-forms`). Merged *species* are `nitrate`
  (= Nitrate + Nitrite, or "Inorganic nitrogen (nitrate and nitrite)"), `total-nitrogen`, `total-phosphorus`,
  `orthophosphate`. The variable dicts are duplicated in `download.py`, `filter.py`, `merge.py` and
  `merge_pulls.py`; keep them in sync when adding a variable.
- **Filtering** (`utils/filters/`): `BaseDataFilter.apply` runs 7 steps (incomplete rows, invalid
  categories/fractions, River/Stream & >= 1980, unit + speciation conversion to mg/L "as N"/"as P", detection-limit
  imputation with station-median fallback, non-positive, outliers > median + 6·IQR). `NitrogenFilter` and
  `PhosphorusFilter` implement the conversions. Documented in `docs/1_Filtering.md` and `docs/2_Merging.md`.
- **Merging** (`merge.py`): daily median per variable, solute combination, then station gates
  (`MIN_OBS = 30`, `MIN_OBS_ABOVE_LIMIT = 30`). `remark == "<"` marks censored values (`Uncen = False` downstream).
- **Station JSON format** (`daily-concentration_<species>.json`): `{location_id: {location_id, name, latitude,
  longitude, crs, species, data_obs_median, data_obs: {YYYY-MM-DD: {val, remark}}}}`. `crs` is one of
  `UNKWN` (treated as WGS84), `WGS84`, `NAD27` (EPSG:4267), `NAD83` (EPSG:4269).
- **WRTDS**: windows 7 yr / 2 lnQ / 0.5 season, WRTDS-K `rho=0.9`. Poor fit = |flux bias| > 10% or SD ratio outside
  0.5–1.5. Loads in kg/day (`Q [m³/s] · C [mg/L] · 86.4`). Results are cached per station and reused on re-runs.

## Spatial / co-location conventions

- Distances and areas are computed in **EPSG:3978** (Canada Atlas Lambert); GeoJSON outputs are written in
  **EPSG:4326**. Always `.to_crs()` on read: files edited in QGIS may be saved in other CRSs (e.g. EPSG:3857).
- IDs: WQ stations use `gauge_id` (DataStream LocationId, numeric string); Q stations use HYDAT `StationNum`
  (e.g. `01CC009`). Co-location maps are JSON `{wq_id: q_id}`; a Q gauge can serve several WQ stations.
- Both co-location methods use `HYDAT_Stations.geojson`, a **5 km** WQ–Q search radius, and exclude
  `05LN002` (`EXCLUDED_Q_STATIONS`, defined in both scripts). For every WQ station all Q stations within 5 km are
  candidates (`utils.spatial.find_candidates`); the closest one that passes the method's test wins.
  - **River**: stations snap to the nearest river link within 5 km, preferring GEOGLOWS over HydroRIVERS
    (`DATASET_PRIORITY`); a pair must share the same dataset and the same `merged_LINKNO` (connected reaches of
    equal Strahler order, `utils.spatial.compute_merged_linkno`; HydroRIVERS uses `ORD_STRA`).
  - **Basin**: delineates both basins with `delineator` and requires >= 95% overlap in both directions. Basins are
    cached in `gis/basins/{wq,q}/` with the requested outlet (`outlet_lat`, `outlet_lon`) and `snap_dist_m`; a
    cached basin is re-delineated if the station moved. Large snap distances are reported, not rejected.
- **Species in GeoJSON/GeoDataFrames are comma-separated strings** (e.g. `"nitrate,orthophosphate"`), never lists:
  lists break GeoDataFrame I/O. Same for `source_files` and the Q station `colocated_id`.
  `build_geojson_from_map.flatten_species` still parses legacy list/array representations.

## To do

Found while reviewing `src/` (2026-11-03). Deferred: current focus is the co-location workflow.

- [ ] `download.py`: `datetime.now(timezone.UTC)` raises `AttributeError` (two places); should be `timezone.utc`.
  `1-download` currently fails at startup.
- [ ] `filter.py`: docstring says `<variable-stem>_observations.csv`, but the code expects `observations_<stem>.csv`.
- [ ] `merge_pulls.py`: usage shows a `merge-pulls` command that is not registered in `pyproject.toml`.
- [ ] Variable/species dicts are duplicated in `download.py`, `filter.py`, `merge.py` and `merge_pulls.py`;
  consider a single shared module.

## Code style

- Standalone argparse CLI scripts with a `main()`; module docstring with purpose, usage and (for pipeline steps)
  author/maintainer metadata. Keep that pattern for new steps.
- Pipeline steps 1–3 log through `utils.logger.ReportLogger` (console + `report.log` in the output dir); later
  steps use `print` and `tqdm(..., ascii=True)`.
- `pathlib.Path` everywhere, constants in UPPER_CASE at module top, f-strings, short `# Step` comments.
