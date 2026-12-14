# poseidon-data

Pipeline that downloads Canadian water-quality (WQ) observations of nitrogen and phosphorus species from the
DataStream API, cleans and merges them into daily concentration series (1980–2025, `River/Stream` only),
co-locates WQ stations with unregulated HYDAT streamflow (Q) gauges, and runs WRTDS / WRTDS-K to estimate
daily, monthly, and annual loads.

Maintainer: Manuel Álvarez Chaves (original scripts by Juliane Mai and Meghan McLeod, DataStream).

## Environment

- Python >= 3.12, managed with `uv` (`uv sync`, `uv run ...`). Package lives in `src/poseidon_data/`.
- `wrtds-py` (`>=1.0.0`) comes from PyPI; `datastream-py` comes from GitHub (`[tool.uv.sources]`).
- `download.py` needs `API_KEY=...` in `.env` at the repo root (DataStream API key).
- External data (not in this repo) lives under `EXTERNAL_DATA_DIR` (`.env`; defaults to
  `/Users/manuel/Projects/basin-factory/data/`), resolved in `utils/paths.py`: HYDAT
  (`HYDAT/polygons/HYDAT_Stations.geojson`), GEOGLOWS v2 streams (`GEOGLOWSv2/streams/streams_<VPU>.gpkg`) and
  HydroRIVERS (`HydroRIVERS/HydroRIVERS_v10_ar.shp`). Optional `PATH_STREAMFLOW_NC` sets the default streamflow
  NetCDF for Step 7 (`create_timeseries.py`).
- `delineator` keeps its MERIT data (~16 GB) in `~/Library/Application Support/delineator` (initialized lazily via
  `get_delineator_config()`).
- Dev tooling (`pytest`, `ruff`) is configured in `pyproject.toml` (`[dependency-groups] dev`). Run
  `uv run pytest` and `uv run ruff check src/ tests/`. Validate changes on real data in a scratch output directory
  (never overwrite `data/` outputs without asking).
- `data/`, `notebooks/`, and `slurm/` are git-ignored; `data/` and `notebooks/` (manuscript figures/tables) are
  included in the Zenodo reproducibility archive.

## Pipeline

All steps are exposed under the unified `poseidon` CLI (`poseidon <subcommand>`, with `1-download`, `2-filter`,
`3-merge` kept as backward-compatible aliases) and every script is an importable module (`python -m poseidon_data.<mod>`).
Convenience pipelines: `poseidon run-wq <run_dir>` (1c → 2 → 3 → 4) and `poseidon run-loads <run_dir>` (7 → 8 → 9).

| # | Subcommand / Module | Input | Output |
|---|---------------------|-------|--------|
| 1 | `poseidon download` (`download.py`) | DataStream API (state-based sync via `manifest.json`; `--full-pull`, `--resume`, `--since`, `--variables`) | `data/<date>/raw/{observations,locations,metadata}_<stem>.csv`, `manifest.json` |
| 1b | `poseidon merge-pulls` (`merge_pulls.py <data_dir> --run-date D`) | all `data/<YYYY-MM-DD>/raw/` pulls (modern & legacy filenames) | `data/consolidated/<D>/raw_compiled/`, DOI-level replacement (newest complete pull wins; retired DOIs retained) |
| 1c | `poseidon preprocess` (`preprocessing/tp.py <raw_or_run_dir>`) | raw/raw_compiled or run dir | `preprocessed/`: filtered-fraction TP observations/locations/metadata moved to Orthophosphate (inputs untouched) |
| 2 | `poseidon filter` (`filter.py <csv_or_run_dir>`) | single observations CSV or run/stage dir + `locations_<stem>.csv` | `filtered/observations_<stem>.csv` + `stats_<stem>.json` |
| 3 | `poseidon merge` (`merge.py <filtered_or_run_dir>`) | filtered CSVs + locations via `RunLayout` (`preprocessed -> raw_compiled -> raw`) | `merged/daily-concentration_<species>.json` (with embedded daily provenance) + `stats_<species>.json` |
| 4 | `poseidon build-wq-geojson` (`build_geojson_from_merged.py <merged_dir>`) | merged JSONs | `gis/station-locations_wq.geojson` (WGS84) |
| 5a | `poseidon colocate-basin` (`basin_colocation.py <gis_dir>`) | WQ stations + unregulated HYDAT | `gis/colocation-map_basin.json`, `colocation-report_basin.{csv,txt}`, `basins/{wq,q}/<id>.geojson` |
| 5b | `poseidon colocate-river` (`river_colocation.py <gis_dir>`) | WQ stations + unregulated HYDAT + GEOGLOWS/HydroRIVERS | `gis/colocation-map_river.json` |
| 5c | `poseidon harmonize-colocation` (`harmonize_colocation.py compare\|apply <gis_dir>`) | basin + river maps (+ `conflicts-resolved.csv`, optional `colocation-map_manual.json`) | `gis/plots/conflicts.csv` (+ review maps) → `gis/colocation-map_final.json` |
| 6 | `poseidon build-map-geojson` (`build_geojson_from_map.py <map.json>`) | a co-location map (basin, river, or final) | `colocated-stations_wq-q.geojson` next to the map |
| 7 | `poseidon create-timeseries` (`create_timeseries.py <merged_json_or_dir>`) | merged JSON(s) + map (defaults to `gis/colocation-map_final.json`) + xarray Q (defaults to `PATH_STREAMFLOW_NC`) | `timeseries/<solute>/<wq_id>.csv` (`Date,Q,Conc,Uncen`) |
| 8 | `poseidon run-wrtds` (`run_wrtds.py <timeseries_path> [-w N] [--force]`) | single CSV, `timeseries/<solute>`, `timeseries/` root, or run dir | `results/<solute>/<id>.csv`, `results/summary_<solute>.{json,csv}`, `results/report.txt` |
| 9 | `poseidon build-publication` (`build_publication.py <run_dir> [--overwrite]`) | `results/`, `merged/`, `gis/colocation-map_final.json`, metadata via `RunLayout` | `publication/`: `results/` (`monthly_loads.csv`, accepted summaries/daily series), `observations.csv`, `sources.csv`, `locations.csv` + post-build integrity check |

Shared utilities in `src/poseidon_data/utils/`: `config.py` (temporal window & CRS/co-location constants),
`layout.py` (`RunLayout` with single source priority `preprocessed -> raw_compiled -> raw`), `logger.py`
(`ReportLogger` keyed by resolved filepath with context-manager cleanup), `paths.py`, `pulls.py` (pull discovery &
atomic manifest I/O), `solutes.py` (shared daily collapse & solute combination), `spatial.py` (unregulated HYDAT
loader, `to_wgs84`, river matching), `variables.py`, and `filters/`.

## Domain notes

- **Variables vs species.** DataStream `CharacteristicName`s ("Nitrate", "Total Phosphorus, mixed forms", ...)
  map to file stems (`nitrate`, `total-phosphorus-mixed-forms`). Merged *species* are `nitrate`
  (= Nitrate + Nitrite, or "Inorganic nitrogen (nitrate and nitrite)"), `total-nitrogen`, `total-phosphorus`,
  `orthophosphate`. Defined once in `utils/variables.py`.
- **Downloads & consolidation** (`download.py`, `merge_pulls.py`): raw pulls remain unfiltered (all water bodies &
  years). `download.py` tracks DOI versions/timestamps/status in `manifest.json`, iterates directly per location
  with `$top` step-down (`5000 -> 1000 -> 250`) and retry backoff before `ActivityStartYear` fallback, and stages
  each DOI atomically. `merge_pulls.py` replaces data at the **DOI level** (newest `"ok"` pull wins per DOI;
  retired DOIs retained and reported) to avoid ghost duplicates from regenerated DataStream observation `Id`s.
- **Filtering** (`filter.py`, `utils/filters/`): `filter.py` joins `MonitoringLocationType` from `locations_<stem>.csv`
  onto observations via `LocationId`. `BaseDataFilter.apply` runs 7 steps: incomplete rows, invalid categories/fractions,
  `River/Stream` & `1980-01-01..2025-12-31`, unit (`mg/L`, `ug/L`, `ug/m3`, `ppm`, `ppb`, `umol/L`, `mmol/L`) +
  speciation (`0.304`, `0.225`, `0.326`) conversion to mg/L "as N"/"as P" (for both values and detection limits),
  detection-limit imputation (setting censored condition on imputed `0.0` rows, station-median fallback with >= 3 limits),
  non-positive, and vectorized outliers (`> median + 6·IQR`). Documented in `docs/1_Filtering.md`.
- **Merging** (`merge.py`, `utils/solutes.py`): vectorized daily median per variable, 3-tier nitrate combination
  (summing available DLs via `min_count=1`), station gates (`MIN_OBS = 30`, `MIN_OBS_ABOVE_LIMIT = 30`,
  `MIN_YEARS_WITH_OBS = 0`), and strict JSON (`allow_nan=False`). Each `data_obs[YYYY-MM-DD]` entry stores
  `{val, remark, num_samples, detection_limit_mg_L, combination_method, dois}`. Documented in `docs/2_Merging.md`.
- **WRTDS** (`run_wrtds.py`, `benchmark_egret.py`): shared `WRTDSConfig` (windows 7 yr / 2 lnQ / 0.5 season,
  WRTDS-K `rho=0.9`, `niter=100`, `seed=42`) and `run_parallel`. Fits use native `verbose=False`. Rejected only
  when `|flux bias| > 10%`; `years_rejected` lists years with annual mean `ConcKalman >= max observed Conc`.
  Monthly loads require `> 10` valid days (`mean(Load) * days_in_month`); annual loads require `> 9` valid months
  (`mean(monthly_load) * 12`). Caching uses `CACHE_VERSION` + `input_sha256` per station (`--force` to override),
  prunes orphaned records/CSVs in directory mode, and flushes summaries atomically in batches + `finally:`.
- **Publication** (`build_publication.py`): reads daily provenance straight from `merged/` (falling back to
  `utils.solutes` on legacy merged JSONs), builds `sources.csv` via `RunLayout` priority (with or without
  `DownloadDate`), builds `locations.csv` and `results/monthly_loads.csv`, and runs `verify_publication()` checking
  date range (`1980-01-01..2025-12-31`), non-null invariants, referential integrity, and unregulated HYDAT compliance.

## Spatial / co-location conventions

- Distances and areas are computed in **EPSG:3978** (Canada Atlas Lambert); GeoJSON outputs are written in
  **EPSG:4326**. Always `.to_crs()` on read.
- **Unregulated HYDAT stations only:** `utils.spatial.load_hydat_stations(..., unregulated_only=True)` strictly
  retains `regulated == False` (including `float64` `0.0` from `pyogrio`; excluding `True`/`1.0` and `null`,
  matching `regulation_status == "natural"`). Used across `basin_colocation.py`, `river_colocation.py`,
  `harmonize_colocation.py`, `build_geojson_from_map.py`, and verified in `build_publication.py`.
- IDs: WQ stations use `gauge_id` (DataStream LocationId, numeric string); Q stations use HYDAT `StationNum`
  (e.g. `01CC009`). Co-location maps are JSON `{wq_id: q_id}`; a Q gauge can serve several WQ stations.
- Both co-location methods use a **5 km** WQ–Q search radius (`utils.spatial.find_candidates`); the closest
  candidate that passes the method's test wins:
  - **River**: snaps to nearest river link within 5 km using R-tree `max_distance` pruning, preferring GEOGLOWS v2
    over HydroRIVERS (`DATASET_PRIORITY`); requires same dataset and same `merged_LINKNO`.
  - **Basin**: delineates both basins with `delineator` (cached atomically in `gis/basins/{wq,q}/`) and requires
    `>= 95%` overlap in both directions; writes both `colocation-report_basin.csv` and `.txt`.
  - **Harmonization**: `poseidon harmonize-colocation compare` generates `gis/plots/conflicts.csv` (carrying forward
    prior decisions only when `(Basin_Q_ID, Stream_Q_ID)` is unchanged) and review maps; `apply` validates resolved
    decisions and manual overrides against unregulated HYDAT gauges and writes sorted `gis/colocation-map_final.json`.
- **Species in GeoJSON/GeoDataFrames are comma-separated strings** (never lists).

## To do

Zenodo v1.0.0 release (reserved DOIs — drafts only, do not publish until packaged):
- Publication Dataset (`publication/` only): `10.5281/zenodo.24760194`
- Full Reproducibility Archive (code + `notebooks/` + raw/intermediate `data/`): `10.5281/zenodo.24760390`
- Related software (`wrtds-py` v1.0.0): `10.5281/zenodo.24545604`

Checklist:
- [ ] Cross link datasets in Zenodo: `isDerivedFrom`, `isSourceOf`, etc.
- [ ] Bump `version = "1.0.0"` in `pyproject.toml` when ready.
- [ ] Add `CITATION.cff` (authors, title, version `1.0.0`, GPL-3.0, GitHub URL, reserved Zenodo DOIs) and link
  it from `README.md`.
- [ ] Tag `v1.0.0` on GitHub (`Basu-Lab/poseidon-data`).
- [ ] Write a packaging script to build clean archives + `SHA256SUMS.txt` + standalone `README.md` for each
  record (excluding `.env`, `.venv`, `.DS_Store`, `__pycache__`):
  - Record 1 (`10.5281/zenodo.24760194`): top-level `README.md`, `locations.csv`, `sources.csv`,
    `observations.csv`, `monthly_loads.csv`, `summary_*.{csv,json}`, `results_<solute>.zip` (4 zips),
    `SHA256SUMS.txt`.
  - Record 2 (`10.5281/zenodo.24760390`): `README.md`, `poseidon-data-v1.0.0.zip` (`git archive v1.0.0`),
    `notebooks.zip`, per-stage `data_*.zip` (raw pulls + `raw_compiled`, `preprocessed`, `filtered`, `merged`,
    `gis`, `timeseries`, `results`; omitting `publication/`), `SHA256SUMS.txt`.
- [ ] Delete the placeholder file in each Zenodo draft, upload the real files (web UI for Record 1; REST API
  with personal access token for Record 2), and cross-link under **Related works** (Record 1 `isDerivedFrom`
  Record 2, Record 2 `isSourceOf` Record 1, both linked to `https://github.com/Basu-Lab/poseidon-data` and
  `10.5281/zenodo.24545604`).
- [ ] Verify file list & checksums, then publish both records (and add the paper DOI under **Related works**
  once accepted).

## Code style

- Standalone argparse CLI scripts with a `main()` (and `build_parser()`), exposed through `poseidon_data.cli`;
  module docstring with purpose, usage and metadata.
- Log via `utils.logger.ReportLogger` where appropriate; use `pathlib.Path` everywhere, UPPER_CASE module constants,
  atomic file writes for manifests/summaries/caches, and `ruff` + `pytest` before committing.
