# poseidon-data

Pipeline that downloads Canadian water-quality (WQ) observations of nitrogen and phosphorus species from the
DataStream API, cleans and merges them into daily concentration series, co-locates WQ stations with HYDAT
streamflow (Q) gauges, and runs WRTDS / WRTDS-K to estimate daily and annual loads.

Maintainer: Manuel Álvarez Chaves (original scripts by Juliane Mai and Meghan McLeod, DataStream).

## Environment

- Python >= 3.12, managed with `uv` (`uv sync`, `uv run ...`). Package lives in `src/poseidon_data/`.
- `wrtds-py` (`>=1.0.0`) comes from PyPI; `datastream-py` comes from GitHub (`[tool.uv.sources]`).
- `download.py` needs `API_KEY=...` in `.env` at the repo root (DataStream API key).
- External data (not in this repo) lives under `EXTERNAL_DATA_DIR` (`.env`; defaults to
  `/Users/manuel/Projects/basin-factory/data/`), resolved in `utils/paths.py`: HYDAT
  (`HYDAT/polygons/HYDAT_Stations.geojson`), GEOGLOWS v2 streams (`GEOGLOWSv2/streams/streams_<VPU>.gpkg`) and
  HydroRIVERS (`HydroRIVERS/HydroRIVERS_v10_ar.shp`). Co-location scripts take these as CLI defaults.
- `delineator` keeps its MERIT data (~16 GB) in `~/Library/Application Support/delineator`.
- No test suite and no linter config. Ruff (`uvx ruff check`) is used ad hoc. Validate changes by running the
  script on real data in a scratch output directory (never overwrite `data/` outputs without asking).
- `data/` and `notebooks/` are git-ignored but are included in the Zenodo archive of the results. `notebooks/`
  harmonizes the co-location maps (`compare_colocation.ipynb` -> `gis/colocation-map_final.json`), post-processes
  WRTDS results and makes the figures.

## Pipeline

Steps run in order, as separate CLI scripts. Only steps 1–3 are registered entry points (`1-download`,
`2-filter`, `3-merge` in `pyproject.toml`). The rest are run by path, e.g. `uv run python src/poseidon_data/river_co-location.py ...`
(the `*_co-location.py` filenames contain hyphens, so `python -m` does not work for them).

| # | Script | Input | Output |
|---|--------|-------|--------|
| 1 | `download.py` | DataStream API (incremental since the newest `data/<date>/` unless `--full-pull`) | `data/<date>/raw/{observations,locations,metadata}_<stem>.csv` |
| 1b | `python -m poseidon_data.merge_pulls <data_dir> --run-date D` | all `data/<date>/raw/` pulls (also legacy file names) | `data/consolidated/<D>/raw_compiled/`, deduplicated by `Id`/`DOI`, newest pull wins |
| 1c | `preprocessing/tp.py <raw_dir>` | raw/raw_compiled dir | `preprocessed/`: filtered-fraction TP observations moved to Orthophosphate (inputs never modified) |
| 2 | `filter.py <observations_<stem>.csv>` | one observations CSV | `<parent>/../filtered/observations_<stem>.csv` + `stats_<stem>.json` |
| 3 | `merge.py <filtered_dir>` | filtered CSVs + locations from `preprocessed/` → `raw/` → `raw_compiled/` | `merged/daily-concentration_<species>.json` + `stats_<species>.json` |
| 4 | `build_geojson_from_merged.py <merged_dir>` | merged JSONs | `gis/station-locations_wq.geojson` (WGS84) |
| 5a | `basin_co-location.py <gis_dir>` | WQ stations + HYDAT | `gis/colocation-map_basin.json`, `colocation-report_basin.txt`, `basins/{wq,q}/<id>.geojson` |
| 5b | `river_co-location.py <gis_dir>` | WQ stations + HYDAT + GEOGLOWS/HydroRIVERS | `gis/colocation-map_river.json` |
| 6 | `build_geojson_from_map.py <map.json>` | a co-location map (basin, stream or harmonized) | `colocated-stations_wq-q.geojson` next to the map |
| 7 | `create_timeseries.py <daily-concentration_X.json> -m <map> -q <q.nc>` | merged JSON + map + xarray Q (`q_cms`, `gauge_id`) | `timeseries/<solute>/<wq_id>.csv` (`Date,Q,Conc,Uncen`) |
| 8 | `run_wrtds.py <timeseries/<solute>> [-w N]` | station CSVs (or one `<id>.csv`: always re-fitted, overwrites its record); `-w` fits stations in parallel | `results/<solute>/<id>.csv`, `results/summary_<solute>.{json,csv}` (CSV without per-year dicts), `results/report.txt` |
| 9 | `build_publication.py <run_dir> [-o OUT] [--overwrite]` | `results/`, `merged/`, `filtered/`, `gis/colocation-map_final.json`, metadata in `raw_compiled/`/`raw/`/`preprocessed/` | `publication/`: `results/` of accepted stations with valid monthly loads, without `years_rejected`, and `results/monthly_loads.csv` (`days_missing_pred`, `days_missing_flow`); `observations.csv`, `sources.csv`, `locations.csv` |

The basin and stream maps are harmonized into a final map outside these scripts (notebooks); step 6 builds the
GeoJSON for any map. Most scripts derive their output location from the input path, so the `data/<date>/`
(or `data/consolidated/<date>/`) folder layout matters: `raw|raw_compiled`, `preprocessed`, `filtered`, `merged`,
`gis`, `timeseries`, `results`, `publication`.

## Domain notes

- **Variables vs species.** DataStream `CharacteristicName`s ("Nitrate", "Total Phosphorus, mixed forms", ...)
  map to file stems (`nitrate`, `total-phosphorus-mixed-forms`). Merged *species* are `nitrate`
  (= Nitrate + Nitrite, or "Inorganic nitrogen (nitrate and nitrite)"), `total-nitrogen`, `total-phosphorus`,
  `orthophosphate`. Variables, the downloaded subset and species are defined once in `utils/variables.py`
  (used by `download.py`, `merge_pulls.py`, `filter.py`, `merge.py`); legacy pull file names are derived from it.
- **Filtering** (`utils/filters/`): `BaseDataFilter.apply` runs 7 steps (incomplete rows, invalid
  categories/fractions, River/Stream & >= 1980, unit + speciation conversion to mg/L "as N"/"as P", detection-limit
  imputation with station-median fallback, non-positive, outliers > median + 6·IQR). `NitrogenFilter` and
  `PhosphorusFilter` implement the conversions. Documented in `docs/1_Filtering.md` and `docs/2_Merging.md`.
- **Merging** (`merge.py`): daily median per variable, solute combination, then station gates
  (`MIN_OBS = 30`, `MIN_OBS_ABOVE_LIMIT = 30`). `remark == "<"` marks censored values (`Uncen = False` downstream).
- **Station JSON format** (`daily-concentration_<species>.json`): `{location_id: {location_id, name, latitude,
  longitude, crs, species, data_obs_median, data_obs: {YYYY-MM-DD: {val, remark}}}}`. `crs` is one of
  `UNKWN` (treated as WGS84), `WGS84`, `NAD27` (EPSG:4267), `NAD83` (EPSG:4269).
- **WRTDS**: windows 7 yr / 2 lnQ / 0.5 season, WRTDS-K `rho=0.9`. A fit is `rejected` only when |flux bias| > 10%
  (`status_note` gives the reason); `d_ratio` (SD ratio) is a metric only. A fit with no predictions at the
  observation dates (flux bias undefined, typical of sparse stations where every grid node is NaN) is discarded as an
  error and its stale record/CSV removed. `years_record` (and the trimmed daily output) spans the years of the WQ
  samples with concurrent Q. `years_rejected` (comma-separated) lists
  years whose mean ConcKalman >= max observed Conc; they get no monthly or annual load.
  Monthly loads (`compute_monthly_loads`, shared with `build_publication.py`) require > 10 days with a valid load
  prediction (and streamflow) and are scaled to the full month (`mean(Load) * days_in_month`); months with <= 10 valid
  days are omitted. `days_missing_pred` counts all days in the month without a load prediction (including days missing
  flow, so `days_missing_pred >= days_missing_flow`), and `days_missing_flow` counts days without streamflow.
  Annual loads (`compute_annual_loads`) require > 9 valid months in a non-rejected year and are scaled to 12 months
  (`mean(monthly_load) * 12`). Per-year missing-day counts are stored as dicts with the same year keys as
  `annual_load_kg` (including 0s): `years_incomplete` (calendar-year days without a load prediction) and
  `annual_days_missing_flow` (calendar-year days without streamflow). `num_obs`/`num_uncen` count the
  WQ samples with concurrent Q used in the fit; `median_obs_per_year` uses all samples. Loads in kg/day (`Q [m³/s] · C [mg/L] · 86.4`). Diagnostics report `d_fluxbias` (WRTDS), `d_ratio` (WRTDS-K), linear-space concentration RMSE (`rmse_base`, `rmse_kalman`, mg/L), and log-space R² on concentration and flux (`r2_conc_base`, `r2_flux_base` using `yHat`, and `r2_conc_kalman`, `r2_flux_kalman` using `ln(ConcKalman)`). Results are cached
  per station and reused on re-runs (records without dict `years_incomplete`, without `annual_days_missing_flow`, without `r2_flux_base`, or with a null `d_fluxbias` are re-fitted). Parallel workers only fit and return records; the main
  process writes the summary (sorted by ID) and report. `--no-expansion` keeps the
  windows fixed instead of expanding them at sparse grid nodes (those nodes are NaN) and writes to
  `results_no-expansion/` so the cached default results are not reused.
- **Publication** (`build_publication.py`): `observations.csv` takes values/censoring from `merged/` and the number
  of samples, detection limit, `combination_method` and DOIs per day from `filtered/` (mirrors
  `merge.combine_solutes`, so keep both in sync). `sources.csv` lists only DOIs that contribute to it.
  `results/monthly_loads.csv` is built with `run_wrtds.compute_monthly_loads` (after removing `years_rejected`).
  `run_wrtds.write_summary` leaves every `annual_*` field and `years_incomplete` out of the summary CSV.

## Spatial / co-location conventions

- Distances and areas are computed in **EPSG:3978** (Canada Atlas Lambert); GeoJSON outputs are written in
  **EPSG:4326**. Always `.to_crs()` on read: files edited in QGIS may be saved in other CRSs (e.g. EPSG:3857).
- IDs: WQ stations use `gauge_id` (DataStream LocationId, numeric string); Q stations use HYDAT `StationNum`
  (e.g. `01CC009`). Co-location maps are JSON `{wq_id: q_id}`; a Q gauge can serve several WQ stations.
- Both co-location methods use `HYDAT_Stations.geojson` (no Q stations excluded) and a **5 km** WQ–Q search
  radius. For every WQ station all Q stations within 5 km are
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

- Standalone argparse CLI scripts with a `main()`; module docstring with purpose, usage and (for pipeline steps)
  author/maintainer metadata. Keep that pattern for new steps.
- Pipeline steps 1–3 log through `utils.logger.ReportLogger` (console + `report.log` in the output dir); later
  steps use `print` and `tqdm(..., ascii=True)`.
- `pathlib.Path` everywhere, constants in UPPER_CASE at module top, f-strings, short `# Step` comments.
