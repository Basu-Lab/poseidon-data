# poseidon-data

Pipeline to build daily nitrogen and phosphorus concentration and load series for Canadian rivers (1980–2025). It downloads water-quality (WQ) observations from the [DataStream](https://datastream.org) API, filters and merges them into daily concentration series, co-locates WQ stations with unregulated HYDAT streamflow (Q) gauges, and estimates daily, monthly, and annual loads with WRTDS and WRTDS-Kalman.

Species: `nitrate` (nitrate + nitrite), `total-nitrogen`, `total-phosphorus`, and `orthophosphate`, all in mg/L "as N" or "as P".

## Installation

Requires Python >= 3.12 and [uv](https://docs.astral.sh/uv/).

```bash
uv sync
```

## Configuration

Copy `.env.example` to `.env` at the repository root and fill in:

| Variable | Used by | Description |
|----------|---------|-------------|
| `API_KEY` | `poseidon download` / `1-download` | DataStream API key ([request form](https://docs.google.com/forms/d/1SjPVeblz2QFaghpiBZPZKOVNKXgw5UMnAtJLJS1tQYI)) |
| `EXTERNAL_DATA_DIR` | co-location & publication (steps 5–6, 9) | Folder holding the external datasets below |
| `PATH_STREAMFLOW_NC` | `poseidon create-timeseries` (step 7, optional) | Default xarray NetCDF streamflow dataset (`q_cms`, `gauge_id`) |

External datasets (not included), expected under `EXTERNAL_DATA_DIR`:

```
EXTERNAL_DATA_DIR/
├── HYDAT/polygons/HYDAT_Stations.geojson    # HYDAT streamflow stations (with `regulated` field)
├── GEOGLOWSv2/streams/streams_<VPU>.gpkg    # GEOGLOWS v2 stream network
└── HydroRIVERS/HydroRIVERS_v10_ar.shp       # HydroRIVERS v1.0, Arctic region
```

Basin co-location delineates watersheds with [`delineator`](https://pypi.org/project/delineator/), which downloads its MERIT-Hydro data (~16 GB) on first use.

## Pipeline

All pipeline steps are available under the unified **`poseidon`** CLI (legacy aliases `1-download`, `2-filter`, `3-merge` remain installed). Every subcommand prints its options with `--help`.

| # | Command | Output |
|---|---------|--------|
| 1 | `uv run poseidon download [--full-pull] [--resume]` | `data/<date>/raw/{observations,locations,metadata}_<var>.csv`, `manifest.json` |
| 1b | `uv run poseidon merge-pulls data/ --run-date <D>` | `data/consolidated/<D>/raw_compiled/` (DOI-level replacement, retired DOIs retained) |
| 1c | `uv run poseidon preprocess <run_or_raw_dir>` | `preprocessed/` (filtered-fraction TP moved to orthophosphate) |
| 2 | `uv run poseidon filter <csv_or_run_dir>` | `filtered/observations_<var>.csv`, `stats_<var>.json` |
| 3 | `uv run poseidon merge <filtered_or_run_dir>` | `merged/daily-concentration_<species>.json`, `stats_<species>.json` |
| 4 | `uv run poseidon build-wq-geojson <merged_or_run_dir>` | `gis/station-locations_wq.geojson` |
| 5a | `uv run poseidon colocate-basin <gis_dir>` | `gis/colocation-map_basin.json`, `colocation-report_basin.{csv,txt}`, `basins/{wq,q}/` |
| 5b | `uv run poseidon colocate-river <gis_dir>` | `gis/colocation-map_river.json` |
| 5c | `uv run poseidon harmonize-colocation compare\|apply <gis_dir>` | `gis/plots/conflicts.csv` (+ review maps) → `gis/colocation-map_final.json` |
| 6 | `uv run poseidon build-map-geojson <map.json>` | `colocated-stations_wq-q.geojson` next to the map |
| 7 | `uv run poseidon create-timeseries <merged_json_or_dir> [-m <map>] [-q <q.nc>]` | `timeseries/<species>/<wq_id>.csv` |
| 8 | `uv run poseidon run-wrtds <timeseries_path> [-w N]` | `results/<species>/<wq_id>.csv`, `results/summary_<species>.{json,csv}` |
| 9 | `uv run poseidon build-publication <run_dir> [--overwrite]` | `publication/`: `results/` (`monthly_loads.csv`, accepted summaries/daily series), `observations.csv`, `sources.csv`, `locations.csv` |

Convenience multi-step pipelines:
- `uv run poseidon run-wq <run_dir>` runs steps **1c → 2 → 3 → 4**.
- `uv run poseidon run-loads <run_dir> [-q <q.nc>] [-w N] [--overwrite]` runs steps **7 → 8 → 9**.

### End-to-end walkthrough (after a new raw pull)

```bash
RUN_DATE=2026-12-15
RUN_DIR=data/consolidated/$RUN_DATE

# 1. Consolidate all raw pulls into raw_compiled/ (DOI-level replacement)
uv run poseidon merge-pulls data/ --run-date $RUN_DATE

# 2. Preprocess (TP -> OP), filter (River/Stream, 1980-2025), merge, and build WQ GeoJSON
uv run poseidon run-wq $RUN_DIR

# 3. Co-locate with unregulated HYDAT gauges (optional: copy cached basins/ from a prior run)
# cp -R data/consolidated/<prev_date>/gis/basins $RUN_DIR/gis/basins
uv run poseidon colocate-basin $RUN_DIR/gis
uv run poseidon colocate-river $RUN_DIR/gis

# 4. Compare maps, carry forward unchanged prior decisions, review conflicts, and build final map
uv run poseidon harmonize-colocation compare $RUN_DIR/gis \
  --prior-resolved data/consolidated/<prev_date>/gis/plots/conflicts-resolved.csv
# Fill in 'Decision (b/s/n)' in $RUN_DIR/gis/plots/conflicts.csv and save as conflicts-resolved.csv
uv run poseidon harmonize-colocation apply $RUN_DIR/gis
uv run poseidon build-map-geojson $RUN_DIR/gis/colocation-map_final.json

# 5. Export time series, fit WRTDS / WRTDS-K, and build verified publication/ dataset
uv run poseidon run-loads $RUN_DIR -w 8 --overwrite
```

All steps of a run share one folder layout (`RunLayout`):

```
data/consolidated/<date>/
├── raw_compiled/   preprocessed/   filtered/   merged/
├── gis/            timeseries/     results/
└── publication/    published results and compilations (step 9)
```

### Methods in brief

- **Downloads & consolidation** (steps 1–1b): state-based incremental sync via `manifest.json` (diffing `Version`, `PublishedTimestamp`, and failed/partial retries). Raw pulls remain unfiltered across all water bodies and years. `merge-pulls` performs **DOI-level replacement** (newest complete pull wins per DOI) so regenerated DataStream observation IDs never create duplicates, while retaining retired DOIs.
- **Filtering** (step 2): joins `MonitoringLocationType` from `locations_<var>.csv` to keep strictly `River/Stream`; restricts dates to **`1980-01-01`..`2025-12-31`**; converts units (including `umol/L` and `mmol/L`) and speciation to mg/L as N/P; imputes censored and zero values (marking imputed zeros as censored); removes non-positive values and outliers above station median + 6·IQR. See [docs/1_Filtering.md](docs/1_Filtering.md).
- **Merging** (step 3): vectorized daily median per variable, 3-tier nitrate + nitrite combination, embedded daily provenance (`num_samples`, `detection_limit_mg_L`, `combination_method`, `dois`), and station gates of at least 30 observations with at least 30 above the detection limit. See [docs/2_Merging.md](docs/2_Merging.md).
- **Co-location** (step 5): filters HYDAT to **unregulated gauges only** (`regulated == False`, excluding regulated and unknown gauges). Pairs each WQ station with the closest unregulated HYDAT gauge within 5 km on the same river segment (GEOGLOWS v2, falling back to HydroRIVERS) or whose watershed overlaps by >= 95% in both directions. Conflicts are reviewed and harmonized into `gis/colocation-map_final.json` via `poseidon harmonize-colocation`.
- **Loads** (steps 8–9): WRTDS (windows 7 yr / 2 ln Q / 0.5 season) and WRTDS-K (rho = 0.9). Fits with `|flux bias| > 10%` are rejected; years where annual mean `ConcKalman >= max observed Conc` are listed in `years_rejected` and stripped in step 9. Monthly loads require > 10 valid days (`mean(Load) * days_in_month`); annual loads require > 9 valid months (`mean(monthly_load) * 12`). Step 9 runs automated post-build integrity checks (temporal bounds, non-null invariants, referential integrity, and unregulated HYDAT compliance).

## Testing & Linting

```bash
uv run pytest
uv run ruff check src/ tests/
```

## Repository contents

- `src/poseidon_data/`: pipeline scripts, unified CLI (`cli.py`), and shared helpers in `utils/` (`config.py`, `layout.py`, `logger.py`, `paths.py`, `pulls.py`, `solutes.py`, `spatial.py`, `variables.py`, `filters/`).
- `src/poseidon_data/legacy/`: original filter and merge scripts, kept for reference.
- `tests/`: synthetic unit test suite covering all pipeline stages.
- `docs/`: filtering and merging documentation.

## Credits

Maintainer: Manuel Álvarez Chaves. Original download, filter and merge scripts by Juliane Mai and Meghan McLeod (DataStream).

## License

GNU General Public License v3.0, see [LICENSE](LICENSE).
