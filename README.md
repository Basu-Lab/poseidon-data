# poseidon-data

Pipeline to build daily nitrogen and phosphorus concentration and load series for Canadian rivers. It downloads
water-quality (WQ) observations from the [DataStream](https://datastream.org) API, filters and merges them into
daily concentration series, co-locates WQ stations with HYDAT streamflow (Q) gauges, and estimates daily and annual
loads with WRTDS and WRTDS-Kalman.

Species: `nitrate` (nitrate + nitrite), `total-nitrogen`, `total-phosphorus` and `orthophosphate`, all in mg/L
"as N" or "as P".

## Installation

Requires Python >= 3.12 and [uv](https://docs.astral.sh/uv/).

```bash
uv sync
```

> **Note:** `wrtds-py` is currently installed from a local checkout at `../wrtds-py` (see `pyproject.toml`). Until it
> is released on PyPI, clone [WRTDS-Py](https://github.com/Basu-Lab/WRTDS-Py) next to this repository before running
> `uv sync`.

## Configuration

Copy `.env.example` to `.env` at the repository root and fill in:

| Variable | Used by | Description |
|----------|---------|-------------|
| `API_KEY` | `1-download` | DataStream API key ([request form](https://docs.google.com/forms/d/1SjPVeblz2QFaghpiBZPZKOVNKXgw5UMnAtJLJS1tQYI)) |
| `EXTERNAL_DATA_DIR` | co-location (steps 5–6) | Folder holding the external datasets below |

External datasets (not included), expected under `EXTERNAL_DATA_DIR`:

```
EXTERNAL_DATA_DIR/
├── HYDAT/polygons/HYDAT_Stations.geojson    # HYDAT streamflow stations
├── GEOGLOWSv2/streams/streams_<VPU>.gpkg    # GEOGLOWS v2 stream network
└── HydroRIVERS/HydroRIVERS_v10_ar.shp       # HydroRIVERS v1.0, Arctic region
```

Basin co-location delineates watersheds with [`delineator`](https://pypi.org/project/delineator/), which downloads
its MERIT-Hydro data (~16 GB) on first use.

## Pipeline

Steps are standalone CLI scripts, run in order. Steps 1–3 are installed as commands; the others are run by path
(e.g. `uv run python src/poseidon_data/run_wrtds.py ...`). Every script prints its options with `--help`.

| # | Command | Output |
|---|---------|--------|
| 1 | `uv run 1-download [--full-pull]` | `data/<date>/raw/{observations,locations,metadata}_<variable>.csv` |
| 1b | `uv run python -m poseidon_data.merge_pulls data/ --run-date <D>` | `data/consolidated/<D>/raw_compiled/` (all pulls, deduplicated) |
| 1c | `uv run python -m poseidon_data.preprocessing.tp <raw_dir>` | `preprocessed/` (filtered-fraction TP moved to orthophosphate) |
| 2 | `uv run 2-filter <raw_dir>/observations_<variable>.csv` | `filtered/observations_<variable>.csv`, `stats_<variable>.json` |
| 3 | `uv run 3-merge <filtered_dir>` | `merged/daily-concentration_<species>.json`, `stats_<species>.json` |
| 4 | `build_geojson_from_merged.py <merged_dir>` | `gis/station-locations_wq.geojson` |
| 5a | `basin_co-location.py <gis_dir>` | `gis/colocation-map_basin.json` (+ report and cached basins) |
| 5b | `river_co-location.py <gis_dir>` | `gis/colocation-map_river.json` |
| 6 | `build_geojson_from_map.py <map.json>` | `colocated-stations_wq-q.geojson` next to the map |
| 7 | `create_timeseries.py <daily-concentration_X.json> -m <map> -q <q.nc>` | `timeseries/<species>/<wq_id>.csv` |
| 8 | `run_wrtds.py <timeseries/<species>>` | `results/<species>/<wq_id>.csv`, `results/summary_<species>.{json,csv}` |
| 9 | `build_publication.py <run_dir>` | `publication/`: `results/` (accepted stations without rejected years, `monthly_loads.csv` with `days_missing_pred` and `days_missing_flow`), `observations.csv`, `sources.csv` |

The basin (5a) and river (5b) maps are harmonized into `gis/colocation-map_final.json` in
`notebooks/compare_colocation.ipynb`; steps 7 and 8 use that final map. Outputs are written relative to the input path, so all steps of a run share one folder:

```
data/consolidated/<date>/
├── raw_compiled/   preprocessed/   filtered/   merged/
├── gis/            timeseries/     results/
└── publication/    published results and compilations (step 9)
```

### Methods in brief

- **Filtering** (step 2): drops incomplete and rejected records, invalid sample fractions, non-river sites and data
  before 1980; converts units and speciation to mg/L as N/P; imputes values below the detection limit; removes
  non-positive values and outliers above the station median + 6·IQR. See [docs/1_Filtering.md](docs/1_Filtering.md).
- **Merging** (step 3): daily median per variable, nitrate + nitrite combination, and station gates of at least 30
  observations, 30 of them above the detection limit. See [docs/2_Merging.md](docs/2_Merging.md).
- **Co-location** (step 5): each WQ station is paired with the closest HYDAT station within 5 km that lies on the
  same river segment (GEOGLOWS v2, falling back to HydroRIVERS) or whose basin overlaps by >= 95% in both directions.
- **Loads** (step 8): WRTDS (windows 7 yr / 2 ln Q / 0.5 season) and WRTDS-K (rho = 0.9). Fits with
  |flux bias| > 10% are rejected (the SD ratio is reported as a metric only). Years where the annual mean WRTDS-K
  concentration reaches the maximum observed concentration are listed in `years_rejected` and get no load. Step 9
  removes the rejected years from the published series.
- **Monthly and annual loads** (steps 8–9): WRTDS gives no prediction where a grid node has too few samples even
  after the windows expand (often at extreme flows), and these days are not extrapolated. A month gets a load only
  when it has > 10 days of valid load predictions (and streamflow), scaled from the available days
  (`mean(Load) * days_in_month`); months with <= 10 valid days are omitted from `results/monthly_loads.csv`. An
  annual load is computed only for non-rejected years with > 9 valid months, scaled from the available monthly loads
  (`mean(monthly_load) * 12`). `days_missing_pred` (all days without a load prediction, including days missing flow)
  and `days_missing_flow` (days without streamflow) are reported per month in `results/monthly_loads.csv` and per
  year as `years_incomplete` and `annual_days_missing_flow` dicts in the summary JSON.

## Repository contents

- `src/poseidon_data/`: pipeline scripts; shared code in `utils/` (filters, variable definitions, spatial helpers).
- `src/poseidon_data/legacy/`: the original filter and merge scripts, kept for reference (not used by the pipeline).
- `docs/`: filtering and merging documentation.

The Zenodo archive also contains the `data/` outputs and the `notebooks/` used for harmonizing the co-location maps,
post-processing the WRTDS results and producing the figures. Neither is tracked in git.

## Credits

Maintainer: Manuel Álvarez Chaves. Original download, filter and merge scripts by Juliane Mai and Meghan McLeod
(DataStream).

## License

GNU General Public License v3.0, see [LICENSE](LICENSE).
