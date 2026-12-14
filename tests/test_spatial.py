"""Tests for Phase 5: spatial utils, unregulated HYDAT filter, GeoJSON builders, and co-location."""

import json
import math
from pathlib import Path

import geopandas as gpd
import pandas as pd
import pytest
from shapely.geometry import LineString, Point, Polygon

from poseidon_data import (
    basin_colocation,
    build_geojson_from_map,
    build_geojson_from_merged,
    harmonize_colocation,
    river_colocation,
)
from poseidon_data.utils.config import EPSG_CANADA, EPSG_WGS84
from poseidon_data.utils.spatial import (
    attach_nearest_link,
    colocate_and_filter,
    compute_merged_linkno,
    detect_river_dataset,
    find_candidates,
    load_hydat_stations,
    to_wgs84,
)


def _write_hydat_geojson(path: Path, rows: list[dict]) -> Path:
    gdf = gpd.GeoDataFrame(
        rows,
        geometry=[Point(r["lon"], r["lat"]) for r in rows],
        crs=EPSG_WGS84,
    ).drop(columns=["lon", "lat"])
    gdf.to_file(path, driver="GeoJSON")
    return path


class TestLoadHydatStations:
    def test_filters_strictly_to_unregulated_false(self, tmp_path: Path, capsys) -> None:
        hydat_path = _write_hydat_geojson(
            tmp_path / "HYDAT_Stations.geojson",
            [
                {
                    "StationNum": "01AA001",
                    "NameNom": "Natural Creek",
                    "Status": "Active",
                    "regulated": False,
                    "regulated_status": "natural",
                    "lon": -75.0,
                    "lat": 45.0,
                },
                {
                    "StationNum": "01AA002",
                    "NameNom": "Dammed River",
                    "Status": "Active",
                    "regulated": True,
                    "regulated_status": "regulated",
                    "lon": -75.01,
                    "lat": 45.0,
                },
                {
                    "StationNum": "01AA003",
                    "NameNom": "Unknown Brook",
                    "Status": "Active",
                    "regulated": None,
                    "regulated_status": None,
                    "lon": -75.02,
                    "lat": 45.0,
                },
            ],
        )

        unreg = load_hydat_stations(hydat_path, crs=EPSG_WGS84, unregulated_only=True)
        assert unreg["StationNum"].tolist() == ["01AA001"]
        captured = capsys.readouterr().out
        assert "retained 1 unregulated" in captured
        assert "excluded 1 regulated=True and 1 regulated=null" in captured

        all_q = load_hydat_stations(hydat_path, crs=EPSG_WGS84, unregulated_only=False)
        assert len(all_q) == 3

    def test_handles_float64_regulated_and_gauge_id_collision(self, tmp_path: Path) -> None:
        # Mimic real pyogrio output on HYDAT_Stations.geojson:
        # regulated is float64 (0.0 / 1.0 / NaN), column is 'regulation_status',
        # and HYDAT also carries a 'gauge_id' column alongside 'StationNum'.
        hydat_path = _write_hydat_geojson(
            tmp_path / "HYDAT_real_schema.geojson",
            [
                {
                    "gauge_id": "01AA001",
                    "StationNum": "01AA001",
                    "NameNom": "Natural Creek",
                    "regulated": 0.0,
                    "regulation_status": "natural",
                    "lon": -75.0,
                    "lat": 45.0,
                },
                {
                    "gauge_id": "01AA002",
                    "StationNum": "01AA002",
                    "NameNom": "Regulated River",
                    "regulated": 1.0,
                    "regulation_status": "regulated",
                    "lon": -75.001,
                    "lat": 45.0,
                },
                {
                    "gauge_id": "01AA003",
                    "StationNum": "01AA003",
                    "NameNom": "Unknown Brook",
                    "regulated": float("nan"),
                    "regulation_status": None,
                    "lon": -75.002,
                    "lat": 45.0,
                },
            ],
        )

        unreg = load_hydat_stations(hydat_path, crs=EPSG_CANADA, unregulated_only=True)
        assert unreg["StationNum"].tolist() == ["01AA001"]

        wq = gpd.GeoDataFrame(
            [{"gauge_id": "W1"}],
            geometry=[Point(-75.0, 45.0)],
            crs=EPSG_WGS84,
        ).to_crs(EPSG_CANADA)
        cands = find_candidates(wq, unreg, max_distance=5000)
        assert "gauge_id" in cands.columns
        assert cands["gauge_id"].tolist() == ["W1"]
        assert cands["StationNum"].tolist() == ["01AA001"]

    def test_warns_on_regulated_status_discrepancy(self, tmp_path: Path, capsys) -> None:
        hydat_path = _write_hydat_geojson(
            tmp_path / "HYDAT_Stations.geojson",
            [
                {
                    "StationNum": "01AA001",
                    "NameNom": "Mismatch Gauge",
                    "regulated": False,
                    "regulated_status": "regulated",
                    "lon": -75.0,
                    "lat": 45.0,
                }
            ],
        )
        unreg = load_hydat_stations(hydat_path, unregulated_only=True)
        assert len(unreg) == 1
        assert "discrepancy" in capsys.readouterr().out.lower()

    def test_missing_regulated_column_raises(self, tmp_path: Path) -> None:
        hydat_path = _write_hydat_geojson(
            tmp_path / "HYDAT_no_reg.geojson",
            [{"StationNum": "01AA001", "NameNom": "Gauge", "lon": -75.0, "lat": 45.0}],
        )
        with pytest.raises(KeyError, match="regulated"):
            load_hydat_stations(hydat_path, unregulated_only=True)


class TestCRSAndRiverSpatialHelpers:
    def test_to_wgs84_handles_aliases_none_and_non_finite(self) -> None:
        assert to_wgs84(45.5, -75.5, "WGS84") == (-75.5, 45.5)
        assert to_wgs84(45.5, -75.5, "UNKWN") == (-75.5, 45.5)
        assert to_wgs84(45.5, -75.5, None) == (-75.5, 45.5)
        assert to_wgs84(45.5, -75.5, float("nan")) == (-75.5, 45.5)

        lon83, lat83 = to_wgs84(45.5, -75.5, "NAD83")
        assert lon83 == pytest.approx(-75.5, abs=1e-4)
        assert lat83 == pytest.approx(45.5, abs=1e-4)

        lon27, lat27 = to_wgs84(45.5, -75.5, "NAD27")
        assert math.isfinite(lon27) and math.isfinite(lat27)

        with pytest.raises(ValueError, match="Non-finite"):
            to_wgs84(float("nan"), -75.5, "WGS84")

    def test_compute_merged_linkno_does_not_mutate_and_merges_same_order(self) -> None:
        rivers = gpd.GeoDataFrame(
            {
                "LINKNO": [10, 20, 30],
                "DSLINKNO": [20, 30, 99],
                "strmOrder": [2, 2, 3],
            },
            geometry=[
                LineString([(0, 0), (100, 0)]),
                LineString([(100, 0), (200, 0)]),
                LineString([(200, 0), (300, 0)]),
            ],
            crs=EPSG_CANADA,
        )
        orig_cols = list(rivers.columns)
        assert detect_river_dataset(rivers) == "GEOGLOWSv2"

        merged = compute_merged_linkno(rivers, "GEOGLOWSv2")
        # Original input GeoDataFrame must remain untouched
        assert list(rivers.columns) == orig_cols
        assert "merged_LINKNO" not in rivers.columns

        merged_idx = merged.set_index("LINKNO")["merged_LINKNO"]
        assert merged_idx[10] == merged_idx[20] == 10
        assert merged_idx[30] == 30

    def test_attach_nearest_link_and_colocate_and_filter(self) -> None:
        rivers = gpd.GeoDataFrame(
            {
                "LINKNO": [10, 30],
                "DSLINKNO": [99, 99],
                "strmOrder": [2, 3],
                "merged_LINKNO": [10, 30],
            },
            geometry=[
                LineString([(0, 0), (1000, 0)]),
                LineString([(0, 8000), (1000, 8000)]),
            ],
            crs=EPSG_CANADA,
        )
        wq = gpd.GeoDataFrame(
            {"gauge_id": ["W1", "W2"]},
            geometry=[Point(100, 50), Point(100, 20000)],
            crs=EPSG_CANADA,
        )
        q = gpd.GeoDataFrame(
            {"StationNum": ["Q1", "Q2"]},
            geometry=[Point(500, 50), Point(500, 8050)],
            crs=EPSG_CANADA,
        )

        wq_snapped = attach_nearest_link(wq, rivers, max_distance=1000)
        assert wq_snapped.loc[wq_snapped["gauge_id"] == "W1", "merged_LINKNO"].iloc[0] == 10
        assert pd.isna(wq_snapped.loc[wq_snapped["gauge_id"] == "W2", "merged_LINKNO"].iloc[0])

        wq_ready = wq_snapped.dropna(subset=["merged_LINKNO"]).rename(
            columns={"merged_LINKNO": "merged_LINKNO_WQ"}
        )
        wq_ready["river_dataset"] = "GEOGLOWSv2"
        q_ready = attach_nearest_link(q, rivers, max_distance=1000).rename(
            columns={"merged_LINKNO": "merged_LINKNO_Q"}
        )
        q_ready["river_dataset"] = "GEOGLOWSv2"

        cands = find_candidates(wq_ready, q_ready, max_distance=1000)
        assert len(cands) == 1
        coloc = colocate_and_filter(wq_ready, q_ready, max_distance=1000)
        assert coloc["gauge_id"].tolist() == ["W1"]
        assert coloc["StationNum"].tolist() == ["Q1"]


class TestGeoJSONBuilders:
    def test_build_wq_and_colocated_geojson(self, tmp_path: Path) -> None:
        run_dir = tmp_path / "2026-12-14"
        merged_dir = run_dir / "merged"
        merged_dir.mkdir(parents=True)

        (merged_dir / "daily-concentration_nitrate.json").write_text(
            json.dumps(
                {
                    "101": {
                        "location_id": "101",
                        "name": "River A",
                        "latitude": 45.0,
                        "longitude": -75.0,
                        "crs": None,
                        "species": "nitrate",
                        "data_obs": {},
                    },
                    "102": {
                        "location_id": "102",
                        "name": "Bad Coords",
                        "latitude": None,
                        "longitude": -75.0,
                        "crs": "WGS84",
                        "species": "nitrate",
                        "data_obs": {},
                    },
                }
            ),
            encoding="utf-8",
        )
        (merged_dir / "daily-concentration_orthophosphate.json").write_text(
            json.dumps(
                {
                    "101": {
                        "location_id": "101",
                        "name": "River A",
                        "latitude": 45.0,
                        "longitude": -75.0,
                        "crs": "WGS84",
                        "species": "orthophosphate",
                        "data_obs": {},
                    }
                }
            ),
            encoding="utf-8",
        )

        wq_geojson = build_geojson_from_merged.build_wq_geojson(merged_dir)
        gdf_wq = gpd.read_file(wq_geojson)
        assert len(gdf_wq) == 1
        assert gdf_wq["gauge_id"].iloc[0] == "101"
        assert gdf_wq["species"].iloc[0] == "nitrate,orthophosphate"
        assert gdf_wq["num_solutes"].iloc[0] == 2

        hydat_path = _write_hydat_geojson(
            tmp_path / "HYDAT.geojson",
            [
                {
                    "StationNum": "01AA001",
                    "NameNom": "Natural Gauge",
                    "Status": "Active",
                    "regulated": False,
                    "regulated_status": "natural",
                    "lon": -75.001,
                    "lat": 45.0,
                }
            ],
        )

        # Non-empty map
        map_path = run_dir / "gis" / "colocation-map_final.json"
        map_path.write_text(json.dumps({"101": "01AA001"}), encoding="utf-8")
        out_coloc = build_geojson_from_map.build_colocated_geojson(
            map_path, path_q=hydat_path
        )
        gdf_coloc = gpd.read_file(out_coloc)
        assert set(gdf_coloc["type"]) == {"WQ", "Q"}

        # Empty map must not crash with KeyError
        empty_map = run_dir / "gis" / "colocation-map_empty.json"
        empty_map.write_text("{}", encoding="utf-8")
        out_empty = build_geojson_from_map.build_colocated_geojson(
            empty_map, path_q=hydat_path, path_output=run_dir / "gis" / "empty.geojson"
        )
        assert len(gpd.read_file(out_empty)) == 0


class TestBasinAndRiverColocation:
    def test_basin_colocation_filters_unregulated_and_handles_legacy_cache(
        self, tmp_path: Path
    ) -> None:
        gis_dir = tmp_path / "gis"
        gis_dir.mkdir(parents=True)

        gpd.GeoDataFrame(
            [{"gauge_id": "W1", "name": "River W1", "species": "nitrate"}],
            geometry=[Point(-75.0, 45.0)],
            crs=EPSG_WGS84,
        ).to_file(gis_dir / "station-locations_wq.geojson", driver="GeoJSON")

        # Q_REG is closer (at exact same point) but regulated=True -> MUST be excluded!
        # Q_UNREG is ~100m away and regulated=False -> MUST be selected!
        hydat_path = _write_hydat_geojson(
            tmp_path / "HYDAT.geojson",
            [
                {
                    "StationNum": "Q_REG",
                    "NameNom": "Regulated Gauge",
                    "regulated": True,
                    "regulated_status": "regulated",
                    "lon": -75.0,
                    "lat": 45.0,
                },
                {
                    "StationNum": "Q_UNREG",
                    "NameNom": "Natural Gauge",
                    "regulated": False,
                    "regulated_status": "natural",
                    "lon": -75.001,
                    "lat": 45.0,
                },
            ],
        )

        # Pre-seed a legacy cached WQ basin WITHOUT snap_dist_m to test graceful fallback
        wq_cache_dir = gis_dir / "basins" / "wq"
        wq_cache_dir.mkdir(parents=True)
        shared_poly = Polygon(
            [(-75.1, 44.9), (-74.9, 44.9), (-74.9, 45.1), (-75.1, 45.1)]
        )
        gpd.GeoDataFrame(
            [{"outlet_lat": 45.0, "outlet_lon": -75.0}],
            geometry=[shared_poly],
            crs=EPSG_WGS84,
        ).to_file(wq_cache_dir / "W1.geojson", driver="GeoJSON")

        def fake_delineate(lat: float, lon: float) -> gpd.GeoDataFrame:
            return gpd.GeoDataFrame(
                [{"outlet_lat": lat, "outlet_lon": lon, "snap_dist_m": 42.0}],
                geometry=[shared_poly],
                crs=EPSG_WGS84,
            )

        pairs = basin_colocation.run_basin_colocation(
            gis_dir,
            q_stations_path=hydat_path,
            delineate_fn=fake_delineate,
            show_progress=False,
        )
        assert pairs == {"W1": "Q_UNREG"}
        assert (gis_dir / "colocation-report_basin.csv").is_file()
        assert (gis_dir / "colocation-report_basin.txt").is_file()
        df_rep = pd.read_csv(gis_dir / "colocation-report_basin.csv")
        assert df_rep["q_id"].tolist() == ["Q_UNREG"]
        assert bool(df_rep["passes"].iloc[0]) is True

    def test_river_colocation_filters_unregulated_and_prefers_geoglows(
        self, tmp_path: Path
    ) -> None:
        gis_dir = tmp_path / "gis"
        geoglows_dir = tmp_path / "streams"
        gis_dir.mkdir(parents=True)
        geoglows_dir.mkdir(parents=True)

        gpd.GeoDataFrame(
            [{"gauge_id": "W1", "name": "River W1", "species": "nitrate"}],
            geometry=[Point(-75.0, 45.0)],
            crs=EPSG_WGS84,
        ).to_file(gis_dir / "station-locations_wq.geojson", driver="GeoJSON")

        hydat_path = _write_hydat_geojson(
            tmp_path / "HYDAT.geojson",
            [
                {
                    "StationNum": "Q_REG",
                    "NameNom": "Regulated Gauge",
                    "regulated": True,
                    "regulated_status": "regulated",
                    "lon": -75.0,
                    "lat": 45.0,
                },
                {
                    "StationNum": "Q_NAT",
                    "NameNom": "Natural Gauge",
                    "regulated": False,
                    "regulated_status": "natural",
                    "lon": -75.002,
                    "lat": 45.0,
                },
            ],
        )

        # Synthetic GEOGLOWS file in a directory NOT named 'GEOGLOWSv2' (tests column detection!)
        gpd.GeoDataFrame(
            {"LINKNO": [100], "DSLINKNO": [200], "strmOrder": [3]},
            geometry=[LineString([(-75.05, 45.0), (-74.95, 45.0)])],
            crs=EPSG_WGS84,
        ).to_file(geoglows_dir / "streams_test.gpkg", driver="GPKG")

        coloc = river_colocation.run_river_colocation(
            gis_dir,
            q_stations_path=hydat_path,
            geoglows_dir=geoglows_dir,
            hydrorivers_path=None,
            sensitivity=True,
            show_progress=False,
        )
        assert coloc == {"W1": "Q_NAT"}


class TestHarmonizeColocation:
    def test_compare_carry_forward_and_apply_with_unregulated_validation(
        self, tmp_path: Path
    ) -> None:
        gis_dir = tmp_path / "gis"
        gis_dir.mkdir(parents=True)

        gpd.GeoDataFrame(
            [
                {"gauge_id": "W1", "species": "nitrate,total-phosphorus"},
                {"gauge_id": "W2", "species": "nitrate"},
                {"gauge_id": "W3", "species": "total-phosphorus"},
                {"gauge_id": "W4", "species": "orthophosphate"},
            ],
            geometry=[Point(-75, 45), Point(-75.1, 45), Point(-75.2, 45), Point(-75.3, 45)],
            crs=EPSG_WGS84,
        ).to_file(gis_dir / "station-locations_wq.geojson", driver="GeoJSON")

        hydat_path = _write_hydat_geojson(
            tmp_path / "HYDAT.geojson",
            [
                {
                    "StationNum": "Q1",
                    "regulated": False,
                    "regulated_status": "natural",
                    "lon": -75.0,
                    "lat": 45.0,
                },
                {
                    "StationNum": "Q2",
                    "regulated": False,
                    "regulated_status": "natural",
                    "lon": -75.1,
                    "lat": 45.0,
                },
                {
                    "StationNum": "Q3",
                    "regulated": False,
                    "regulated_status": "natural",
                    "lon": -75.2,
                    "lat": 45.0,
                },
                {
                    "StationNum": "Q_REG",
                    "regulated": True,
                    "regulated_status": "regulated",
                    "lon": -75.3,
                    "lat": 45.0,
                },
            ],
        )

        # W1: exact match (Q1)
        # W2: Mismatch (basin Q2 vs stream Q3)
        # W3: Only in Basin (Q3)
        # W4: Only in Stream (Q2)
        (gis_dir / "colocation-map_basin.json").write_text(
            json.dumps({"W1": "Q1", "W2": "Q2", "W3": "Q3"}), encoding="utf-8"
        )
        (gis_dir / "colocation-map_river.json").write_text(
            json.dumps({"W1": "Q1", "W2": "Q3", "W4": "Q2"}), encoding="utf-8"
        )

        # Prior decisions: W2 had the same (Q2, Q3) pair -> carried forward ('b');
        # W3 had a DIFFERENT old pair (Q9, '') -> MUST be invalidated and left blank!
        prior_csv = tmp_path / "old_resolved.csv"
        pd.DataFrame(
            [
                {
                    "WQ_ID": "W2",
                    "Basin_Q_ID": "Q2",
                    "Stream_Q_ID": "Q3",
                    "Conflict_Type": "Mismatch",
                    "Decision (b/s/n)": "b",
                },
                {
                    "WQ_ID": "W3",
                    "Basin_Q_ID": "Q9",
                    "Stream_Q_ID": "",
                    "Conflict_Type": "Only in Basin",
                    "Decision (b/s/n)": "b",
                },
            ]
        ).to_csv(prior_csv, index=False)

        cmp_res = harmonize_colocation.run_compare(
            gis_dir,
            q_stations_path=hydat_path,
            prior_resolved_path=prior_csv,
            skip_plots=True,
        )
        assert cmp_res.matches == {"W1": "Q1"}
        assert cmp_res.carried_forward == 1
        assert cmp_res.invalidated_prior == 1

        df_c = pd.read_csv(gis_dir / "plots" / "conflicts.csv", dtype=str).fillna("")
        dec_map = dict(zip(df_c["WQ_ID"], df_c["Decision (b/s/n)"], strict=True))
        assert dec_map["W2"] == "b"
        assert dec_map["W3"] == ""  # invalidated because Basin_Q_ID changed Q9 -> Q3!
        assert dec_map["W4"] == ""

        # Apply fails when blank decisions remain
        (gis_dir / "plots" / "conflicts-resolved.csv").write_text(
            (gis_dir / "plots" / "conflicts.csv").read_text(encoding="utf-8"),
            encoding="utf-8",
        )
        with pytest.raises(ValueError, match="blank decision"):
            harmonize_colocation.run_apply(gis_dir, q_stations_path=hydat_path)

        # Resolve all conflicts: W2->b (Q2), W3->n (drop), W4->s (Q2)
        df_c.loc[df_c["WQ_ID"] == "W3", "Decision (b/s/n)"] = "n"
        df_c.loc[df_c["WQ_ID"] == "W4", "Decision (b/s/n)"] = "s"
        df_c.to_csv(gis_dir / "plots" / "conflicts-resolved.csv", index=False)

        # Manual override pointing to a regulated gauge MUST fail loudly
        manual_path = gis_dir / "colocation-map_manual.json"
        manual_path.write_text(json.dumps({"W3": "Q_REG"}), encoding="utf-8")
        with pytest.raises(ValueError, match="regulated or unknown"):
            harmonize_colocation.run_apply(gis_dir, q_stations_path=hydat_path)

        # Replace with unregulated manual override -> succeeds!
        manual_path.write_text(json.dumps({"W3": "Q3"}), encoding="utf-8")
        final_map = harmonize_colocation.run_apply(gis_dir, q_stations_path=hydat_path)
        assert final_map == {"W1": "Q1", "W2": "Q2", "W3": "Q3", "W4": "Q2"}

        # Verify corrected per-species summary has NO off-by-one bug
        wq_gdf = gpd.read_file(gis_dir / "station-locations_wq.geojson")
        sp_summary = harmonize_colocation.compute_species_summary(
            wq_gdf, {"W1": "Q1", "W2": "Q2"}
        )
        assert sp_summary["nitrate"] == {"with_q": 2, "without_q": 0, "total": 2}
        assert sp_summary["total-phosphorus"] == {"with_q": 1, "without_q": 1, "total": 2}
        assert sp_summary["orthophosphate"] == {"with_q": 0, "without_q": 1, "total": 1}
