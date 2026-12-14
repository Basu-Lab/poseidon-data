"""Tests for Phase 4: utils/solutes.py and vectorized merge.py."""

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from poseidon_data import merge
from poseidon_data.utils.solutes import (
    collapse_to_daily_median,
    collapse_variable_daily,
    combine_species_daily,
    get_remark,
)


class TestSolutesHelpers:
    def test_get_remark_and_daily_collapse_censoring(self) -> None:
        assert get_remark("Below Detection/Quantification Limit") == "<"
        assert get_remark("Imputed from station median detection limit") == "<"
        assert get_remark("") == ""
        assert get_remark(np.nan) == ""

        collapsed = collapse_to_daily_median(
            [
                {"val": 0.1, "remark": "<", "detection_limit_mg_L": 0.1, "doi": "d2"},
                {"val": 0.5, "remark": "", "detection_limit_mg_L": 0.05, "doi": "d1"},
                {"val": 0.9, "remark": "", "detection_limit_mg_L": np.nan, "doi": "d1"},
            ]
        )
        assert collapsed["val"] == pytest.approx(0.5)
        assert collapsed["remark"] == "<"
        assert collapsed["num_samples"] == 3
        assert collapsed["detection_limit_mg_L"] == pytest.approx(0.075)
        assert collapsed["dois"] == ["d1", "d2"]

    def test_nitrate_three_tier_precedence_and_nitrite_only_discard(self) -> None:
        df_inorg = collapse_variable_daily(
            pd.DataFrame(
                [
                    {
                        "LocationId": "10",
                        "ActivityStartDate": "2020-01-01",
                        "ResultValue": 2.0,
                        "ResultDetectionCondition": np.nan,
                        "ResultDetectionQuantitationLimitMeasure": 0.02,
                        "DOI": "d_inorg",
                    }
                ]
            )
        )
        df_no3 = collapse_variable_daily(
            pd.DataFrame(
                [
                    # Day 1: overlapped by inorganic -> ignored
                    {
                        "LocationId": "10",
                        "ActivityStartDate": "2020-01-01",
                        "ResultValue": 1.5,
                        "ResultDetectionCondition": np.nan,
                        "ResultDetectionQuantitationLimitMeasure": 0.01,
                        "DOI": "d_no3",
                    },
                    # Day 2: paired with nitrite (both DLs present, nitrite censored)
                    {
                        "LocationId": "10",
                        "ActivityStartDate": "2020-01-02",
                        "ResultValue": 1.0,
                        "ResultDetectionCondition": np.nan,
                        "ResultDetectionQuantitationLimitMeasure": 0.05,
                        "DOI": "d_no3",
                    },
                    # Day 3: paired with nitrite where nitrite DL is NaN -> keeps nitrate DL
                    {
                        "LocationId": "10",
                        "ActivityStartDate": "2020-01-03",
                        "ResultValue": 0.8,
                        "ResultDetectionCondition": np.nan,
                        "ResultDetectionQuantitationLimitMeasure": 0.04,
                        "DOI": "d_no3",
                    },
                    # Day 4: nitrate only
                    {
                        "LocationId": "10",
                        "ActivityStartDate": "2020-01-04",
                        "ResultValue": 0.6,
                        "ResultDetectionCondition": np.nan,
                        "ResultDetectionQuantitationLimitMeasure": np.nan,
                        "DOI": "d_no3",
                    },
                ]
            )
        )
        df_no2 = collapse_variable_daily(
            pd.DataFrame(
                [
                    {
                        "LocationId": "10",
                        "ActivityStartDate": "2020-01-02",
                        "ResultValue": 0.02,
                        "ResultDetectionCondition": "Below Detection/Quantification Limit",
                        "ResultDetectionQuantitationLimitMeasure": 0.02,
                        "DOI": "d_no2",
                    },
                    {
                        "LocationId": "10",
                        "ActivityStartDate": "2020-01-03",
                        "ResultValue": 0.05,
                        "ResultDetectionCondition": np.nan,
                        "ResultDetectionQuantitationLimitMeasure": np.nan,
                        "DOI": "d_no2",
                    },
                    # Day 5: nitrite only -> must be discarded!
                    {
                        "LocationId": "10",
                        "ActivityStartDate": "2020-01-05",
                        "ResultValue": 0.03,
                        "ResultDetectionCondition": np.nan,
                        "ResultDetectionQuantitationLimitMeasure": 0.01,
                        "DOI": "d_no2",
                    },
                ]
            )
        )

        combined, no3_only = combine_species_daily(
            "nitrate",
            {
                "Inorganic nitrogen (nitrate and nitrite)": df_inorg,
                "Nitrate": df_no3,
                "Nitrite": df_no2,
            },
        )
        assert list(combined.index) == [
            ("10", "2020-01-01"),
            ("10", "2020-01-02"),
            ("10", "2020-01-03"),
            ("10", "2020-01-04"),
        ]
        # Tier 1
        r1 = combined.loc[("10", "2020-01-01")]
        assert r1["val"] == pytest.approx(2.0)
        assert r1["combination_method"] == "inorganic nitrogen"
        assert r1["dois"] == ["d_inorg"]

        # Tier 2 (both DLs present, censoring propagated)
        r2 = combined.loc[("10", "2020-01-02")]
        assert r2["val"] == pytest.approx(1.02)
        assert r2["remark"] == "<"
        assert r2["num_samples"] == 2
        assert r2["detection_limit_mg_L"] == pytest.approx(0.07)
        assert r2["combination_method"] == "nitrate + nitrite"
        assert r2["dois"] == ["d_no2", "d_no3"]

        # Tier 2 (one DL NaN -> keeps available DL via min_count=1)
        r3 = combined.loc[("10", "2020-01-03")]
        assert r3["val"] == pytest.approx(0.85)
        assert r3["detection_limit_mg_L"] == pytest.approx(0.04)

        # Tier 3 (nitrate only)
        r4 = combined.loc[("10", "2020-01-04")]
        assert r4["combination_method"] == "nitrate only"
        assert no3_only == [("10", "2020-01-04")]


class TestMergePipeline:
    def test_quality_gates_provenance_and_strict_json(self, tmp_path: Path) -> None:
        run_dir = tmp_path / "2026-12-14"
        flt_dir = run_dir / "filtered"
        pre_dir = run_dir / "preprocessed"
        raw_dir = run_dir / "raw_compiled"
        for d in (flt_dir, pre_dir, raw_dir):
            d.mkdir(parents=True)

        # Duplicate location IDs and a missing Name (NaN) -> must dedup and emit valid JSON null
        pd.DataFrame(
            [
                {
                    "Id": "100",
                    "Name": np.nan,
                    "Latitude": 45.5,
                    "Longitude": -75.5,
                    "HorizontalCoordinateReferenceSystem": "WGS84",
                },
                {
                    "Id": "100",
                    "Name": "Duplicate Row Ignored",
                    "Latitude": 0.0,
                    "Longitude": 0.0,
                    "HorizontalCoordinateReferenceSystem": "NAD27",
                },
            ]
        ).to_csv(pre_dir / "locations_orthophosphate.csv", index=False)

        # Station 100: 4 dates across 2 years (2020, 2021), 3 uncensored + 1 censored
        # Day 2020-01-01 has 2 samples -> 'daily median'; others have 1 -> 'single sample'
        # Station 200: only 2 dates -> fails min_obs=3
        # Station 300: 3 dates, only 1 uncensored -> fails min_obs_above_limit=2
        rows = [
            {
                "LocationId": "100",
                "ActivityStartDate": "2020-01-01",
                "ResultValue": 0.10,
                "ResultDetectionCondition": np.nan,
                "ResultDetectionQuantitationLimitMeasure": 0.01,
                "DOI": "d1",
            },
            {
                "LocationId": "100",
                "ActivityStartDate": "2020-01-01",
                "ResultValue": 0.30,
                "ResultDetectionCondition": np.nan,
                "ResultDetectionQuantitationLimitMeasure": 0.01,
                "DOI": "d2",
            },
            {
                "LocationId": "100",
                "ActivityStartDate": "2020-06-01",
                "ResultValue": 0.20,
                "ResultDetectionCondition": np.nan,
                "ResultDetectionQuantitationLimitMeasure": np.nan,
                "DOI": "d1",
            },
            {
                "LocationId": "100",
                "ActivityStartDate": "2021-01-01",
                "ResultValue": 0.01,
                "ResultDetectionCondition": "Below Detection/Quantification Limit",
                "ResultDetectionQuantitationLimitMeasure": 0.01,
                "DOI": "d1",
            },
            {
                "LocationId": "100",
                "ActivityStartDate": "2021-06-01",
                "ResultValue": 0.40,
                "ResultDetectionCondition": np.nan,
                "ResultDetectionQuantitationLimitMeasure": 0.02,
                "DOI": "d1",
            },
            # Station 200: only 2 dates
            {
                "LocationId": "200",
                "ActivityStartDate": "2020-01-01",
                "ResultValue": 0.1,
                "ResultDetectionCondition": np.nan,
                "ResultDetectionQuantitationLimitMeasure": 0.01,
                "DOI": "d1",
            },
            {
                "LocationId": "200",
                "ActivityStartDate": "2021-01-01",
                "ResultValue": 0.2,
                "ResultDetectionCondition": np.nan,
                "ResultDetectionQuantitationLimitMeasure": 0.01,
                "DOI": "d1",
            },
            # Station 300: 3 dates, only 1 uncensored
            {
                "LocationId": "300",
                "ActivityStartDate": "2020-01-01",
                "ResultValue": 0.1,
                "ResultDetectionCondition": np.nan,
                "ResultDetectionQuantitationLimitMeasure": 0.01,
                "DOI": "d1",
            },
            {
                "LocationId": "300",
                "ActivityStartDate": "2020-02-01",
                "ResultValue": 0.01,
                "ResultDetectionCondition": "Below Detection/Quantification Limit",
                "ResultDetectionQuantitationLimitMeasure": 0.01,
                "DOI": "d1",
            },
            {
                "LocationId": "300",
                "ActivityStartDate": "2021-01-01",
                "ResultValue": 0.01,
                "ResultDetectionCondition": "Below Detection/Quantification Limit",
                "ResultDetectionQuantitationLimitMeasure": 0.01,
                "DOI": "d1",
            },
        ]
        pd.DataFrame(rows).to_csv(flt_dir / "observations_orthophosphate.csv", index=False)

        # Station 100 has 2 years: passes min_years_with_obs=2 (tests fixed `<` vs `<=`!)
        retained = merge.run_merge(
            flt_dir,
            species_list=["orthophosphate"],
            min_obs=3,
            min_obs_above_limit=2,
            min_years_with_obs=2,
        )
        assert retained == {"orthophosphate": 1}

        out_path = run_dir / "merged" / "daily-concentration_orthophosphate.json"
        raw_text = out_path.read_text(encoding="utf-8")

        def reject_nan(token: str) -> None:
            raise AssertionError(f"Non-standard JSON token found: {token}")

        parsed = json.loads(raw_text, parse_constant=reject_nan)
        assert list(parsed.keys()) == ["100"]
        st = parsed["100"]
        assert st["name"] is None
        assert st["latitude"] == pytest.approx(45.5)
        assert st["crs"] == "WGS84"

        d1 = st["data_obs"]["2020-01-01"]
        assert d1 == {
            "val": 0.2,
            "remark": "",
            "num_samples": 2,
            "detection_limit_mg_L": 0.01,
            "combination_method": "daily median",
            "dois": ["d1", "d2"],
        }
        d2 = st["data_obs"]["2020-06-01"]
        assert d2["combination_method"] == "single sample"
        assert d2["detection_limit_mg_L"] is None

        # With min_years_with_obs=3, station 100 (2 years) is dropped and stale file removed
        retained_strict = merge.run_merge(
            flt_dir,
            species_list=["orthophosphate"],
            min_obs=3,
            min_obs_above_limit=2,
            min_years_with_obs=3,
        )
        assert retained_strict == {"orthophosphate": 0}
        assert not out_path.exists()
