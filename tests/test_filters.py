"""Tests for Phase 3: BaseDataFilter, NitrogenFilter, PhosphorusFilter, and filter.py."""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from poseidon_data import filter as filter_mod
from poseidon_data.utils.filters import NitrogenFilter, PhosphorusFilter


def _make_obs_row(**overrides) -> dict:
    base = {
        "Id": 1,
        "DOI": "10.25976/test",
        "LocationId": "100",
        "ActivityStartDate": "2020-06-15",
        "CharacteristicName": "Nitrate",
        "MethodSpeciation": "as N",
        "ResultSampleFraction": "Filtered",
        "ResultValue": 1.0,
        "ResultUnit": "mg/L",
        "ResultValueType": "Actual",
        "ResultDetectionCondition": np.nan,
        "ResultDetectionQuantitationLimitMeasure": np.nan,
        "ResultDetectionQuantitationLimitUnit": np.nan,
        "ResultStatusID": "Accepted",
        "MonitoringLocationType": "River/Stream",
    }
    base.update(overrides)
    return base


class TestLocationAndTimeFiltering:
    def test_missing_monitoring_location_type_raises(self) -> None:
        df = pd.DataFrame([_make_obs_row()]).drop(columns=["MonitoringLocationType"])
        flt = NitrogenFilter("Nitrate")
        with pytest.raises(KeyError, match="MonitoringLocationType"):
            flt.apply(df)

    def test_keeps_only_river_stream(self) -> None:
        df = pd.DataFrame(
            [
                _make_obs_row(Id=1, MonitoringLocationType="River/Stream"),
                _make_obs_row(Id=2, MonitoringLocationType="Lake/Pond"),
                _make_obs_row(Id=3, MonitoringLocationType="Unspecified"),
                _make_obs_row(Id=4, MonitoringLocationType=np.nan),
                _make_obs_row(Id=5, MonitoringLocationType="Estuary"),
            ]
        )
        flt = NitrogenFilter("Nitrate")
        out = flt.apply(df)
        assert out["Id"].tolist() == [1]

    def test_enforces_1980_to_2025_date_bounds(self) -> None:
        df = pd.DataFrame(
            [
                _make_obs_row(Id=1, ActivityStartDate="1979-12-31"),
                _make_obs_row(Id=2, ActivityStartDate="1980-01-01"),
                _make_obs_row(Id=3, ActivityStartDate="2025-12-31"),
                _make_obs_row(Id=4, ActivityStartDate="2026-01-01"),
                _make_obs_row(Id=5, ActivityStartDate=np.nan),
                _make_obs_row(Id=6, ActivityStartDate="not-a-date"),
            ]
        )
        flt = NitrogenFilter("Nitrate")
        out = flt.apply(df)
        assert out["Id"].tolist() == [2, 3]
        assert out["ActivityStartDate"].tolist() == ["1980-01-01", "2025-12-31"]


class TestUnitAndSpeciationConversion:
    def test_nitrogen_all_units_and_speciations(self) -> None:
        rows = [
            _make_obs_row(Id=1, ResultValue=2.0, ResultUnit="mg/L", MethodSpeciation="as N"),
            _make_obs_row(Id=2, ResultValue=2.0, ResultUnit="ppm", MethodSpeciation="as N"),
            _make_obs_row(Id=3, ResultValue=2000.0, ResultUnit="ug/L", MethodSpeciation="as N"),
            _make_obs_row(Id=4, ResultValue=2000.0, ResultUnit="ppb", MethodSpeciation="as N"),
            _make_obs_row(
                Id=5, ResultValue=2_000_000.0, ResultUnit="ug/m3", MethodSpeciation="as N"
            ),
            # 100 umol/L as N = 100 * 14.01 / 1000 = 1.401 mg/L
            _make_obs_row(Id=6, ResultValue=100.0, ResultUnit="umol/L", MethodSpeciation="as N"),
            # 1 mmol/L as N = 1 * 14.01 = 14.01 mg/L (NOT 14.01e-6!)
            _make_obs_row(Id=7, ResultValue=1.0, ResultUnit="mmol/L", MethodSpeciation="as N"),
            # 1 mmol/L of NO3 = 1 * 62.004 * 0.225 = 13.9509 mg/L as N
            _make_obs_row(Id=8, ResultValue=1.0, ResultUnit="mmol/L", MethodSpeciation="of NO3"),
            # 1 mmol/L as NO2 = 1 * 46.005 * 0.304 = 13.98552 mg/L as N
            _make_obs_row(Id=9, ResultValue=1.0, ResultUnit="mmol/L", MethodSpeciation="as NO2"),
            # 10 mg/L as NO3 = 10 * 0.225 = 2.25 mg/L as N
            _make_obs_row(Id=10, ResultValue=10.0, ResultUnit="mg/L", MethodSpeciation="as NO3"),
            # 100 umol/L of Organic N = 100 * 14.01 / 1000 = 1.401 mg/L as N
            _make_obs_row(
                Id=11, ResultValue=100.0, ResultUnit="umol/L", MethodSpeciation="of Organic N"
            ),
        ]
        # Give each row its own station so outlier filter does not interfere
        for idx, r in enumerate(rows):
            r["LocationId"] = f"S{idx}"

        df = pd.DataFrame(rows)
        flt = NitrogenFilter("Nitrate")
        out = flt.apply(df).set_index("Id")

        assert out.loc[1, "ResultValue"] == pytest.approx(2.0)
        assert out.loc[2, "ResultValue"] == pytest.approx(2.0)
        assert out.loc[3, "ResultValue"] == pytest.approx(2.0)
        assert out.loc[4, "ResultValue"] == pytest.approx(2.0)
        assert out.loc[5, "ResultValue"] == pytest.approx(2.0)
        assert out.loc[6, "ResultValue"] == pytest.approx(1.401)
        assert out.loc[7, "ResultValue"] == pytest.approx(14.01)
        assert out.loc[8, "ResultValue"] == pytest.approx(62.004 * 0.225)
        assert out.loc[9, "ResultValue"] == pytest.approx(46.005 * 0.304)
        assert out.loc[10, "ResultValue"] == pytest.approx(2.25)
        assert out.loc[11, "ResultValue"] == pytest.approx(1.401)
        assert set(out["ResultUnit"]) == {"mg/L"}
        assert set(out["MethodSpeciation"]) == {"as N"}

    def test_phosphorus_units_and_speciation(self) -> None:
        rows = [
            _make_obs_row(
                Id=1,
                LocationId="P1",
                CharacteristicName="Orthophosphate",
                ResultValue=1.0,
                ResultUnit="mmol/L",
                MethodSpeciation="as P",
            ),
            _make_obs_row(
                Id=2,
                LocationId="P2",
                CharacteristicName="Orthophosphate",
                ResultValue=10.0,
                ResultUnit="umol/L",
                MethodSpeciation="as PO4",
            ),
            _make_obs_row(
                Id=3,
                LocationId="P3",
                CharacteristicName="Orthophosphate",
                ResultValue=10.0,
                ResultUnit="mg/L",
                MethodSpeciation="of PO4",
            ),
        ]
        flt = PhosphorusFilter("Orthophosphate")
        out = flt.apply(pd.DataFrame(rows)).set_index("Id")

        assert out.loc[1, "ResultValue"] == pytest.approx(30.97)
        assert out.loc[2, "ResultValue"] == pytest.approx(10.0 * 94.971 / 1000.0 * 0.326)
        assert out.loc[3, "ResultValue"] == pytest.approx(3.26)
        assert set(out["MethodSpeciation"]) == {"as P"}

    def test_molar_dl_with_nan_result_unit_and_speciation_edge_cases(self) -> None:
        df = pd.DataFrame(
            [
                # Regression case: below DL, ResultUnit=NaN, DLUnit=umol/L, Speciation=NaN -> DROP
                _make_obs_row(
                    Id=1,
                    LocationId="L1",
                    ResultValue=np.nan,
                    ResultUnit=np.nan,
                    MethodSpeciation=np.nan,
                    ResultDetectionCondition="Below Detection/Quantification Limit",
                    ResultDetectionQuantitationLimitMeasure=10.0,
                    ResultDetectionQuantitationLimitUnit="umol/L",
                ),
                # Valid case: below DL, ResultUnit=NaN, DLUnit=umol/L, Speciation=as NO3 -> CONVERT
                _make_obs_row(
                    Id=2,
                    LocationId="L2",
                    ResultValue=np.nan,
                    ResultUnit=np.nan,
                    MethodSpeciation="as NO3",
                    ResultDetectionCondition="Below Detection/Quantification Limit",
                    ResultDetectionQuantitationLimitMeasure=10.0,
                    ResultDetectionQuantitationLimitUnit="umol/L",
                ),
                # Invalid DL unit (ug/g) -> DROP (never relabeled mg/L)
                _make_obs_row(
                    Id=3,
                    LocationId="L3",
                    ResultValue=1.0,
                    ResultUnit="mg/L",
                    MethodSpeciation="as N",
                    ResultDetectionQuantitationLimitMeasure=0.5,
                    ResultDetectionQuantitationLimitUnit="ug/g",
                ),
            ]
        )
        flt = NitrogenFilter("Nitrate")
        out = flt.apply(df)
        assert out["Id"].tolist() == [2]
        assert out["ResultValue"].iloc[0] == pytest.approx(10.0 * 62.004 / 1000.0 * 0.225)
        assert out["ResultUnit"].iloc[0] == "mg/L"
        assert out["ResultDetectionQuantitationLimitUnit"].iloc[0] == "mg/L"


class TestImputationAndOutliers:
    def test_zero_value_imputed_sets_censored_condition(self) -> None:
        df = pd.DataFrame(
            [
                _make_obs_row(
                    Id=1,
                    ResultValue=0.0,
                    ResultUnit="mg/L",
                    ResultDetectionCondition=np.nan,
                    ResultDetectionQuantitationLimitMeasure=0.05,
                    ResultDetectionQuantitationLimitUnit="mg/L",
                )
            ]
        )
        flt = NitrogenFilter("Nitrate")
        out = flt.apply(df)
        assert len(out) == 1
        assert out["ResultValue"].iloc[0] == pytest.approx(0.05)
        assert out["ResultDetectionCondition"].iloc[0] == "Below Detection/Quantification Limit"

    def test_fallback_median_imputation_and_outlier_removal(self) -> None:
        rows = [
            # Station S1 has 3 reported DLs -> median = 0.02 -> recovers Id=4
            _make_obs_row(
                Id=1,
                LocationId="S1",
                ResultValue=1.0,
                ResultDetectionQuantitationLimitMeasure=0.01,
                ResultDetectionQuantitationLimitUnit="mg/L",
            ),
            _make_obs_row(
                Id=2,
                LocationId="S1",
                ResultValue=1.1,
                ResultDetectionQuantitationLimitMeasure=0.02,
                ResultDetectionQuantitationLimitUnit="mg/L",
            ),
            _make_obs_row(
                Id=3,
                LocationId="S1",
                ResultValue=1.2,
                ResultDetectionQuantitationLimitMeasure=0.05,
                ResultDetectionQuantitationLimitUnit="mg/L",
            ),
            _make_obs_row(
                Id=4,
                LocationId="S1",
                ResultValue=np.nan,
                ResultUnit=np.nan,
                ResultDetectionCondition="Below Detection/Quantification Limit",
                ResultDetectionQuantitationLimitMeasure=np.nan,
                ResultDetectionQuantitationLimitUnit=np.nan,
            ),
            # Extreme outlier at S1 -> dropped by median + 6*IQR
            _make_obs_row(Id=5, LocationId="S1", ResultValue=1000.0),
            # Station S2 has only 1 reported DL -> cannot recover Id=7
            _make_obs_row(
                Id=6,
                LocationId="S2",
                ResultValue=1.0,
                ResultDetectionQuantitationLimitMeasure=0.02,
                ResultDetectionQuantitationLimitUnit="mg/L",
            ),
            _make_obs_row(
                Id=7,
                LocationId="S2",
                ResultValue=np.nan,
                ResultUnit=np.nan,
                ResultDetectionCondition="Below Detection/Quantification Limit",
            ),
        ]
        flt = NitrogenFilter("Nitrate")
        out = flt.apply(pd.DataFrame(rows)).set_index("Id")

        assert 4 in out.index
        assert out.loc[4, "ResultValue"] == pytest.approx(0.02)
        assert (
            out.loc[4, "ResultDetectionCondition"]
            == "Imputed from station median detection limit"
        )
        assert 5 not in out.index
        assert 6 in out.index
        assert 7 not in out.index


class TestFilterCLIWorkflow:
    def test_filter_directory_joins_locations_and_prefers_preprocessed(
        self, tmp_path: Path
    ) -> None:
        run_dir = tmp_path / "2026-12-14"
        raw_dir = run_dir / "raw_compiled"
        pre_dir = run_dir / "preprocessed"
        raw_dir.mkdir(parents=True)
        pre_dir.mkdir(parents=True)

        # Nitrate in raw_compiled (1 river, 1 lake)
        obs_no3 = pd.DataFrame(
            [
                _make_obs_row(Id=1, LocationId="10", ResultValue=0.5),
                _make_obs_row(Id=2, LocationId="20", ResultValue=0.5),
            ]
        ).drop(columns=["MonitoringLocationType"])
        obs_no3.to_csv(raw_dir / "observations_nitrate.csv", index=False)
        pd.DataFrame(
            [
                {"Id": "10", "MonitoringLocationType": "River/Stream"},
                {"Id": "20", "MonitoringLocationType": "Lake/Pond"},
            ]
        ).to_csv(raw_dir / "locations_nitrate.csv", index=False)

        # Orthophosphate in BOTH raw_compiled (1 row) and preprocessed (2 rows)
        obs_op_raw = pd.DataFrame(
            [
                _make_obs_row(
                    Id=101,
                    LocationId="10",
                    CharacteristicName="Orthophosphate",
                    MethodSpeciation="as P",
                    ResultValue=0.1,
                )
            ]
        ).drop(columns=["MonitoringLocationType"])
        obs_op_pre = pd.DataFrame(
            [
                _make_obs_row(
                    Id=101,
                    LocationId="10",
                    CharacteristicName="Orthophosphate",
                    MethodSpeciation="as P",
                    ResultValue=0.1,
                ),
                _make_obs_row(
                    Id=102,
                    LocationId="10",
                    CharacteristicName="Orthophosphate",
                    MethodSpeciation="as P",
                    ResultValue=0.2,
                ),
            ]
        ).drop(columns=["MonitoringLocationType"])
        obs_op_raw.to_csv(raw_dir / "observations_orthophosphate.csv", index=False)
        obs_op_pre.to_csv(pre_dir / "observations_orthophosphate.csv", index=False)
        pd.DataFrame([{"Id": "10", "MonitoringLocationType": "River/Stream"}]).to_csv(
            pre_dir / "locations_orthophosphate.csv", index=False
        )

        counts = filter_mod.filter_directory(
            run_dir, variables=["nitrate", "orthophosphate"]
        )
        assert counts == {"nitrate": 1, "orthophosphate": 2}
        df_no3_out = pd.read_csv(run_dir / "filtered" / "observations_nitrate.csv")
        assert df_no3_out["Id"].tolist() == [1]

    def test_empty_result_removes_stale_output_csv(self, tmp_path: Path) -> None:
        run_dir = tmp_path / "run"
        raw_dir = run_dir / "raw"
        flt_dir = run_dir / "filtered"
        raw_dir.mkdir(parents=True)
        flt_dir.mkdir(parents=True)

        stale = flt_dir / "observations_nitrate.csv"
        stale.write_text("Id\n999\n", encoding="utf-8")

        # Only a Lake/Pond row -> filtered result is empty
        pd.DataFrame([_make_obs_row(Id=1, LocationId="20")]).drop(
            columns=["MonitoringLocationType"]
        ).to_csv(raw_dir / "observations_nitrate.csv", index=False)
        pd.DataFrame([{"Id": "20", "MonitoringLocationType": "Lake/Pond"}]).to_csv(
            raw_dir / "locations_nitrate.csv", index=False
        )

        out = filter_mod.filter_file(raw_dir / "observations_nitrate.csv")
        assert out.empty
        assert not stale.exists()
