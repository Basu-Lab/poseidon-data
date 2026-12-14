"""Tests for Phase 3: preprocessing/tp.py (reassignment of filtered TP to OP)."""

from pathlib import Path

import pandas as pd

from poseidon_data.preprocessing.tp import (
    STEM_OP,
    STEM_TP,
    reassign_tp_to_op,
    resolve_input_raw_dir,
)


class TestPreprocessTP:
    def test_moves_filtered_tp_and_propagates_locations_and_metadata(
        self, tmp_path: Path
    ) -> None:
        raw_dir = tmp_path / "2026-12-14" / "raw_compiled"
        out_dir = tmp_path / "2026-12-14" / "preprocessed"
        raw_dir.mkdir(parents=True)

        pd.DataFrame(
            [
                {
                    "Id": 1,
                    "DOI": "d_tp_only",
                    "LocationId": 100,
                    "CharacteristicName": "Total Phosphorus, mixed forms",
                    "ResultSampleFraction": "Unfiltered",
                    "ResultValue": 0.05,
                },
                {
                    "Id": 2,
                    "DOI": "d_tp_only",
                    "LocationId": 200,
                    "CharacteristicName": "Total Phosphorus, mixed forms",
                    "ResultSampleFraction": "Filtered",
                    "ResultValue": 0.01,
                },
                {
                    "Id": 3,
                    "DOI": "d_shared",
                    "LocationId": 100,
                    "CharacteristicName": "Total Phosphorus, mixed forms",
                    "ResultSampleFraction": "Dissolved",
                    "ResultValue": 0.02,
                },
            ]
        ).to_csv(raw_dir / f"observations_{STEM_TP}.csv", index=False)

        pd.DataFrame(
            [
                {
                    "Id": 10,
                    "DOI": "d_shared",
                    "LocationId": 100,
                    "CharacteristicName": "Orthophosphate",
                    "ResultSampleFraction": "Filtered",
                    "ResultValue": 0.015,
                }
            ]
        ).to_csv(raw_dir / f"observations_{STEM_OP}.csv", index=False)

        pd.DataFrame(
            [
                {"Id": 100, "Name": "River A"},
                {"Id": 200, "Name": "River B"},
            ]
        ).to_csv(raw_dir / f"locations_{STEM_TP}.csv", index=False)
        pd.DataFrame([{"Id": 100, "Name": "River A"}]).to_csv(
            raw_dir / f"locations_{STEM_OP}.csv", index=False
        )

        pd.DataFrame(
            [
                {"DOI": "d_tp_only", "DatasetName": "TP DS"},
                {"DOI": "d_shared", "DatasetName": "Shared DS"},
            ]
        ).to_csv(raw_dir / f"metadata_{STEM_TP}.csv", index=False)
        pd.DataFrame([{"DOI": "d_shared", "DatasetName": "Shared DS"}]).to_csv(
            raw_dir / f"metadata_{STEM_OP}.csv", index=False
        )

        summary = reassign_tp_to_op(raw_dir, out_dir)
        assert summary["raw_tp_observations"] == 3
        assert summary["preprocessed_tp_observations"] == 1
        assert summary["moved_observations"] == 2
        assert summary["preprocessed_op_observations"] == 3
        assert summary["new_op_locations_added"] == 1
        assert summary["new_op_dois_added"] == 1

        df_tp_out = pd.read_csv(out_dir / f"observations_{STEM_TP}.csv")
        df_op_out = pd.read_csv(out_dir / f"observations_{STEM_OP}.csv")
        assert df_tp_out["Id"].tolist() == [1]
        assert sorted(df_op_out["Id"].tolist()) == [2, 3, 10]
        assert set(df_op_out["CharacteristicName"]) == {"Orthophosphate"}

        # Raw input files remain completely untouched
        assert len(pd.read_csv(raw_dir / f"observations_{STEM_TP}.csv")) == 3

        # Location 200 and DOI d_tp_only propagated to OP
        df_op_loc = pd.read_csv(out_dir / f"locations_{STEM_OP}.csv")
        df_op_meta = pd.read_csv(out_dir / f"metadata_{STEM_OP}.csv")
        assert sorted(df_op_loc["Id"].tolist()) == [100, 200]
        assert sorted(df_op_meta["DOI"].tolist()) == ["d_shared", "d_tp_only"]

    def test_empty_tp_file_does_not_divide_by_zero_and_preserves_op_only_aux(
        self, tmp_path: Path
    ) -> None:
        raw_dir = tmp_path / "run" / "raw"
        out_dir = tmp_path / "run" / "preprocessed"
        raw_dir.mkdir(parents=True)

        pd.DataFrame(
            columns=["Id", "DOI", "LocationId", "CharacteristicName", "ResultSampleFraction"]
        ).to_csv(raw_dir / f"observations_{STEM_TP}.csv", index=False)
        pd.DataFrame(
            [
                {
                    "Id": 1,
                    "DOI": "d_op",
                    "LocationId": 50,
                    "CharacteristicName": "Orthophosphate",
                    "ResultSampleFraction": "Filtered",
                }
            ]
        ).to_csv(raw_dir / f"observations_{STEM_OP}.csv", index=False)
        # Only OP locations and metadata exist
        pd.DataFrame([{"Id": 50, "Name": "OP Creek"}]).to_csv(
            raw_dir / f"locations_{STEM_OP}.csv", index=False
        )
        pd.DataFrame([{"DOI": "d_op", "DatasetName": "OP DS"}]).to_csv(
            raw_dir / f"metadata_{STEM_OP}.csv", index=False
        )

        summary = reassign_tp_to_op(raw_dir, out_dir)
        assert summary["raw_tp_observations"] == 0
        assert summary["moved_observations"] == 0
        assert (out_dir / f"locations_{STEM_OP}.csv").is_file()
        assert (out_dir / f"metadata_{STEM_OP}.csv").is_file()

    def test_resolve_input_raw_dir_accepts_run_root(self, tmp_path: Path) -> None:
        run_dir = tmp_path / "2026-12-14"
        (run_dir / "raw_compiled").mkdir(parents=True)
        raw_dir, out_dir = resolve_input_raw_dir(run_dir)
        assert raw_dir == (run_dir / "raw_compiled").resolve()
        assert out_dir == (run_dir / "preprocessed").resolve()
