"""Standard directory layout and file-lookup priority for a poseidon-data run.

A run directory (e.g. ``data/<date>/`` or ``data/consolidated/<date>/``) contains
stage subdirectories: ``raw``, ``raw_compiled``, ``preprocessed``, ``filtered``,
``merged``, ``gis``, ``timeseries``, ``results``, and ``publication``.

When looking up source files (observations, locations, metadata), directories are
searched in a single unambiguous priority order:

    preprocessed -> raw_compiled -> raw
"""

from dataclasses import dataclass
from pathlib import Path

SOURCE_PRIORITY: tuple[str, ...] = ("preprocessed", "raw_compiled", "raw")

STAGE_DIR_NAMES: frozenset[str] = frozenset(
    {
        "raw",
        "raw_compiled",
        "preprocessed",
        "filtered",
        "merged",
        "gis",
        "timeseries",
        "results",
        "results_no-expansion",
        "publication",
    }
)

SOLUTE_PARENT_STAGES: frozenset[str] = frozenset(
    {"timeseries", "results", "results_no-expansion"}
)


@dataclass(frozen=True)
class RunLayout:
    """Resolver for stage directories and source files inside a run directory."""

    run_dir: Path

    def __post_init__(self) -> None:
        object.__setattr__(self, "run_dir", Path(self.run_dir).resolve())

    @classmethod
    def from_stage_dir(cls, path: Path | str) -> "RunLayout":
        """Infer the run root from a run directory, stage directory, solute subdir, or file."""
        resolved = Path(path).resolve()
        directory = resolved.parent if resolved.is_file() else resolved

        if directory.name in STAGE_DIR_NAMES:
            return cls(directory.parent)
        if directory.parent.name in SOLUTE_PARENT_STAGES:
            return cls(directory.parent.parent)
        return cls(directory)

    # ------------------------------------------------------------------
    # Stage directories
    # ------------------------------------------------------------------

    @property
    def raw(self) -> Path:
        return self.run_dir / "raw"

    @property
    def raw_compiled(self) -> Path:
        return self.run_dir / "raw_compiled"

    @property
    def preprocessed(self) -> Path:
        return self.run_dir / "preprocessed"

    @property
    def filtered(self) -> Path:
        return self.run_dir / "filtered"

    @property
    def merged(self) -> Path:
        return self.run_dir / "merged"

    @property
    def gis(self) -> Path:
        return self.run_dir / "gis"

    @property
    def timeseries(self) -> Path:
        return self.run_dir / "timeseries"

    @property
    def results(self) -> Path:
        return self.run_dir / "results"

    @property
    def results_no_expansion(self) -> Path:
        return self.run_dir / "results_no-expansion"

    @property
    def publication(self) -> Path:
        return self.run_dir / "publication"

    # ------------------------------------------------------------------
    # Common GIS artifact paths
    # ------------------------------------------------------------------

    @property
    def wq_geojson(self) -> Path:
        return self.gis / "station-locations_wq.geojson"

    @property
    def colocation_map_basin(self) -> Path:
        return self.gis / "colocation-map_basin.json"

    @property
    def colocation_map_river(self) -> Path:
        return self.gis / "colocation-map_river.json"

    @property
    def colocation_map_final(self) -> Path:
        return self.gis / "colocation-map_final.json"

    @property
    def colocated_geojson(self) -> Path:
        return self.gis / "colocated-stations_wq-q.geojson"

    # ------------------------------------------------------------------
    # Source-file lookup helpers (preprocessed -> raw_compiled -> raw)
    # ------------------------------------------------------------------

    def best_raw_dir(self) -> Path | None:
        """Return ``raw_compiled`` if present, else ``raw``, else ``None``."""
        for candidate in (self.raw_compiled, self.raw):
            if candidate.is_dir():
                return candidate
        return None

    def source_dirs(self, *, preferred_dir: Path | str | None = None) -> list[Path]:
        """Return existing source directories in lookup priority order."""
        candidates: list[Path] = []
        if preferred_dir is not None:
            candidates.append(Path(preferred_dir).resolve())
        for stage in SOURCE_PRIORITY:
            candidates.append(self.run_dir / stage)

        seen: set[Path] = set()
        existing: list[Path] = []
        for directory in candidates:
            if directory not in seen and directory.is_dir():
                seen.add(directory)
                existing.append(directory)
        return existing

    def find_source_file(
        self, filename: str, *, preferred_dir: Path | str | None = None
    ) -> Path | None:
        """Return the first existing ``filename`` across source dirs in priority order."""
        for directory in self.source_dirs(preferred_dir=preferred_dir):
            candidate = directory / filename
            if candidate.is_file():
                return candidate
        return None

    def find_observations_file(
        self, stem: str, *, preferred_dir: Path | str | None = None
    ) -> Path | None:
        return self.find_source_file(
            f"observations_{stem}.csv", preferred_dir=preferred_dir
        )

    def find_locations_file(
        self, stem: str, *, preferred_dir: Path | str | None = None
    ) -> Path | None:
        return self.find_source_file(
            f"locations_{stem}.csv", preferred_dir=preferred_dir
        )

    def find_metadata_file(
        self, stem: str, *, preferred_dir: Path | str | None = None
    ) -> Path | None:
        return self.find_source_file(
            f"metadata_{stem}.csv", preferred_dir=preferred_dir
        )
