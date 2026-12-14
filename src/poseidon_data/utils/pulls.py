"""Shared helpers for discovering DataStream raw pulls and managing pull manifests."""

import json
import os
import re
from pathlib import Path
from typing import Any

DATE_DIR_RE = re.compile(r"^\d{4}-\d{2}-\d{2}$")
MANIFEST_FILENAME = "manifest.json"
MANIFEST_SCHEMA_VERSION = 1

_LEGACY_PREFIXES: dict[str, str] = {
    "observations": "Observations_for_variable",
    "locations": "Locations_for_variable",
    "metadata": "Metadata_for_variable",
}


def is_date_dir(path: Path) -> bool:
    """Return True if ``path`` is a directory named ``YYYY-MM-DD``."""
    return path.is_dir() and bool(DATE_DIR_RE.match(path.name))


def has_raw_content(raw_dir: Path) -> bool:
    """Return True if ``raw_dir`` contains a manifest or any DataStream CSV files."""
    if not raw_dir.is_dir():
        return False
    if (raw_dir / MANIFEST_FILENAME).is_file():
        return True
    for pattern in (
        "metadata_*.csv",
        "observations_*.csv",
        "locations_*.csv",
        "Observations_for_variable_*.csv",
        "Locations_for_variable_*.csv",
        "Metadata_for_variable_*.csv",
    ):
        if next(raw_dir.glob(pattern), None) is not None:
            return True
    return False


def discover_raw_pulls(
    data_dir: Path | str,
    *,
    require_content: bool = True,
) -> list[Path]:
    """Return chronologically sorted ``<data_dir>/<YYYY-MM-DD>/raw`` directories.

    Non-date directories (including ``consolidated/``) and date directories
    without a ``raw/`` folder are ignored.
    """
    root = Path(data_dir)
    if not root.is_dir():
        return []

    raw_dirs: list[Path] = []
    for entry in sorted(root.iterdir(), key=lambda p: p.name):
        if not is_date_dir(entry):
            continue
        raw_dir = entry / "raw"
        if not raw_dir.is_dir():
            continue
        if require_content and not has_raw_content(raw_dir):
            continue
        raw_dirs.append(raw_dir)
    return raw_dirs


def find_pull_file(
    raw_dir: Path,
    kind: str,
    stem: str,
    legacy_stem: str,
) -> Path | None:
    """Locate a modern or legacy CSV file inside a raw pull directory.

    Parameters
    ----------
    kind : {'observations', 'locations', 'metadata'}
    stem : Modern kebab-case variable stem (e.g. ``'nitrate'``).
    legacy_stem : Legacy underscore variable name (e.g. ``'Nitrate'``).
    """
    if kind not in _LEGACY_PREFIXES:
        raise ValueError(f"Unknown pull file kind: {kind!r}")

    candidates = (
        raw_dir / f"{kind}_{stem}.csv",
        raw_dir / f"{_LEGACY_PREFIXES[kind]}_{legacy_stem}.csv",
    )
    for path in candidates:
        if path.is_file():
            return path
    return None


def load_manifest(raw_dir: Path) -> dict[str, Any] | None:
    """Load ``manifest.json`` from ``raw_dir`` if present, else return ``None``."""
    path = raw_dir / MANIFEST_FILENAME
    if not path.is_file():
        return None
    with path.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def save_manifest_atomic(raw_dir: Path, manifest: dict[str, Any]) -> Path:
    """Atomically write ``manifest.json`` into ``raw_dir`` via temp file + ``os.replace``."""
    raw_dir.mkdir(parents=True, exist_ok=True)
    target = raw_dir / MANIFEST_FILENAME
    tmp = raw_dir / f".{MANIFEST_FILENAME}.tmp"
    with tmp.open("w", encoding="utf-8") as fh:
        json.dump(manifest, fh, indent=2, sort_keys=True)
        fh.write("\n")
    os.replace(tmp, target)
    return target
