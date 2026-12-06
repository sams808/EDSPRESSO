"""Where outputs go. Raw files are never written to; outputs never go inside a 'raw' folder."""

from __future__ import annotations

import re
from pathlib import Path


def default_output_dir(raw_path: Path, kind: str = "processed") -> Path:
    """Sibling output folder for a raw file, one subfolder per source file.

    .../SEM/raw/reference.edaxh5 -> .../SEM/<kind>/reference   (raw/ folder kept clean)
    .../data/reference.edaxh5    -> .../data/<kind>/reference
    """
    raw_path = Path(raw_path).resolve()
    base = raw_path.parent.parent if raw_path.parent.name.lower() == "raw" else raw_path.parent
    return base / kind / raw_path.stem


_GREEK = {"α": "a", "β": "b", "γ": "g", "ζ": "z", "η": "eta", "μ": "u", "µ": "u"}


def safe_name(name: str) -> str:
    """Group names -> file-system-safe names (spaces kept as '_')."""
    for g, a in _GREEK.items():
        name = name.replace(g, a)
    s = re.sub(r'[<>:"/\\|?*\x00-\x1f]', "_", name).strip()
    return re.sub(r"\s+", "_", s) or "unnamed"


def ensure_not_raw(out_dir: Path, raw_path: Path) -> Path:
    out_dir = Path(out_dir).resolve()
    if out_dir == Path(raw_path).resolve():
        raise ValueError("output path equals the raw file path")
    return out_dir
