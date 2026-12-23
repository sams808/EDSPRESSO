"""Metadata exports: one JSON sidecar per analysis and a one-row-per-analysis project summary CSV."""

from __future__ import annotations

import csv
import json
import logging
from pathlib import Path

from ..core.checks import check_analysis, check_field
from ..core.composition import edax_list_flags
from ..core.metadata import (analysis_entries, field_entries, jsonable, project_entries, provenance,
                             raw_metadata, specimen_entries, summary_row)
from ..io.model import Analysis, Field, Project, Specimen
from .paths import ensure_not_raw, safe_name

log = logging.getLogger("edspresso.export")


def analysis_metadata_dict(p: Project, s: Specimen, f: Field, a: Analysis) -> dict:
    return {
        **provenance(),
        "source_file": str(p.path),
        "h5_path": a.h5path,
        "processing": [],  # metadata export applies no processing
        "decoded": {
            "project": [e.to_dict() for e in project_entries(p)],
            "specimen": [e.to_dict() for e in specimen_entries(s)],
            "field": [e.to_dict() for e in field_entries(f)],
            "analysis": [e.to_dict() for e in analysis_entries(a)],
        },
        "flags": [fl.to_dict() for fl in check_field(f) + check_analysis(a) + edax_list_flags(a)],
        "raw": jsonable({"field": raw_metadata(f), "analysis": raw_metadata(a)}),
    }


def write_analysis_json(p: Project, s: Specimen, f: Field, a: Analysis, out_dir: Path) -> Path:
    out_dir = ensure_not_raw(out_dir, p.path)
    out_dir.mkdir(parents=True, exist_ok=True)
    path = out_dir / f"{safe_name(f.name)}__{safe_name(a.name)}.metadata.json"
    path.write_text(json.dumps(analysis_metadata_dict(p, s, f, a), indent=2, ensure_ascii=False), encoding="utf-8")
    log.info("wrote %s", path)
    return path


def write_summary_csv(p: Project, out_path: Path) -> Path:
    out_path = ensure_not_raw(out_path, p.path)
    rows = [summary_row(p, s, f, a) for s, f, a in p.iter_analyses()]
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()) if rows else ["project"])
        w.writeheader()
        w.writerows(rows)
    log.info("wrote %s (%d rows)", out_path, len(rows))
    return out_path


def export_metadata(p: Project, out_dir: Path) -> list[Path]:
    """Per-analysis JSON (in <out>/<field>/) + project summary CSV (in <out>/)."""
    written = []
    for s, f, a in p.iter_analyses():
        written.append(write_analysis_json(p, s, f, a, Path(out_dir) / safe_name(f.name)))
    written.append(write_summary_csv(p, Path(out_dir) / f"{safe_name(p.name)}_summary.csv"))
    return written
