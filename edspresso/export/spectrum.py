"""Spectrum data exports: CSV (energy_keV, counts) and EMSA/MSA 1.0 (EMSA/MAS spectral data file format)."""

from __future__ import annotations

import logging
from datetime import datetime
from pathlib import Path

import numpy as np

from .. import APP_NAME, __version__
from ..io.model import Spectrum

log = logging.getLogger("edspresso.export")


def write_spectrum_csv(spec: Spectrum, path: Path, y: np.ndarray | None = None, y_name: str = "counts",
                       processing: list[dict] | None = None) -> Path:
    """Raw counts by default. If `y` is given (normalized data), its name and processing go in the header."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    vals = spec.counts if y is None else y
    with path.open("w", encoding="utf-8", newline="") as fh:
        fh.write(f"# {APP_NAME} {__version__}, {datetime.now():%Y-%m-%d %H:%M:%S}\n")
        fh.write(f"# source: {spec.source}\n")
        fh.write(f"# label: {spec.label}\n")
        fh.write(f"# live_time_s: {spec.live_time_s}\n")
        fh.write(f"# ev_per_channel: {spec.ev_per_channel}; offset_ev: {spec.offset_ev}; energy = offset + i*ev_per_channel\n")
        fh.write(f"# processing: {processing or 'none (raw counts as stored)'}\n")
        fh.write(f"energy_keV,{y_name}\n")
        fmt = "{:.5f},{:d}\n" if y is None else "{:.5f},{:.9g}\n"
        for e, c in zip(spec.energy_kev, vals):
            fh.write(fmt.format(e, int(c) if y is None else float(c)))
    log.info("wrote %s (%d channels)", path, len(vals))
    return path


def _kw(key: str, value) -> str:
    line = f"#{key:<12}: {value}"
    return line[:80]


def write_msa(spec: Spectrum, path: Path, title: str | None = None, owner: str = "") -> Path:
    """EMSA/MAS spectral data file, version 1.0, DATATYPE XY, energy in eV. Raw counts only.

    Only values that are verified in docs/FORMAT.md are written as keywords; the real time
    (preset, a hypothesis) is given as a comment, not as #REALTIME.
    """
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    t = spec.collect_time or datetime.now()
    lines = [
        _kw("FORMAT", "EMSA/MAS Spectral Data File"),
        _kw("VERSION", "1.0"),
        _kw("TITLE", (title or spec.label)[:64]),
        _kw("DATE", t.strftime("%d-%b-%Y").upper()),
        _kw("TIME", t.strftime("%H:%M")),
        _kw("OWNER", owner),
        _kw("NPOINTS", spec.n_channels),
        _kw("NCOLUMNS", 1),
        _kw("XUNITS", "eV"),
        _kw("YUNITS", "counts"),
        _kw("DATATYPE", "XY"),
        _kw("XPERCHAN", f"{spec.ev_per_channel:g}"),
        _kw("OFFSET", f"{spec.offset_ev:g}"),
        _kw("SIGNALTYPE", "EDS_SEM"),
        _kw("BEAMKV", f"{spec.hv_kv:g}"),
        _kw("LIVETIME", f"{spec.live_time_s:g}"),
        _kw("ELEVANGLE", f"{spec.elevation_deg:g}"),
        _kw("COMMENT", f"{APP_NAME} {__version__}; date/time = instrument clock (US Pacific wall time, unsynchronised, about ±5 min)"),
        _kw("COMMENT", f"take-off angle {spec.takeoff_deg:g} deg; WD {spec.wd_mm:g} mm"),
        _kw("COMMENT", f"preset {spec.preset_value_s:g} s (APEX PresetValue)"),
        _kw("COMMENT", f"source {spec.source[-60:]}"),
        _kw("SPECTRUM", "Spectral Data Starts Here"),
    ]
    ev = spec.offset_ev + np.arange(spec.n_channels) * spec.ev_per_channel
    lines += [f"{e:.4f}, {int(c)}" for e, c in zip(ev, spec.counts)]
    lines.append(_kw("ENDOFDATA", ""))
    path.write_text("\r\n".join(lines) + "\r\n", encoding="ascii", errors="replace")
    log.info("wrote %s (EMSA/MSA, %d channels)", path, spec.n_channels)
    return path


def read_msa(path: Path) -> tuple[dict, np.ndarray, np.ndarray]:
    """Minimal EMSA reader used to round-trip-test write_msa: (keywords, x, y)."""
    kw, xs, ys, data = {}, [], [], False
    for line in Path(path).read_text(encoding="ascii").splitlines():
        if line.startswith("#"):
            k, _, v = line[1:].partition(":")
            k = k.strip()
            if k == "SPECTRUM":
                data = True
            elif k == "ENDOFDATA":
                data = False
            else:
                kw.setdefault(k, v.strip())
        elif data and line.strip():
            a, b = line.split(",")
            xs.append(float(a))
            ys.append(float(b))
    return kw, np.array(xs), np.array(ys)
