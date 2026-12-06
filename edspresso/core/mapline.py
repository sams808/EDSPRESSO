"""Checks and derived quantities for spectrum maps and line scans (GUI-independent).

Flags follow core/checks.py: physically impossible -> "error", suspicious -> "warning", missing/not recorded or a
fact the user should know -> "info". Nothing is corrected.
"""

from __future__ import annotations

import dataclasses
import logging

import numpy as np

from ..io.model import Analysis, Spectrum
from .checks import Flag

log = logging.getLogger("edspresso.core")

# Reporting threshold (not a physical constant): mean counts per pixel of the first and last quarter of map rows
# differing by more than this fraction is reported (beam current drift, charging, or a partial last frame).
ROW_DRIFT_NOTE_FRACTION = 0.05


def check_map(an: Analysis) -> list[Flag]:
    m = an.map_data
    if m is None:
        return []
    w = an.h5path
    out = [Flag("info", w, f"live time {m.nominal_live_time_s:g} s is nominal: {m.n_lines * m.n_points} pixels x "
                           f"{m.dwell_us:g} us dwell x {m.n_frames} frames, not a measured live time")]
    if not m.scan_completed and int(an.attrs.get("ScanEndTime", 0)) == 0:
        out.append(Flag("info", w, f"live map ended by the user (IsScanSuccessful = 0, no end time); "
                                   f"{m.n_frames} complete frame(s) recorded per the file"))
    sp = an.spectrum
    if sp is not None and sp.n_channels > m.n_channels:
        above = int(sp.counts[m.n_channels:].sum())
        if above:
            out.append(Flag("info", w, f"the per-pixel spectra stop at channel {m.n_channels - 1} "
                                       f"({m.energy_kev[-1]:.2f} keV); the stored sum spectrum holds {above} more "
                                       f"counts above that, which no pixel spectrum contains"))
    total = m.total_counts
    if total is not None and total.shape == (m.n_lines, m.n_points) and m.n_lines >= 8:
        q = m.n_lines // 4
        top, bottom = float(total[:q].mean()), float(total[-q:].mean())
        if top > 0 and abs(bottom / top - 1) > ROW_DRIFT_NOTE_FRACTION:
            out.append(Flag("info", w, f"mean counts per pixel change from {top:.1f} (top quarter of rows) to "
                                       f"{bottom:.1f} (bottom quarter), {100 * (bottom / top - 1):+.1f} %: beam "
                                       f"current drift, charging or composition"))
    if m.phases:
        idx, notes, unmatched = m.phase_index_map()
        for n in notes:
            out.append(Flag("warning", w, n))
        if unmatched:
            out.append(Flag("warning", w, "phase image colours that match no listed phase: " + ", ".join(unmatched)
                            + "; the saved phase list and phase image disagree, the phase map is not trusted"))
    return out


def check_line(an: Analysis) -> list[Flag]:
    ln = an.line_data
    if ln is None:
        return []
    w = an.h5path
    out = []
    n_reg = int(ln.region.get("NPoints", ln.n_points))
    if n_reg != ln.n_points:
        out.append(Flag("warning", w, f"REGION.NPoints = {n_reg} but {ln.n_points} spectra are stored"))
    elif not ln.scan_completed:
        out.append(Flag("info", w, f"IsScanSuccessful = 0, but all {ln.n_points} points of the line are stored"))
    if np.isfinite(ln.field_width_um):
        expected = float(ln.distance_um[-1]) if ln.distance_um.size else 0.0
        if abs(ln.length_um - expected) > max(1e-3, 0.01 * ln.step_um):
            out.append(Flag("warning", w, f"line length from REGION {ln.length_um:.4f} um differs from the last "
                                          f"stored distance {expected:.4f} um"))
    if np.any(ln.spectra < 0):
        out.append(Flag("error", w, f"{int((ln.spectra < 0).sum())} negative counts in the line spectra"))
    return out


def map_flags(an: Analysis) -> list[Flag]:
    return check_map(an) + check_line(an)


# ---------------------------------------------------------------- spectra of pixels, regions and line points
def _derived(an: Analysis, counts: np.ndarray, energy_kev: np.ndarray, live_time_s: float, label: str, source: str,
             note: str) -> Spectrum:
    """A Spectrum for part of a map or line: the acquisition header of the analysis (kV, WD, angles, calibration)
    with the summed counts. The whole-acquisition count rate does not apply to a part and is set to NaN."""
    sp = an.spectrum
    return dataclasses.replace(sp, counts=counts, energy_kev=energy_kev, live_time_s=live_time_s,
                               count_rate_kcps=float("nan"), dead_time_recorded=None,
                               header={**sp.header, "derived": note}, source=source, label=label)


def map_region_spectrum(an: Analysis, r0: int, r1: int, c0: int, c1: int) -> Spectrum:
    """Sum of the pixel spectra in rows r0..r1-1, columns c0..c1-1 of a map (streamed from SPD, int64 counts).

    Live time = pixels x dwell x frames: nominal, like the map's own (FORMAT.md 8). Channels: those of SPD, which
    stop below the stored sum spectrum's last channel.
    """
    m = an.map_data
    counts = m.region_spectrum(r0, r1, c0, c1)
    n_px = (r1 - r0) * (c1 - c0)
    lt = n_px * m.dwell_us * 1e-6 * m.n_frames
    where = (f"pixel row {r0}, col {c0}" if n_px == 1 else
             f"rows {r0}–{r1 - 1}, cols {c0}–{c1 - 1} ({n_px} px)")
    log.info("map spectrum %s: %s, %d counts, nominal live time %.6g s", an.h5path, where, int(counts.sum()), lt)
    return _derived(an, counts, m.energy_kev, lt, f"{an.label}, {where}",
                    f"{m.source}[{r0}:{r1}, {c0}:{c1}] summed over pixels",
                    f"sum of SPD pixel spectra, {where}; live time nominal = {n_px} px x {m.dwell_us:g} us x "
                    f"{m.n_frames} frames")


def line_point_spectrum(an: Analysis, i: int) -> Spectrum:
    """Spectrum of point i of a line scan, as stored (LSD); live time = the dwell per point (FORMAT.md 9, H strong)."""
    ln = an.line_data
    if not 0 <= i < ln.n_points:
        raise IndexError(f"point {i} outside 0..{ln.n_points - 1}")
    d = float(ln.distance_um[i])
    return _derived(an, np.asarray(ln.spectra[i], dtype=np.int64), ln.energy_kev, ln.dwell_s,
                    f"{an.label}, point {i} ({d:.3f} µm)", f"{ln.source}[0, {i}]",
                    f"LSD point {i} at {d:.4f} um along the line; live time = dwell per point {ln.dwell_s:g} s")
