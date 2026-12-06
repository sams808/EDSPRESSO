"""Checks and derived quantities for spectrum maps and line scans (GUI-independent).

Flags follow core/checks.py: physically impossible -> "error", suspicious -> "warning", missing/not recorded or a
fact the user should know -> "info". Nothing is corrected.
"""

from __future__ import annotations

import numpy as np

from ..io.model import Analysis
from .checks import Flag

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
