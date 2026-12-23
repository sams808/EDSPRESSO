"""Physical-plausibility flags. Results are flagged, never silently corrected or dropped."""

from __future__ import annotations

from dataclasses import asdict, dataclass

import numpy as np

from ..io.elements import symbol
from ..io.model import Analysis, Field

# |sum(wt) - 1| above this is flagged. EDAX normalizes, so any deviation means something is off.
WT_SUM_TOLERANCE = 0.01
# Reporting threshold (not a physical constant): above this fraction of pixels at the dtype limit, warn.
SATURATION_WARN_FRACTION = 0.001
# Reporting threshold: live time above the preset by more than this is flagged (stored values carry ~µs rounding).
LIVE_TIME_TOLERANCE_S = 1e-3


@dataclass
class Flag:
    level: str  # "error" (physically impossible), "warning" (suspicious), "info" (missing / not recorded)
    where: str
    message: str

    def to_dict(self) -> dict:
        return asdict(self)


def check_field(fld: Field) -> list[Flag]:
    out: list[Flag] = []
    w = fld.h5path
    ipr = fld.ipr or {}
    px, py = ipr.get("MicronsPerPixelX"), ipr.get("MicronsPerPixelY")
    if px is None or py is None:
        out.append(Flag("warning", w, "no MicronsPerPixelX/Y: image has no calibrated pixel size"))
    elif px <= 0 or py <= 0:
        out.append(Flag("error", w, f"non-positive pixel size {px} x {py} um"))
    elif abs(py / px - 1) > 1e-4:
        out.append(Flag("info", w, f"non-square pixels: {px:.6f} x {py:.6f} um (Y/X = {py / px:.5f})"))
    host = fld.host or {}
    if host.get("BeamCurrent", None) == 0:
        out.append(Flag("info", w, "beam current not recorded (HOSTPARAMS.BeamCurrent = 0)"))
    if host.get("SpotSize", None) == 0:
        out.append(Flag("info", w, "spot size not recorded (HOSTPARAMS.SpotSize = 0)"))
    params = fld.image_params or {}
    if ipr.get("TiltCorrected") is not None and params.get("TiltCorrected") is not None \
            and int(ipr["TiltCorrected"]) != int(params["TiltCorrected"]):
        out.append(Flag("info", w, f"TiltCorrected differs: FOVIPR={ipr['TiltCorrected']}, "
                                   f"FOVIMAGECOLLECTIONPARAMS={params['TiltCorrected']}"))
    for img in fld.images:
        from .image import saturation
        sat = saturation(img.data)
        for key, lim in (("n_at_max", "dtype_max"), ("n_at_min", "dtype_min")):
            n = sat.get(key, 0)
            if n:
                frac = n / sat["n_pixels"]
                level = "warning" if frac > SATURATION_WARN_FRACTION else "info"
                out.append(Flag(level, w, f"{img.detector} image: {n} pixels ({100 * frac:.3g} %) at the "
                                          f"{img.data.dtype} limit {sat[lim]:g} (possibly clipped at acquisition)"))
    return out


def check_analysis(an: Analysis) -> list[Flag]:
    out: list[Flag] = []
    w = an.h5path
    if an.is_map or an.is_line:  # these explain IsScanSuccessful themselves (core/mapline.py)
        from .mapline import map_flags
        out += map_flags(an)
    elif an.attrs.get("IsScanSuccessful", 1) != 1:
        out.append(Flag("warning", w, f"IsScanSuccessful = {an.attrs.get('IsScanSuccessful')}"))
    sp = an.spectrum
    if sp is not None:
        if not sp.live_time_s > 0:
            out.append(Flag("error", w, f"live time {sp.live_time_s} s is not positive"))
        if np.any(sp.counts < 0):
            out.append(Flag("error", w, f"{int((sp.counts < 0).sum())} channels with negative counts"))
        if int(sp.header.get("NumberOfPoints", sp.n_channels)) != sp.n_channels:
            out.append(Flag("warning", w, f"NumberOfPoints {sp.header.get('NumberOfPoints')} != array length {sp.n_channels}"))
        e0, e1 = sp.energy_kev[0], sp.energy_kev[-1]
        for z, line, e in sp.peak_ids:
            if not e0 <= e <= e1:
                out.append(Flag("error", w, f"peak ID {symbol(z)} {line} at {e:.3f} keV outside acquired range {e0:.3f}-{e1:.3f} keV"))
        if sp.count_rate_kcps == 0 and sp.counts.sum() > 0:
            out.append(Flag("info", w, "count rate not recorded (SPC.CountRate = 0)"))
        if sp.dead_time_recorded is None:
            out.append(Flag("info", w, "dead time not recorded (SPC.DeadTime = 0)"))
        # maps and lines store PresetValue 10 with a nominal live time (FORMAT.md 8-9): not comparable
        # APEX stores live times such as 25.000002 s for a 25 s preset: ignore excesses below 1 ms
        if sp.live_time_s > sp.preset_value_s + LIVE_TIME_TOLERANCE_S and sp.preset_value_s > 0 \
                and not (an.is_map or an.is_line):
            out.append(Flag("warning", w, f"live time {sp.live_time_s:.3f} s exceeds preset {sp.preset_value_s} s"))
    q = an.quant
    if q is not None and q.z.size:
        for step in q.processing:
            out.append(Flag("info", w, f"quant: {step}"))
        s = float(q.wt_frac.sum())
        if abs(s - 1.0) > WT_SUM_TOLERANCE:
            out.append(Flag("warning", w, f"weight fractions sum to {s:.4f} (|sum-1| > {WT_SUM_TOLERANCE})"))
        for z, wf in zip(q.z, q.wt_frac):
            if wf < 0:
                out.append(Flag("error", w, f"negative weight fraction for {symbol(z)}: {wf}"))
        for z, net in zip(q.z, q.net_cps):
            if net < 0:
                out.append(Flag("error", w, f"negative net intensity for {symbol(z)}: {net}"))
        zero = [symbol(z) for z, wf, net in zip(q.z, q.wt_frac, q.net_cps) if wf == 0 and net == 0]
        if zero:
            out.append(Flag("info", w, f"element(s) in the EDAX list with zero result: {', '.join(zero)}"))
    return out
