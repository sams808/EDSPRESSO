"""Decoded metadata (value + unit + source field + status), summary rows and methods text.

Status values: "V" verified (docs/FORMAT.md), "H" hypothesis, "derived" computed here from
file values (formula given in the note), "not recorded" (field present but 0/empty),
"raw" (shown as stored, meaning or unit unknown), "user" (given in the app, not in the file).
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
from datetime import datetime
from typing import Any

import numpy as np

from .. import APP_NAME, __version__
from ..io import units
from ..io.elements import symbol
from ..io.h5util import f32_to_float
from ..io.model import ORIGINAL_NAME_ATTR, Analysis, Field, Project, Specimen


@dataclass
class Entry:
    section: str
    quantity: str
    value: Any
    unit: str = ""
    source: str = ""
    status: str = "V"
    note: str = ""

    def to_dict(self) -> dict:
        d = asdict(self)
        d["value"] = jsonable(self.value)
        return d


def jsonable(v: Any) -> Any:
    if isinstance(v, np.ndarray):
        if v.dtype == np.float32:
            return [f32_to_float(x) for x in v.ravel()] if v.ndim <= 1 else [jsonable(r) for r in v]
        return v.tolist()
    if isinstance(v, np.float32):
        return f32_to_float(v)
    if isinstance(v, np.generic):
        return v.item()
    if isinstance(v, bytes):
        return v.decode("latin-1")
    if isinstance(v, datetime):
        return v.isoformat(sep=" ")
    if isinstance(v, dict):
        return {k: jsonable(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [jsonable(x) for x in v]
    if isinstance(v, float) and not np.isfinite(v):
        return None
    return v


def _nr(value, missing=0):
    """None when a field holds the 'not recorded' value."""
    return None if value is None or value == missing else value


def project_entries(p: Project) -> list[Entry]:
    a = p.attrs
    return [
        Entry("Project", "Name", a.get("Name"), source="@Name"),
        Entry("Project", "Software", f"EDAX APEX {a.get('PRODUCT_VERSION')}", source="@PRODUCT_VERSION"),
        Entry("Project", "Created", p.timestamp, units.CLOCK_UNIT, "@TimeStamp (.NET ticks)", "V", units.CLOCK_NOTE),
        Entry("Project", "User", f"{a.get('UserFirstName', '')} {a.get('UserLastName', '')} ({a.get('UserId', '')})".strip(),
              source="@UserFirstName/@UserLastName/@UserId"),
        Entry("Project", "File", str(p.path), source="filesystem"),
    ]


def _given_name(section: str, node) -> list[Entry]:
    """After the item's Name (the one now in the file): its original name when it was renamed in the file, and the
    name kept in the app only when the file could not be written."""
    out = []
    if node.original_name is not None:
        out.append(Entry(section, "Original name", node.original_name,
                         source=f"@{ORIGINAL_NAME_ATTR} (kept in the file by {APP_NAME})",
                         note="the name before Project panel > Rename; Original name puts it back"))
    if node.name != node.stored_name:
        out.append(Entry(section, "Name given in the app", node.name, source="user (Project panel > Rename)",
                         status="user", note="not in the file, which could not be written: the Name above is the "
                                             "stored one"))
    return out


def specimen_entries(s: Specimen) -> list[Entry]:
    a = s.attrs
    return [
        Entry("Specimen", "Name", a.get("Name"), source="@Name"),
        *_given_name("Specimen", s),
        Entry("Specimen", "Thickness", a.get("Thickness"), "?", "@Thickness", "raw", "unit not stated in the file"),
        Entry("Specimen", "X tilt", a.get("XTilt"), "deg", "@XTilt", "H"),
        Entry("Specimen", "Y tilt", a.get("YTilt"), "deg", "@YTilt", "H"),
        Entry("Specimen", "Quant method code", a.get("QuantMethod"), "", "@QuantMethod", "raw", "meaning unknown"),
        Entry("Specimen", "Created", s.timestamp, units.CLOCK_UNIT, "@TimeStamp", "V", units.CLOCK_NOTE),
    ]


def field_entries(f: Field) -> list[Entry]:
    out = [Entry("Field", "Name", f.stored_name, source="@Name"),
           *_given_name("Field", f),
           Entry("Field", "Image time", f.timestamp, units.CLOCK_UNIT, "@TimeStamp", "V", units.CLOCK_NOTE)]
    ip, ipr, h = f.image_params or {}, f.ipr or {}, f.host or {}
    if f.image_shape is not None:
        det = ip.get("DetectorLabel", b"")
        out += [
            Entry("Image", "Detector", det.decode("latin-1") if isinstance(det, bytes) else det, "",
                  "FOVIMAGECOLLECTIONPARAMS.DetectorLabel"),
            Entry("Image", "Size (rows x cols)", "x".join(map(str, f.image_shape)), "px", "FOVIMAGE.shape"),
            Entry("Image", "Images (detectors)", ", ".join(i.detector for i in f.images), "",
                  "every electron image of the field (Field.images)"),
            Entry("Image", "Pixel size X", ipr.get("MicronsPerPixelX"), "um/px", "FOVIPR.MicronsPerPixelX"),
            Entry("Image", "Pixel size Y", ipr.get("MicronsPerPixelY"), "um/px", "FOVIPR.MicronsPerPixelY"),
            Entry("Image", "Field width", ip.get("mmFieldWidth", np.nan) * 1000, "um", "FOVIMAGECOLLECTIONPARAMS.mmFieldWidth x 1000"),
            Entry("Image", "Field height", ip.get("mmFieldHeight", np.nan) * 1000, "um", "FOVIMAGECOLLECTIONPARAMS.mmFieldHeight x 1000"),
            Entry("Image", "Frames / reads", f"{ip.get('Frames')} / {ip.get('Reads')}", "", "FOVIMAGECOLLECTIONPARAMS.Frames/Reads", "raw"),
            Entry("Image", "Magnification", ipr.get("Magnification"), "x", "FOVIPR.Magnification"),
            Entry("Image", "Accelerating voltage", units.kvolt_to_kv(ipr["KVolt"]) if "KVolt" in ipr else None, "kV", "FOVIPR.KVolt / 10"),
            Entry("Image", "Working distance", units.wd_raw_to_mm(ipr["WorkingDistance"]) if "WorkingDistance" in ipr else None,
                  "mm", "FOVIPR.WorkingDistance / 100"),
        ]
    if h:
        out += _host_entries("Stage / column", "HOSTPARAMS", h)
    if f.extras:
        out.append(Entry("Field", "Unrecognised children", f.extras, "", "raw view", "raw"))
    return out


def _host_entries(section: str, src: str, h: dict) -> list[Entry]:
    return [
        Entry(section, "Stage X", h.get("StageXPosition"), "mm", f"{src}.StageXPosition", "H", "unit and axis sign not verified"),
        Entry(section, "Stage Y", h.get("StageYPosition"), "mm", f"{src}.StageYPosition", "H", "unit and axis sign not verified"),
        Entry(section, "Stage Z", h.get("StageZPosition"), "mm", f"{src}.StageZPosition", "H"),
        Entry(section, "Rotation", h.get("Rotation"), "deg", f"{src}.Rotation", "H"),
        Entry(section, "Tilt", h.get("Tilt"), "deg", f"{src}.Tilt", "H"),
        Entry(section, "Magnification", h.get("Magnification"), "x", f"{src}.Magnification"),
        Entry(section, "Accelerating voltage", h.get("KV"), "kV", f"{src}.KV"),
        Entry(section, "Working distance", h.get("WD"), "mm", f"{src}.WD"),
        Entry(section, "Spot size", _nr(h.get("SpotSize")), "", f"{src}.SpotSize",
              "not recorded" if not h.get("SpotSize") else "raw"),
        Entry(section, "Beam current", _nr(h.get("BeamCurrent")), "?", f"{src}.BeamCurrent",
              "not recorded" if not h.get("BeamCurrent") else "raw"),
    ]


def analysis_entries(a: Analysis) -> list[Entry]:
    out = [
        Entry("Analysis", "Name", a.stored_name, source="@Name"),
        *_given_name("Analysis", a),
        Entry("Analysis", "Type", a.kind, "", f"@SamplingRegionType = {a.sampling_region_type}",
              "V" if a.sampling_region_type == 4 else "raw"),
        Entry("Analysis", "Scan successful", a.attrs.get("IsScanSuccessful"), "", "@IsScanSuccessful"),
        Entry("Analysis", "Scan end", a.scan_end, units.CLOCK_UNIT, "@ScanEndTime", "V", units.CLOCK_NOTE),
    ]
    if a.region:
        # REGION has one of three shapes (FORMAT.md 7): line (X1, Y1, X2, Y2: V), area (X, Y, Width, Height: H strong),
        # spot (X, Y: H strong); live maps have none
        r = a.region
        um = a.region_um or {}
        if "X1" in r:
            out.append(Entry("Analysis", "Line (X1, Y1, X2, Y2)", (r["X1"], r["Y1"], r["X2"], r["Y2"]),
                             "fraction of FOV", "REGION", "V"))
            if um:
                out.append(Entry("Analysis", "Line start, end", (um["x1"], um["y1"], um["x2"], um["y2"]), "µm",
                                 "REGION x FOVIMAGECOLLECTIONPARAMS.mmFieldWidth/Height", "V"))
            out += [Entry("Analysis", "Points", r.get("NPoints"), "", "REGION.NPoints", "V"),
                    Entry("Analysis", "Step", r.get("Step"), "µm", "REGION.Step", "V"),
                    Entry("Analysis", "Dwell per point", r.get("PresetDwell"), "s", "REGION.PresetDwell", "H",
                          "FORMAT.md 9: live time = points x dwell")]
        elif "Width" in r:
            out.append(Entry("Analysis", "Region (X, Y, W, H)", (r["X"], r["Y"], r["Width"], r["Height"]),
                             "fraction of FOV", "REGION", "H"))
            if um:
                out.append(Entry("Analysis", "Region (x, y, width, height)",
                                 (um["x"], um["y"], um["width"], um["height"]), "µm",
                                 "REGION x FOVIMAGECOLLECTIONPARAMS.mmFieldWidth/Height", "H"))
        elif "X" in r:
            out.append(Entry("Analysis", "Spot (X, Y)", (r["X"], r["Y"]), "fraction of FOV", "REGION", "H"))
            if um:
                out.append(Entry("Analysis", "Spot (x, y)", (um["x"], um["y"]), "µm",
                                 "REGION x FOVIMAGECOLLECTIONPARAMS.mmFieldWidth/Height", "H"))
    if a.is_map:
        m = a.map_data
        out += [Entry("Map", "Pixels (x × y)", (m.n_points, m.n_lines), "px", "SPD shape", "V"),
                Entry("Map", "Pixel size (x, y)", (m.pixel_um_x, m.pixel_um_y), "µm", "MAPIMAGEIPR.MicronsPerPixelX/Y", "V"),
                Entry("Map", "Channels per pixel", m.n_channels, "", "SPD dtype", "V"),
                Entry("Map", "Dwell per pixel per frame", m.dwell_us, "µs", "SPD@PresetDwell", "H"),
                Entry("Map", "Frames", m.n_frames, "", "SPD@NumberOfFrames", "V"),
                Entry("Map", "Live time (nominal)", m.nominal_live_time_s, "s", "SPC.LiveTime", "V",
                      "pixels x dwell x frames: not a measured live time (FORMAT.md 8)")]
    sp = a.spectrum
    if sp is not None:
        lt, rt = sp.live_time_s, sp.preset_value_s
        # the sum spectrum of a map or line covers many dwells: one preset, start and end time do not describe it
        summed = a.is_map or a.is_line
        why = "not derived: the spectrum is a sum over the map or line points"
        out += [
            Entry("Spectrum", "Acquisition start", sp.collect_time, units.CLOCK_UNIT, "SPC.CollectDateTime", "V",
                  units.CLOCK_NOTE),
            Entry("Spectrum", "Live time", lt, "s", "SPC.LiveTime", "V",
                  "nominal: pixels x dwell x frames" if a.is_map else "points x dwell" if a.is_line else ""),
            Entry("Spectrum", "Preset (real time)", rt, "s", "SPC.PresetValue", "H",
                  "read as a real-time preset (FORMAT.md 5): compare with the scan duration"),
            Entry("Spectrum", "Scan duration (derived)",
                  None if summed else
                  (a.scan_end - sp.collect_time).total_seconds() if a.scan_end and sp.collect_time else None,
                  "s", "@ScanEndTime - SPC.CollectDateTime", "derived", why if summed else ""),
            Entry("Spectrum", "Dead time (recorded)", sp.dead_time_recorded, "", "SPC.DeadTime",
                  "not recorded" if sp.dead_time_recorded is None else "raw"),
            Entry("Spectrum", "Dead-time fraction (derived)", None if summed else 1 - lt / rt if rt > 0 else None, "",
                  "1 - SPC.LiveTime / SPC.PresetValue", "derived", why if summed else "assumes the preset is real time"),
            Entry("Spectrum", "Output count rate", _nr(sp.count_rate_kcps), "kcps", "SPC.CountRate",
                  "not recorded" if not sp.count_rate_kcps else "V", "= sum(counts) / live time / 1000"),
            Entry("Spectrum", "Total counts", int(sp.counts.sum()), "counts", "sum(SPC.SpectrumCounts)", "derived"),
            Entry("Spectrum", "Channels", sp.n_channels, "", "SPC.NumberOfPoints"),
            Entry("Spectrum", "Energy per channel", sp.ev_per_channel, "eV", "SPC.evPch"),
            Entry("Spectrum", "Energy offset", sp.offset_ev, "eV", "SPC.eVOffset"),
            Entry("Spectrum", "Energy range", f"{sp.energy_kev[0]:.3f}-{sp.energy_kev[-1]:.3f}", "keV",
                  "eVOffset + i x evPch", "V"),
            Entry("Spectrum", "Accelerating voltage", sp.hv_kv, "kV", "SPC.KV"),
            Entry("Spectrum", "Working distance", sp.wd_mm, "mm", "SPC.WorkingDistance / 100"),
            Entry("Spectrum", "Take-off angle", sp.takeoff_deg, "deg", "SPC.TakeOffAngle"),
            Entry("Spectrum", "Elevation angle", sp.elevation_deg, "deg", "SPC.ElevationAngle"),
            Entry("Spectrum", "Elevation angle (actual)", sp.header.get("ElevationAngleActual"), "deg",
                  "SPC.ElevationAngleActual", "raw"),
            Entry("Spectrum", "Detector resolution", sp.resolution_ev, "eV", "SPC.DetectorResoultion", "V",
                  "as reported by APEX; reference line not stated"),
            Entry("Spectrum", "Detector type code", sp.header.get("DetectorType"), "", "SPC.DetectorType", "raw"),
            Entry("Spectrum", "Window/layer thicknesses (Al, Au, Si dead, Si live, Ap, Be, Par)",
                  tuple(sp.header.get(k) for k in ("AlThickness", "AuThickness", "SiDeadThickness",
                                                   "SiLiveThickness", "ApThickness", "BeWinThickness", "ParThickness")),
                  "?", "SPC.*Thickness", "raw", "units not stated"),
            Entry("Spectrum", "Elements (EDAX)", ", ".join(sp.elements), "", "SPC.ZAtoms"),
            Entry("Spectrum", "Peak IDs (EDAX)", ", ".join(f"{symbol(z)} {l} {e:.3f}" for z, l, e in sp.peak_ids),
                  "keV", "SPC.*OfPeakIds"),
        ]
    q = a.quant
    if q is not None:
        out += [
            Entry("Quant", "Method code", q.raw.get("QuantMethod"), "", "SPCXML.QuantMethod", "raw", "meaning unknown"),
            Entry("Quant", "Weight fraction sum", float(q.wt_frac.sum()), "", "sum(SPCXML.WeightFractions)", "derived"),
            Entry("Quant", "Background windows", ", ".join(f"{s:.2f}-{e:.2f}" for s, e in q.bg_windows_kev), "keV",
                  "SPCXML.StartEnergy/EndEnergy"),
        ]
    if a.extras:
        out.append(Entry("Analysis", "Unrecognised children", a.extras, "", "raw view", "raw"))
    return out


def node_entries(node) -> list[Entry]:
    if isinstance(node, Project):
        return project_entries(node)
    if isinstance(node, Specimen):
        return specimen_entries(node)
    if isinstance(node, Field):
        return field_entries(node)
    if isinstance(node, Analysis):
        return analysis_entries(node)
    raise TypeError(type(node))


def raw_metadata(node) -> dict[str, Any]:
    """Everything stored for a node: attributes plus all compound records (bulk arrays excluded)."""
    out: dict[str, Any] = {"attrs": node.attrs}
    if isinstance(node, Field):
        out.update({"FOVIMAGECOLLECTIONPARAMS": node.image_params, "FOVIPR": node.ipr, "HOSTPARAMS": node.host,
                    "FOVIMAGE": {"shape": node.image_shape, "note": "pixel data exported separately"}})
    elif isinstance(node, Analysis):
        q = node.quant
        out.update({"HOSTPARAMS": node.host, "REGION": node.region,
                    "SPC": node.spc_header, "SPC.SpectrumCounts": "exported separately (spectrum data)",
                    "SPCXML": q.raw if q is not None else None})
    if getattr(node, "extras", None):
        out["unrecognised_children"] = {p: _raw_dict(node, p) for p in node.extras}
    return out


def _raw_dict(node, h5path: str) -> dict:
    r = node.raw(h5path.rsplit("/", 1)[-1]) if h5path.startswith(node.h5path + "/") else None
    return asdict(r) if r is not None else {"path": h5path}


def summary_row(p: Project, s: Specimen, f: Field, a: Analysis) -> dict[str, Any]:
    sp, q, ip, ipr, h = a.spectrum, a.quant, f.image_params or {}, f.ipr or {}, (a.host or f.host or {})
    det = ip.get("DetectorLabel", b"")
    row = {
        "project": p.name, "specimen": s.name, "field": f.name, "analysis": a.name, "analysis_type": a.kind,
        "scan_start": sp.collect_time if sp else None, "scan_end": a.scan_end,
        "hv_kv": sp.hv_kv if sp else h.get("KV"), "wd_mm": sp.wd_mm if sp else h.get("WD"),
        "magnification": h.get("Magnification"),
        "live_time_s": sp.live_time_s if sp else None,
        "preset_real_time_s": sp.preset_value_s if sp else None,
        "dead_time_recorded": sp.dead_time_recorded if sp else None,
        "dead_time_frac_derived_1-LT/preset": (1 - sp.live_time_s / sp.preset_value_s) if sp and sp.preset_value_s > 0 else None,
        "count_rate_kcps": sp.count_rate_kcps if sp else None,
        "takeoff_deg": sp.takeoff_deg if sp else None,
        "detector_resolution_ev": sp.resolution_ev if sp else None,
        "image_detector": det.decode("latin-1") if isinstance(det, bytes) else det,
        "pixel_um_x": ipr.get("MicronsPerPixelX"), "pixel_um_y": ipr.get("MicronsPerPixelY"),
        "field_width_um": ip.get("mmFieldWidth", np.nan) * 1000, "field_height_um": ip.get("mmFieldHeight", np.nan) * 1000,
        "stage_x_mm": h.get("StageXPosition"), "stage_y_mm": h.get("StageYPosition"), "stage_z_mm": h.get("StageZPosition"),
        "beam_current_recorded": _nr(h.get("BeamCurrent")),
        "n_channels": sp.n_channels if sp else None, "ev_per_channel": sp.ev_per_channel if sp else None,
        "elements_edax": " ".join(sp.elements) if sp else None,
        "wt_frac_sum": float(q.wt_frac.sum()) if q is not None else None,
        "source_file": str(p.path), "h5_path": a.h5path,
    }
    return {k: jsonable(v) for k, v in row.items()}


def _rng(values, fmt: str, unit: str = "") -> str | None:
    vals = sorted({round(float(v), 6) for v in values if v is not None and np.isfinite(v)})
    if not vals:
        return None
    s = format(vals[0], fmt) if len(vals) == 1 else f"{format(vals[0], fmt)}–{format(vals[-1], fmt)}"
    return f"{s}{unit}"


BLANK = "[not in file]"


def methods_text(p: Project, analyses: list[tuple[Specimen, Field, Analysis]] | None = None) -> str:
    """Acquisition-conditions paragraph built only from values in the file; anything missing stays a blank."""
    items = list(analyses) if analyses is not None else list(p.iter_analyses())
    fields = {f.h5path: f for _, f, _ in items}.values()
    specs = [a.spectrum for _, _, a in items if a.spectrum is not None]
    dets = sorted({i.detector for f in fields for i in f.images} - {""})
    kv = _rng([s.hv_kv for s in specs] or [(f.host or {}).get("KV") for f in fields], ".1f", " kV")
    wd = _rng([s.wd_mm for s in specs] or [(f.host or {}).get("WD") for f in fields], ".2f", " mm")
    mag = _rng([(f.ipr or {}).get("Magnification") for f in fields], ".0f", "×")
    fw = _rng([(f.image_params or {}).get("mmFieldWidth", np.nan) * 1000 for f in fields], ".0f")
    fh = _rng([(f.image_params or {}).get("mmFieldHeight", np.nan) * 1000 for f in fields], ".0f")
    res = sorted({f.image_shape for f in fields if f.image_shape})
    toa = _rng([s.takeoff_deg for s in specs], ".2f", "°")
    lt = _rng([s.live_time_s for s in specs], ".1f", " s")
    preset = _rng([s.preset_value_s for s in specs], ".0f", " s")
    erange = _rng([s.energy_kev[-1] for s in specs], ".2f", " keV")
    evch = _rng([s.ev_per_channel for s in specs], ".0f", " eV")
    dres = _rng([s.resolution_ev for s in specs], ".1f", " eV")
    cur = _rng([_nr((a.host or {}).get("BeamCurrent")) for _, _, a in items], ".3g")
    kinds = sorted({a.kind for _, _, a in items})
    b = lambda x: x if x else BLANK  # noqa: E731

    img = (f"Electron images were recorded with the {', '.join(dets) or BLANK} detector "
           f"at {b(mag)} magnification (field of view {b(fw)} × {b(fh)} µm, "
           f"{', '.join(f'{c} × {r}' for r, c in res) or BLANK} pixels).") if fields else ""
    text = (
        f"Scanning electron microscopy was carried out on a {BLANK} SEM with an EDAX energy-dispersive X-ray "
        f"spectrometer ({BLANK} detector), controlled by EDAX APEX {b(p.product_version)}. "
        f"The accelerating voltage was {b(kv)} and the working distance {b(wd)}; the beam current was {b(cur)}. "
        f"{img} "
        f"EDS spectra ({len(specs)} × {', '.join(kinds) or BLANK}) were acquired at a take-off angle of {b(toa)} "
        f"with a live time of {b(lt)} per spectrum (acquisition preset {b(preset)}), over 0–{b(erange)} "
        f"at {b(evch)} per channel. The detector energy resolution reported by APEX was {b(dres)}."
    )
    return " ".join(text.split())


def provenance() -> dict[str, Any]:
    return {"app": APP_NAME, "version": __version__, "generated": datetime.now().isoformat(sep=" ", timespec="seconds")}
