"""Batch operations shared by the CLI and the GUI: spectra, quant, ROI tables and ratio plots."""

from __future__ import annotations

import csv
import logging
from dataclasses import dataclass
from pathlib import Path

from .core import lines as xlines
from .core.checks import Flag
from .core.quant import QuantTable, quant_table
from .core.spectrum import ROI, ROIResult, default_roi, integrate_roi, ratio
from .export.figures import save_figure
from .export.image import export_micrograph, write_raw_tiff
from .export.paths import safe_name
from .export.spectrum import write_msa, write_spectrum_csv
from .export.tables import write_quant_csv, write_quant_xlsx, write_roi_csv
from .io.elements import atomic_number
from .io.model import Analysis, Project
from .plot.image import MicrographOptions
from .plot.ratio import RatioPoint, draw_ratio
from .plot.spectrum import SpectrumPlotOptions, draw_spectra, new_figure

log = logging.getLogger("edspresso.batch")


def analyses(project: Project) -> list[Analysis]:
    return [a for _, _, a in project.iter_analyses() if a.spectrum is not None]


def export_spectra(project: Project, out: Path, overlay: bool = True) -> list[Path]:
    """Per analysis: raw CSV, EMSA/MSA, figure (EDAX elements marked). Plus an all-spectra overlay in cps."""
    written = []
    ans = analyses(project)
    for a in ans:
        sp = a.spectrum
        d = Path(out) / safe_name(a.h5path.rsplit("/", 2)[-2])
        base = d / f"{safe_name(a.h5path.rsplit('/', 2)[-2])}__{safe_name(a.name)}"
        written.append(write_spectrum_csv(sp, base.with_name(base.name + ".csv")))
        written.append(write_msa(sp, base.with_name(base.name + ".msa")))
        fig = new_figure(160, 90)
        rec = draw_spectra(fig, [sp], SpectrumPlotOptions(elements=sp.z_identified, show_legend=False, title=sp.label))
        written += save_figure(fig, base.with_name(base.name + "_spectrum"), rec)
    if overlay and len(ans) > 1:
        specs = [a.spectrum for a in ans]
        z = sorted({z for s in specs for z in s.z_identified})
        fig = new_figure(180, 100)
        rec = draw_spectra(fig, specs, SpectrumPlotOptions(normalization="live_time", elements=z,
                                                           emax_kev=max(s.hv_kv for s in specs)))
        written += save_figure(fig, Path(out) / "overlay_all_cps", rec)
    return written


def export_images(project: Project, out: Path, opts: MicrographOptions | None = None) -> list[Path]:
    """Per field: raw TIFF (stored array, pixel size in resolution tags) + annotated figure (PDF/SVG/PNG/JSON)."""
    written = []
    from dataclasses import replace
    for _, f in project.iter_fields():
        for img in f.images:  # every detector (SE, BSE, ...)
            d = Path(out) / safe_name(f.name)
            stem = f"{safe_name(f.name)}_{safe_name(img.detector) or 'image'}"
            written += write_raw_tiff(img, d / f"{stem}_raw.tif")
            written += export_micrograph(f, d / stem, replace(opts or MicrographOptions(), detector=img.detector))
    return written


def export_maps_and_lines(project: Project, out: Path, cube_npy: bool = False) -> list[Path]:
    """Per map: element/total/electron TIFFs, totals CSV, figure; per line scan: profile and spectra CSVs, figure."""
    from .export.mapline import export_line, export_map
    from .plot.mapline import LineFigureOptions, MapFigureOptions
    written = []
    for _, f, a in project.iter_analyses():
        d = Path(out) / safe_name(f.name)
        stem = f"{safe_name(f.name)}__{safe_name(a.name)}"
        if a.is_map:
            written += export_map(a.map_data, d, stem, MapFigureOptions(title=a.label), cube_npy=cube_npy)
        elif a.is_line:
            written += export_line(a.line_data, d, stem, LineFigureOptions(title=a.label))
    return written


def quant_tables(project: Project) -> list[QuantTable]:
    return [quant_table(a.quant, a.label) for a in analyses(project) if a.quant is not None]


def export_quant(project: Project, out: Path) -> list[Path]:
    tabs = quant_tables(project)
    if not tabs:
        return []
    stem = safe_name(project.name)
    return [write_quant_xlsx(tabs, Path(out) / f"{stem}_quant.xlsx"), write_quant_csv(tabs, Path(out) / f"{stem}_quant_long.csv")]


def parse_roi_spec(spec: str) -> tuple[int, str | None]:
    """'Se' -> (34, None); 'Se:L' -> (34, 'L')."""
    sym, _, fam = spec.partition(":")
    return atomic_number(sym), (fam.strip().upper() or None)


def series_rois(ans: list[Analysis], specs: list[str]) -> tuple[list[ROI], list[Flag]]:
    """One ROI set for all spectra (identical windows across a series).

    Line family: the one given, else EDAX's shell for that element in the first spectrum that
    quantified it, else lines.main_line(). Background windows avoid the union of all identified
    elements and the ROI elements. The first spectrum's resolution and beam energy are used;
    differences between spectra are flagged.
    """
    flags: list[Flag] = []
    ref = ans[0].spectrum
    for a in ans[1:]:
        s = a.spectrum
        if abs(s.resolution_ev - ref.resolution_ev) > 0.5 or s.hv_kv != ref.hv_kv or s.ev_per_channel != ref.ev_per_channel:
            flags.append(Flag("warning", a.label, "detector resolution / beam energy / channel width differ from the first "
                                                  "spectrum: the shared ROI windows were built on the first one"))
    zs = [parse_roi_spec(s) for s in specs]
    avoid = sorted({z for a in ans for z in a.spectrum.z_identified} | {z for z, _ in zs})
    rois = []
    for z, fam in zs:
        if fam is None:
            for a in ans:
                q = a.quant
                if q is not None and z in q.z.tolist():
                    fam = q.shell[q.z.tolist().index(z)]
                    break
        line = xlines.main_line(z, ref.hv_kv, family=fam)
        if line is None:
            raise ValueError(f"no excited {fam or ''} line for Z={z} at {ref.hv_kv} kV")
        rois.append(default_roi(ref, line, avoid_z=avoid))
    return rois, flags


def roi_results(ans: list[Analysis], rois: list[ROI]) -> list[ROIResult]:
    out = []
    for a in ans:
        z_check = sorted(set(a.spectrum.z_identified) | {atomic_number(r.line.split()[0]) for r in rois})
        for r in rois:
            out.append(integrate_roi(a.spectrum, r, check_z=z_check, own_z=atomic_number(r.line.split()[0])))
    return out


def read_nominal(path: Path) -> dict[str, float]:
    """CSV with columns `name,value` (name = field name or 'field / analysis' label). User-supplied."""
    out = {}
    with Path(path).open(encoding="utf-8-sig") as fh:
        for row in csv.reader(fh):
            if len(row) >= 2 and row[0].strip() and not row[0].startswith("#"):
                try:
                    out[row[0].strip()] = float(row[1])
                except ValueError:
                    continue  # header line
    return out


@dataclass
class RatioSet:
    numerator: str
    denominator: str
    points: list[RatioPoint]


def ratios(results: list[ROIResult], pairs: list[tuple[str, str]], nominal: dict[str, float] | None = None) -> list[RatioSet]:
    by = {(r.spectrum, r.roi.name): r for r in results}
    spectra = list(dict.fromkeys(r.spectrum for r in results))
    sets = []
    for num, den in pairs:
        pts = []
        for s in spectra:
            a = next((v for (sp, n), v in by.items() if sp == s and n.startswith(num + " ")), None)
            b = next((v for (sp, n), v in by.items() if sp == s and n.startswith(den + " ")), None)
            if a is None or b is None:
                raise KeyError(f"ROI for {num} or {den} missing in {s}")
            r, sig, fl = ratio(a, b)
            field = s.split(" / ")[0]
            x = None if nominal is None else nominal.get(s, nominal.get(field))
            pts.append(RatioPoint(label=s, x=x, value=r, sigma=sig, flags=fl))
        sets.append(RatioSet(f"{a.roi.name}", f"{b.roi.name}", pts))
    return sets


def export_rois(project: Project, out: Path, roi_specs: list[str], ratio_pairs: list[tuple[str, str]] | None = None,
                nominal: dict[str, float] | None = None, groups: dict[str, list[str]] | None = None,
                xlabel: str = "Nominal content") -> list[Path]:
    ans = analyses(project)
    rois, flags = series_rois(ans, roi_specs)
    for f in flags:
        log.warning("%s: %s", f.where, f.message)
    res = roi_results(ans, rois)
    stem = safe_name(project.name)
    written = [write_roi_csv(res, Path(out) / f"{stem}_roi.csv")]
    for rs in ratios(res, ratio_pairs or [], nominal):
        name = f"{stem}_ratio_{safe_name(rs.numerator)}_over_{safe_name(rs.denominator)}"
        with (Path(out) / f"{name}.csv").open("w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(["spectrum", "nominal_x", "ratio", "sigma", "flags"])
            for p in rs.points:
                w.writerow([p.label, "" if p.x is None else p.x, p.value, p.sigma, "; ".join(f.message for f in p.flags)])
        written.append(Path(out) / f"{name}.csv")
        fig = new_figure(90, 75)
        rec = draw_ratio(fig, rs.points, f"{rs.numerator} / {rs.denominator} (net counts)", xlabel=xlabel, groups=groups)
        rec["rois"] = [r.to_dict() for r in rois]
        written += save_figure(fig, Path(out) / name, rec)
    return written
