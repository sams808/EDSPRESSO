"""Tables: ROI results (CSV) and quant tables (CSV long + XLSX with one row per analysis)."""

from __future__ import annotations

import csv
import logging
from pathlib import Path

from openpyxl import Workbook
from openpyxl.styles import Font

from ..core.metadata import provenance
from ..core.quant import QuantTable
from ..core.spectrum import ROIResult

log = logging.getLogger("edspresso.export")


def write_roi_csv(results: list[ROIResult], path: Path) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    rows = [r.to_row() for r in results]
    with path.open("w", newline="", encoding="utf-8") as fh:
        fh.write(f"# {provenance()}\n# uncertainties: Poisson on raw channel counts; sigma(net)^2 = gross + var(background)\n")
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    log.info("wrote %s (%d rows)", path, len(rows))
    return path


def _long_rows(tables: list[QuantTable]) -> list[dict]:
    out = []
    for t in tables:
        for r in t.rows:
            out.append({
                "analysis": t.label, "element": r.symbol, "Z": r.z, "shell": r.shell,
                "wt_pct": 100 * r.wt_frac, "wt_rel_unc": r.wt_rel_unc,
                "wt_pct_abs_unc": 100 * r.wt_frac * r.wt_rel_unc,
                "at_pct": 100 * r.at_frac,
                "oxide": r.oxide or "", "oxide_wt_pct_norm": "" if r.oxide_wt_frac is None else 100 * r.oxide_wt_frac,
                "oxide_wt_pct_unnorm": "" if r.oxide_wt_frac_unnorm is None else 100 * r.oxide_wt_frac_unnorm,
                "oxide_mol_pct": "" if r.oxide_mol_frac is None else 100 * r.oxide_mol_frac,
                "net_cps": r.net_cps, "net_rel_err": r.net_rel_err, "source": t.source,
            })
    return out


def write_quant_csv(tables: list[QuantTable], path: Path) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    rows = _long_rows(tables)
    with path.open("w", newline="", encoding="utf-8") as fh:
        fh.write(f"# {provenance()}\n# sources: {tables[0].sources if tables else {}}\n")
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    log.info("wrote %s (%d rows)", path, len(rows))
    return path


def _wide(ws, tables, key, header_fmt, value):
    cols = []
    for t in tables:
        for r in t.rows:
            k = key(r)
            if k and k not in cols:
                cols.append(k)
    ws.append(["analysis"] + [header_fmt(c) for c in cols] + ["sum"])
    for t in tables:
        vals = {key(r): value(r) for r in t.rows if key(r)}
        row = [vals.get(c) for c in cols]
        ws.append([t.label] + row + [sum(v for v in row if isinstance(v, float))])


def write_quant_xlsx(tables: list[QuantTable], path: Path) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    wb = Workbook()
    ws = wb.active
    ws.title = "summary"
    ws.append(["analysis", "wt_sum_pct", "at_sum_pct", "O_measured_wt_pct", "O_stoich_wt_pct",
               "oxide_sum_unnorm_pct", "not_converted_to_oxide", "flags", "source"])
    for t in tables:
        ws.append([t.label, 100 * t.wt_sum, 100 * t.at_sum,
                   None if t.o_measured_wt_frac is None else 100 * t.o_measured_wt_frac,
                   None if t.o_stoich_wt_frac is None else 100 * t.o_stoich_wt_frac,
                   None if t.oxide_sum_unnorm is None else 100 * t.oxide_sum_unnorm,
                   " ".join(t.excluded), "; ".join(f"{f.level}: {f.message}" for f in t.flags), t.source])
    _wide(wb.create_sheet("wt%"), tables, lambda r: r.symbol, lambda c: f"{c} (wt%)", lambda r: 100 * r.wt_frac)
    _wide(wb.create_sheet("wt% abs unc"), tables, lambda r: r.symbol, lambda c: f"{c} (wt%, 1σ)",
          lambda r: 100 * r.wt_frac * r.wt_rel_unc)
    _wide(wb.create_sheet("at%"), tables, lambda r: r.symbol, lambda c: f"{c} (at%)", lambda r: 100 * r.at_frac)
    _wide(wb.create_sheet("oxide wt%"), tables, lambda r: r.oxide, lambda c: f"{c} (wt%)",
          lambda r: None if r.oxide_wt_frac is None else 100 * r.oxide_wt_frac)
    _wide(wb.create_sheet("oxide mol%"), tables, lambda r: r.oxide, lambda c: f"{c} (mol%)",
          lambda r: None if r.oxide_mol_frac is None else 100 * r.oxide_mol_frac)
    long = wb.create_sheet("long")
    rows = _long_rows(tables)
    long.append(list(rows[0].keys()))
    for r in rows:
        long.append(list(r.values()))
    src = wb.create_sheet("sources")
    src.append(["item", "value"])
    for k, v in {**provenance(), **(tables[0].sources if tables else {})}.items():
        src.append([k, str(v)])
    src.append(["uncertainty", "EDAX relative wt uncertainty (SPCXML.Uncertainities); not propagated to at% or oxide wt%"])
    src.append(["oxide wt% (norm)", "element wt% x (x*A_M + y*A_O)/(x*A_M), normalized to the oxide total; O measured is not used"])
    for sheet in wb.worksheets:
        for c in sheet[1]:
            c.font = Font(bold=True)
    wb.save(path)
    log.info("wrote %s (%d analyses)", path, len(tables))
    return path


def composition_rows(results, density_g_cm3: float | None = None) -> list[dict]:
    """Long rows of `core.composition.Composition` results: one row per spectrum and element, every basis, and the
    analysed depth of the element's line (`core.depth`: mass depths; micrometres when a density is given)."""
    from ..core.depth import depth_um
    from ..core.quant import quant_table
    out = []

    def um(v):
        return "" if density_g_cm3 is None or v == "" or v != v else depth_um(v, density_g_cm3)

    for label, comp in results:
        qt = {r.z: r for r in quant_table(comp.quant, label).rows} if comp.quant is not None else {}
        for e in comp.elements:
            r = qt.get(e.z)
            s = e.sens
            d = comp.depth.of(e.z) if comp.depth is not None and not e.entered else None
            rng = "" if comp.depth is None else comp.depth.range_ug_cm2
            out.append({
                "spectrum": label, "element": e.symbol, "Z": e.z, "line_family": e.family or "",
                # a compound typed as not measured has no peak: nothing in the three columns of the fit
                "net_counts": "" if e.entered else e.net, "net_sigma": "" if e.entered else e.sigma,
                "detected": "" if e.entered else e.detected, "entered": e.entered,
                "wt_pct": "" if e.wt_frac is None else 100 * e.wt_frac,
                "wt_pct_sigma": "" if e.wt_frac is None or e.rel_unc is None else (
                    100 * e.wt_frac * e.rel_unc if e.rel_unc == e.rel_unc else "unknown"),
                "at_pct": "" if r is None else 100 * r.at_frac,
                "oxide": "" if r is None or r.oxide is None else r.oxide,
                "oxide_wt_pct": "" if r is None or r.oxide_wt_frac is None else 100 * r.oxide_wt_frac,
                "oxide_mol_pct": "" if r is None or r.oxide_mol_frac is None else 100 * r.oxide_mol_frac,
                "depth_emitted_ug_cm2": "" if d is None else d.emitted_ug_cm2,
                "depth_generated_ug_cm2": "" if d is None else d.generated_ug_cm2,
                "electron_range_ug_cm2": rng,
                "density_g_cm3": "" if density_g_cm3 is None else density_g_cm3,
                "depth_emitted_um": "" if d is None else um(d.emitted_ug_cm2),
                "electron_range_um": um(rng),
                "calibration_analyses": "" if s is None else s.n,
                "calibration_log_sd": "" if s is None else s.log_sd,
                "leave_one_out_median_rel_err": "" if s is None else s.loo_rel_err,
                "note": e.note, "total_counts": comp.total_counts, "source": comp.source,
            })
    return out


def write_composition(results, path: Path, density_g_cm3: float | None = None) -> list[Path]:
    """CSV (one row per spectrum and element, all bases, analysed depths) + JSON sidecar (method, calibration,
    fit, flags, depth method). density_g_cm3: the density entered by the user, for the depths in micrometres."""
    import json
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    rows = composition_rows(results, density_g_cm3)
    with path.open("w", newline="", encoding="utf-8") as fh:
        methods = sorted({str(comp.record["method"]) for _, comp in results if comp.record.get("method")})
        fh.write(f"# {provenance()}\n# composition method: {' | '.join(methods) or 'not recorded'}; "
                 f"see the .json sidecar for the calibration, the fit and every flag\n")
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    side = path.with_suffix(".json")
    side.write_text(json.dumps({"provenance": provenance(), "density_g_cm3_entered": density_g_cm3, "spectra": [
        {"spectrum": label, "source": comp.source, "record": comp.record,
         "flags": [f.to_dict() for f in comp.flags]} for label, comp in results]},
        indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o)), encoding="utf-8")
    log.info("wrote %s (%d rows) and %s", path, len(rows), side.name)
    return [path, side]


def write_fit_csv(rows, path: Path) -> Path:
    """Fitted net counts (core.fitnet), one row per (spectrum, element family): rows of (name, Spectrum, FamilyNet,
    Decomposition)."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    out = []
    for name, sp, f, dec in rows:
        live = sp.live_time_s
        r = dec.fit.refined
        out.append({"spectrum": name, "family": f.name, "lines": " ".join(lab for lab, _, _ in f.lines),
                    "net_counts": f.net, "net_sigma": f.sigma, "live_time_s": live,
                    "net_cps": f.net / live if live > 0 else "", "net_cps_sigma": f.sigma / live if live > 0 else "",
                    "chi2_reduced": dec.fit.chi2_reduced, "offset_ev": r.get("offset_ev"), "gain_rel": r.get("gain_rel"),
                    "fwhm2_add_ev2": r.get("fwhm2_add_ev2"), "problems": "; ".join(dec.fit.problems),
                    "source": sp.source})
    with path.open("w", newline="", encoding="utf-8") as fh:
        fh.write(f"# {provenance()}\n# net counts by {out and rows[0][3].fit.method}\n")
        w = csv.DictWriter(fh, fieldnames=list(out[0].keys()))
        w.writeheader()
        w.writerows(out)
    log.info("wrote %s (%d rows)", path, len(out))
    return path
