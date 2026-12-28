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


# one per basis of the Composition tab (the analysed depths have their own columns and no mean)
BASIS_COLUMNS = ("wt_pct", "at_pct", "oxide_wt_pct", "oxide_mol_pct", "atoms_per_formula")
MEAN_ROW, SD_ROW = "Mean", "SD"  # in the spectrum column: the Mean and SD (n) columns of the Composition tab


def _summary_rows(rows: list[dict], twice: str = "") -> list[dict]:
    """Two rows per element, MEAN_ROW and SD_ROW in the spectrum column: every basis over the spectra that have a
    value for the element, as the Mean and SD (n) columns of the Composition tab (`core.quant.spread`; an element
    not detected in a spectrum is left out of its mean there). n_spectra: how many spectra are in the two. twice:
    the spectra whose rows were not given because they repeat counts of another, in words, for the note."""
    from ..core.quant import spread
    by: dict[str, list[dict]] = {}
    for r in rows:
        by.setdefault(r["element"], []).append(r)
    out = []
    for sym, mine in by.items():
        stats = {c: spread([r[c] for r in mine if r[c] != "" and r["detected"] is not False]) for c in BASIS_COLUMNS}
        n = max((s.n for s in stats.values() if s is not None), default=0)
        left = len(mine) - n
        base = {**{k: "" for k in mine[0]}, "element": sym, "Z": mine[0]["Z"], "line_family": mine[0]["line_family"],
                "oxide": next((r["oxide"] for r in mine if r["oxide"]), ""), "n_spectra": n,
                "o_per_formula": mine[0]["o_per_formula"]}
        out.append({**base, "spectrum": MEAN_ROW, **{c: s.mean for c, s in stats.items() if s is not None},
                    "note": f"mean over the {n} spectra with a value" + (
                        f"; left out: {left} (not detected or not quantified)" if left else "") + twice})
        out.append({**base, "spectrum": SD_ROW, **{c: s.sd for c, s in stats.items() if s is not None and s.n > 1},
                    "note": "sample standard deviation (n - 1) between those spectra"})
    return out


NOMINAL_ROW, DELTA_ROW = "Nominal", "Delta (mean - nominal)"  # the Nominal and Δ columns of the Composition tab
NOMINAL_COLUMNS = {"wt": "wt_pct", "at": "at_pct", "oxwt": "oxide_wt_pct", "oxmol": "oxide_mol_pct"}


def _nominal_rows(rows: list[dict], results, nominal, twice: str = "") -> list[dict]:
    """Two rows per element, NOMINAL_ROW and DELTA_ROW in the spectrum column: the nominal composition typed by the
    user (`core.composition.parse_nominal`) in the four bases it is given in, over the rows of the table
    (`core.composition.nominal_values`), and the mean of the spectra that have a value minus it, as the Nominal and
    Δ columns of the Composition tab. A basis in which the nominal holds none of the rows stays empty."""
    from ..core import composition as C
    from ..core.quant import spread
    values: dict[str, dict[int, float]] = {}
    for basis, col in NOMINAL_COLUMNS.items():
        try:
            values[col] = C.nominal_values(nominal, [comp for _, comp in results], basis)[0]
        except ValueError:
            values[col] = {}
    typed = ", ".join(f"{n.formula} {n.amount:g}" for n in nominal)
    by: dict[str, list[dict]] = {}
    for r in rows:
        by.setdefault(r["element"], []).append(r)
    out = []
    for sym, mine in by.items():
        z = mine[0]["Z"]
        base = {**{k: "" for k in mine[0]}, "element": sym, "Z": z, "line_family": mine[0]["line_family"],
                "oxide": next((r["oxide"] for r in mine if r["oxide"]), "")}
        nom = {c: 100 * v[z] for c, v in values.items() if z in v}
        if not nom:  # not a row of the composition in any basis (the coat, an element not quantified)
            continue
        stats = {c: spread([r[c] for r in mine if r[c] != "" and r["detected"] is not False]) for c in nom}
        n = max((s.n for s in stats.values() if s is not None), default=0)
        out.append({**base, "spectrum": NOMINAL_ROW, **nom,
                    "note": f"nominal composition as typed: {typed} (wt % of the compounds, normalised to 100), "
                            f"converted to each basis and normalised over the rows of the table"})
        out.append({**base, "spectrum": DELTA_ROW, "n_spectra": n if n else "",
                    **{c: s.mean - nom[c] for c, s in stats.items() if s is not None},
                    "note": f"mean over the {n} spectra with a value, minus nominal{twice}"})
    return out


def composition_rows(results, density_g_cm3: float | None = None, o_per_formula: float | None = None,
                     nominal=None) -> list[dict]:
    """Long rows of `core.composition.Composition` results: one row per spectrum and element, every basis, and the
    analysed depth of the element's line (`core.depth`: mass depths; micrometres when a density is given). With two
    spectra or more, the mean and the standard deviation of each element over the spectra follow (`_summary_rows`);
    a spectrum that repeats counts of another one (a sum with a spectrum it holds, a whole map with one of its
    regions: `core.stats.shared_with`) keeps its rows and is left out of the mean, the SD and the difference.
    o_per_formula: the oxygens of the formula unit entered by the user, for the atoms per formula
    (`core.quant.formula_atoms`); without it that column is empty. nominal: the nominal composition typed by the
    user; its values and the difference with the mean of the spectra follow (`_nominal_rows`)."""
    from ..core.depth import depth_um
    from ..core.quant import Z_O, formula_atoms, oxygen_ratio, oxygen_sentence, quant_table
    from ..core.stats import shared_with
    out = []
    of_result: list[int] = []  # per row, the index of its spectrum in `results`

    def um(v):
        return "" if density_g_cm3 is None or v == "" or v != v else depth_um(v, density_g_cm3)

    for k, (label, comp) in enumerate(results):
        qt = {r.z: r for r in quant_table(comp.quant, label).rows} if comp.quant is not None else {}
        # the oxygen measured against the oxygen of the oxides (the tab's note), in the note of the O row
        o_check = oxygen_ratio(comp.quant) if comp.quant is not None else None
        o_note = "" if o_check is None else oxygen_sentence(o_check)
        atoms: dict = {}
        if o_per_formula is not None and comp.quant is not None:
            try:
                atoms = formula_atoms(comp.quant, o_per_formula)
            except ValueError:  # no element with a valence: no formula, the column stays empty
                atoms = {}
        for e in comp.elements:
            of_result.append(k)
            r = qt.get(e.z)
            s = e.sens
            d = comp.depth.of(e.z) if comp.depth is not None and not e.entered else None
            rng = "" if comp.depth is None else comp.depth.range_ug_cm2
            out.append({
                "spectrum": label, "element": e.symbol, "Z": e.z, "line_family": e.family or "",
                # a compound typed as not measured has no peak: nothing in the three columns of the fit
                "net_counts": "" if e.entered else e.net, "net_sigma": "" if e.entered else e.sigma,
                "detected": "" if e.entered else e.detected, "entered": e.entered,
                "coating": e.coating,  # of the conductive coat: in the peak fit, no composition
                "wt_pct": "" if e.wt_frac is None else 100 * e.wt_frac,
                "wt_pct_sigma": "" if e.wt_frac is None or e.rel_unc is None else (
                    100 * e.wt_frac * e.rel_unc if e.rel_unc == e.rel_unc else "unknown"),
                "at_pct": "" if r is None else 100 * r.at_frac,
                "oxide": "" if r is None or r.oxide is None else r.oxide,
                "oxide_wt_pct": "" if r is None or r.oxide_wt_frac is None else 100 * r.oxide_wt_frac,
                "oxide_mol_pct": "" if r is None or r.oxide_mol_frac is None else 100 * r.oxide_mol_frac,
                "atoms_per_formula": atoms.get(e.z, ""),  # cations per o_per_formula oxygens; O by stoichiometry
                "o_per_formula": "" if o_per_formula is None else o_per_formula,
                "n_spectra": "",  # of the Mean and SD rows only
                "depth_emitted_ug_cm2": "" if d is None else d.emitted_ug_cm2,
                "depth_generated_ug_cm2": "" if d is None else d.generated_ug_cm2,
                "electron_range_ug_cm2": rng,
                "density_g_cm3": "" if density_g_cm3 is None else density_g_cm3,
                "depth_emitted_um": "" if d is None else um(d.emitted_ug_cm2),
                "electron_range_um": um(rng),
                "calibration_analyses": "" if s is None else s.n,
                "calibration_log_sd": "" if s is None else s.log_sd,
                "leave_one_out_median_rel_err": "" if s is None else s.loo_rel_err,
                "note": "; ".join(x for x in (e.note, o_note if e.z == Z_O else "") if x),
                "total_counts": comp.total_counts, "source": comp.source,
            })
    # the rows of the spectra that are measurements of their own: what the means and the differences are taken over
    rep = {i: j for i, j in enumerate(shared_with([comp.source for _, comp in results])) if j is not None}
    twice = ("; not in the mean: " + ", ".join(f"{results[i][0]} (shares counts with {results[j][0]})"
                                                for i, j in sorted(rep.items()))) if rep else ""
    measured = [row for row, i in zip(out, of_result) if i not in rep]
    if len(results) - len(rep) >= 2:
        out += _summary_rows(measured, twice)
    if nominal and measured:
        out += _nominal_rows(measured, results, nominal, twice)
    return out


def write_composition(results, path: Path, density_g_cm3: float | None = None,
                      o_per_formula: float | None = None, nominal=None) -> list[Path]:
    """CSV (one row per spectrum and element, all bases, analysed depths) + JSON sidecar (method, calibration,
    fit, flags, depth method). density_g_cm3: the density entered by the user, for the depths in micrometres;
    o_per_formula: the oxygens of the formula unit entered, for the atoms per formula; nominal: the nominal
    composition typed (`core.composition.parse_nominal`), for its rows and the differences."""
    import json
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    rows = composition_rows(results, density_g_cm3, o_per_formula, nominal)
    with path.open("w", newline="", encoding="utf-8") as fh:
        methods = sorted({str(comp.record["method"]) for _, comp in results if comp.record.get("method")})
        fh.write(f"# {provenance()}\n# composition method: {' | '.join(methods) or 'not recorded'}; "
                 f"see the .json sidecar for the calibration, the fit and every flag\n")
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    side = path.with_suffix(".json")
    side.write_text(json.dumps({"provenance": provenance(), "density_g_cm3_entered": density_g_cm3,
                                "o_per_formula_entered": o_per_formula,
                                # as typed: wt of the compounds, normalised to 100 before any conversion
                                "nominal_entered": [{"formula": n.formula, "wt_as_typed": n.amount}
                                                    for n in nominal or []] or None,
                                "spectra": [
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
