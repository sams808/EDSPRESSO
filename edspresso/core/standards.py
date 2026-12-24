"""Standards-based quantification: pure-element reference intensities measured on standards of known composition,
with the XPP matrix correction and Reed characteristic fluorescence of `core.matrix`.

Library (built once per detector and beam energy, by `build` from a spec file; `edspresso standards build`):

    P(element) = (net / live time / beam current) / (C_std * ZAF_std / ZAF_pure)     [cps/nA]

the intensity a pure element would give, from every spectrum of every standard holding the element at >= min_wt.
Nets come from `core.fitnet` (every excited family of the standard's elements and C fitted together), the beam
current from the user's Faraday-cup readings (the latest reading of the same day before the spectrum). The
reference of an element is the median over standards of the per-standard medians; the spread between standards
is its calibration uncertainty, and a leave-one-standard-out pass quantifies each standard from the others (its
error against the certified composition is the method's accuracy on the user's own standards).

Unknowns (`composition.compose` with `calibration(lib)`): C_i proportional to (net_i / P_i) * ZAF_pure,i / ZAF_i,
iterated on the composition and normalised to 1 over the quantified elements, since a sample spectrum carries no
beam-current reading. O, when not quantified, enters the matrix by stoichiometry (valence table); elements not
measured (B, Li, H) are left out of the matrix and of the total.

Another beam energy (`converted`, `library_at`): a sample measured at an energy with no library of its own is
quantified with the nearest library moved to that energy by calculation, each reference multiplied by the ratio of
the emitted pure-element intensities at the two energies (`matrix.pure_intensity`, the same XPP model). Only a
reference whose line is still the element's analytical line there is converted. It is an estimate: the spreads
and leave-one-out errors stay those measured at the library's energy, the error of the conversion is not in them,
and the result says so (`composition.compose`). A converted library is never written to the library file.

The library lives in the user's config folder (`standards.json`): it holds measured values, never part of the
package or the repository.
"""

from __future__ import annotations

import json
import logging
import re
from dataclasses import asdict, dataclass, field, replace
from datetime import datetime
from pathlib import Path

import numpy as np

from ..config import user_dir
from ..io.elements import symbol
from . import fitnet, matrix
from .lines import MIN_OVERVOLTAGE

log = logging.getLogger("edspresso.core")

LIBRARY_NAME = "standards.json"
LIBRARY_VERSION = 1
_CONVERSION_FIELDS = ("converted_from", "conversion", "not_converted")  # of a calculated library: not in the file
MIN_STD_WT = 0.01  # an element below 1 wt% of a standard gives no reference (a choice, recorded in the library)
MIN_REF_SIGNIFICANCE = 3.0  # a reference needs its peak this many sigma above 0 (a choice; as core.composition.DETECT_SIGMA)
SPEC_KEYS = ("kv", "toa_deg", "files", "compositions", "cup_pa")  # entries a spec file must have
METHOD = ("standards: pure-element reference intensities (cps/nA) from standards of known composition, XPP matrix "
          "correction (Pouchou & Pichoir 1991) + Reed characteristic fluorescence, normalised to 1; " + matrix.SOURCE)


@dataclass
class Reference:
    z: int
    family: str
    p_cps_na: float  # median over standards of the pure-element equivalent intensity
    rel_sd: float  # spread between standards (SD of the per-standard medians / median); nan with one standard
    standards: dict  # standard name -> its median P relative to p_cps_na
    n_spectra: int
    left_out: dict = field(default_factory=dict)  # standard name -> reason
    loo_rel_err: float = float("nan")  # median |C_pred / C_cert - 1| over standards, leave-one-standard-out

    @property
    def name(self) -> str:
        return f"{symbol(self.z)} {self.family}"


@dataclass
class Library:
    kv: float
    toa_deg: float
    refs: dict  # "Si K" -> Reference
    built: str
    spec: str  # the spec file it was built from
    n_spectra: int
    skipped: dict  # reason -> count
    min_std_wt: float = MIN_STD_WT
    method: str = METHOD
    notes: list = field(default_factory=list)  # what the build did to its input, in sentences (shown by `table`)
    # set by `converted` only (never stored in the library file):
    converted_from: float | None = None  # beam energy (kV) of the measured library this one was calculated from
    conversion: dict = field(default_factory=dict)  # "Si K" -> factor applied to its reference intensity
    not_converted: dict = field(default_factory=dict)  # reference of the measured library -> why it has none here

    def of(self, z: int) -> Reference | None:
        return next((r for r in self.refs.values() if r.z == z), None)

    def record(self) -> dict:
        conv = {} if self.converted_from is None else {
            "converted_from_kv": self.converted_from, "conversion_factors": dict(self.conversion),
            "not_converted": dict(self.not_converted)}
        return {"kv": self.kv, "toa_deg": self.toa_deg, "built": self.built, "spec": self.spec,
                "n_spectra": self.n_spectra, "min_std_wt": self.min_std_wt, "method": self.method,
                "notes": list(self.notes), **conv,
                "references": {k: {"p_cps_na": r.p_cps_na, "rel_sd": r.rel_sd, "n_standards": len(r.standards),
                                   "leave_one_out_median_rel_err": r.loo_rel_err} for k, r in self.refs.items()}}


# ------------------------------------------------------------------------------------------------ library file
def library_path() -> Path:
    return user_dir() / LIBRARY_NAME


def save_libraries(libs: list[Library], path: Path | None = None) -> Path:
    path = path or library_path()
    calculated = [f"{lib.kv:g} kV" for lib in libs if lib.converted_from is not None]
    if calculated:  # it would then be read back as a measured one
        raise ValueError(f"a converted library is not stored ({', '.join(calculated)}): it is calculated from the "
                         f"measured one each time")
    path.parent.mkdir(parents=True, exist_ok=True)
    data = {"version": LIBRARY_VERSION, "libraries": [
        {**{k: v for k, v in asdict(lib).items() if k not in ("refs", *_CONVERSION_FIELDS)},
         "refs": {k: asdict(r) for k, r in lib.refs.items()}} for lib in libs]}
    path.write_text(json.dumps(data, indent=1, default=float), encoding="utf-8")
    log.info("wrote standards library %s (%d beam energies)", path, len(libs))
    return path


def load_libraries(path: Path | None = None) -> list[Library]:
    """The user's standards libraries ([] when there is none)."""
    path = path or library_path()
    if not path.is_file():
        return []
    data = json.loads(path.read_text(encoding="utf-8"))
    if data.get("version") != LIBRARY_VERSION:
        raise ValueError(f"{path}: standards library version {data.get('version')}, expected {LIBRARY_VERSION}")
    out = []
    for d in data["libraries"]:
        refs = {k: Reference(**{**r, "standards": dict(r["standards"]), "left_out": dict(r.get("left_out", {}))})
                for k, r in d["refs"].items()}
        out.append(Library(**{**d, "refs": refs}))
    log.info("read standards library %s: %s", path, ", ".join(f"{lib.kv:g} kV ({len(lib.refs)} elements)"
                                                               for lib in out))
    return out


def library_for(kv: float, libs: list[Library] | None = None, tol_kv: float = 0.25) -> Library | None:
    """The library measured at kv (None when there is none within tol_kv)."""
    libs = load_libraries() if libs is None else libs
    return next((lib for lib in libs if abs(lib.kv - kv) <= tol_kv), None)


def converted(lib: Library, kv: float) -> Library:
    """`lib` moved to the beam energy kv by calculation: each reference intensity times the ratio of the emitted
    pure-element intensities at kv and at lib.kv (`matrix.pure_intensity`: ionisation cross section x XPP
    phi(rho z) x absorption, at the library's take-off angle). The constants of a line (fluorescence yield, line
    weight, detector efficiency) are the same at both energies and cancel.

    A reference is converted only when its line family is still the element's analytical line at kv
    (`fitnet.default_family`); the others are listed with the reason in `not_converted` and the element then has
    no reference. Spreads and leave-one-out errors are kept as measured at lib.kv: the error of the conversion is
    not known and not in them."""
    kv = float(kv)
    refs, factors, lost = {}, {}, {}
    for key, r in lib.refs.items():
        fam = fitnet.default_family(r.z, kv)
        if fam != r.family or kv <= matrix.edge_kev(r.z, r.family):
            lost[key] = (f"measured on the {r.family} line at {lib.kv:g} kV; at {kv:g} kV "
                         + (f"the {fam} line is used" if fam and fam != r.family else "that line is not excited"))
            continue
        t = (matrix.pure_intensity(r.z, r.family, kv, lib.toa_deg)
             / matrix.pure_intensity(r.z, r.family, lib.kv, lib.toa_deg))
        refs[key], factors[key] = replace(r, p_cps_na=r.p_cps_na * t), t
    log.info("standards library %g kV converted to %g kV: %d of %d references%s", lib.kv, kv, len(refs),
             len(lib.refs), f" (not converted: {', '.join(lost)})" if lost else "")
    return replace(lib, kv=kv, refs=refs, converted_from=lib.kv, conversion=factors, not_converted=lost)


def library_at(kv: float, libs: list[Library] | None = None, tol_kv: float = 0.25) -> Library | None:
    """The library to use at kv: the one measured there, else the measured library nearest in beam energy,
    converted to kv (`converted`). None when there is no library at all."""
    libs = load_libraries() if libs is None else libs
    lib = library_for(kv, libs, tol_kv)
    if lib is not None or not libs:
        return lib
    return converted(min(libs, key=lambda x: abs(x.kv - kv)), kv)


# ------------------------------------------------------------------------------------------------ building
def _composition(wt_pct: dict) -> dict[int, float]:
    """{symbol: wt%} -> {Z: mass fraction}, normalised to 1 (`build` lists the certificates whose total is more
    than 1 % away from 100 in the library notes)."""
    from ..io.elements import atomic_number
    comp = {atomic_number(s): float(w) for s, w in wt_pct.items() if not str(s).startswith("_")}
    tot = sum(comp.values())
    if not tot > 0:
        raise ValueError(f"composition sums to {tot}")
    return {z: w / tot for z, w in comp.items()}


def standard_of(field_name: str, names, aliases: dict) -> str | None:
    """Standard named by a field: an optional 'S12_' / 'MAC3_' / '12_' prefix, then the name up to the first
    '-', '_' or space, matched without case to a composition name or an alias."""
    name = re.sub(r"^(S|MAC)?\d+_", "", field_name, flags=re.I)
    low = re.split(r"[-_ ]", name)[0].lower()
    al = {k.lower(): v for k, v in aliases.items()}
    if low in al:
        return al[low]
    return next((k for k in names if k.lower() == low), None)


def _current_na(t: datetime | None, cup: list[tuple[datetime, float]]) -> tuple[float | None, str]:
    """Latest cup reading of the same day before t; else the first of that day after it (said so)."""
    if t is None:
        return None, "no acquisition time in the file"
    same = [(ct, pa) for ct, pa in cup if ct.date() == t.date()]
    if not same:
        return None, "no cup reading that day"
    before = [(ct, pa) for ct, pa in same if ct <= t]
    ct, pa = before[-1] if before else same[0]
    return pa / 1000, f"{ct:%Y-%m-%d %H:%M}{'' if before else ' (after the spectrum)'}"


def _excluded(field_name: str, rules: list[dict]) -> str | None:
    low = field_name.lower()
    for r in rules:
        if "field" in r and r["field"] == field_name:
            return r.get("reason", "excluded")
        if "field_contains" in r and any(s.lower() in low for s in _as_list(r["field_contains"])) \
                and not any(s.lower() in low for s in _as_list(r.get("unless_contains", []))):
            return r.get("reason", "excluded")
    return None


def _as_list(v):
    return [v] if isinstance(v, str) else list(v)


def _files(spec_dir: Path, entries) -> list[Path]:
    out = []
    for e in entries:
        p = (spec_dir / e) if not Path(e).is_absolute() else Path(e)
        out += sorted(p.rglob("*.edaxh5")) if p.is_dir() else [p]
    return out


def _families(comp: dict[int, float], beam: float) -> list[tuple[int, str]]:
    zs = sorted({z for z, w in comp.items() if w >= 0.001 and z >= 5} | {6})
    return [(z, fm) for z in zs for fm in ("K", "L", "M")
            if fitnet.family_lines(z, fm, beam) and max(e for _, e, _ in fitnet.family_lines(z, fm, beam)) > 0.1]


def build(spec_path: Path) -> tuple[Library, list[dict]]:
    """Build a library from a spec file (JSON; see docs/STANDARDS.md). Returns it and the per-spectrum rows."""
    from ..io import open_project
    spec_path = Path(spec_path)
    spec = json.loads(spec_path.read_text(encoding="utf-8"))
    log.info("standards spec %s", spec_path.resolve())
    missing = [k for k in SPEC_KEYS if k not in spec]
    if missing:
        raise ValueError(f"{spec_path.name}: no {', '.join(repr(k) for k in missing)} entry (see docs/STANDARDS.md)")
    kv, toa = float(spec["kv"]), float(spec["toa_deg"])
    comps_src = spec["compositions"]
    if isinstance(comps_src, str):
        comps_src = json.loads((spec_path.parent / comps_src).read_text(encoding="utf-8"))
    comps = {name: _composition(c) for name, c in comps_src.items() if not name.startswith("_")}
    totals_pct = {name: sum(float(w) for s, w in c.items() if not str(s).startswith("_"))
                  for name, c in comps_src.items() if not name.startswith("_")}
    cup = sorted((datetime.strptime(t, "%Y-%m-%d %H:%M"), float(pa)) for t, pa in spec["cup_pa"])
    bad_cup = [f"{t:%Y-%m-%d %H:%M} ({pa:g} pA)" for t, pa in cup if not pa > 0]
    if bad_cup:
        raise ValueError(f"cup readings must be above 0 pA: {', '.join(bad_cup)}")
    rules = spec.get("exclude", [])
    leave_out = {int(k) if str(k).isdigit() else _z(k): v for k, v in spec.get("leave_out", {}).items()}
    unknown = sorted({n for v in leave_out.values() for n in v} - set(comps))
    if unknown:
        raise ValueError(f"leave_out names no standard of the compositions: {', '.join(unknown)}")
    min_wt = float(spec.get("min_wt", MIN_STD_WT))
    rows, skipped = [], {}

    def skip(reason):
        skipped[reason] = skipped.get(reason, 0) + 1

    for fp in _files(spec_path.parent, spec["files"]):
        proj = open_project(fp)
        try:
            for _s, fld, an in proj.iter_analyses():
                sp = an.spectrum
                if sp is None or an.is_map or an.is_line:
                    continue
                name = standard_of(fld.name, comps, spec.get("aliases", {}))
                if name is None:
                    skip("field names no standard")
                    continue
                why = _excluded(fld.name, rules)
                if why:
                    skip(why)
                    continue
                if abs(sp.hv_kv - kv) > 0.1:
                    skip(f"not {kv:g} kV")
                    continue
                if abs(sp.takeoff_deg - toa) > 1.0:
                    skip(f"take-off angle not {toa:g} deg")
                    continue
                cur_na, cur_src = _current_na(sp.collect_time, cup)
                if cur_na is None:
                    skip(cur_src)
                    continue
                comp = comps[name]
                r = fitnet.fit(sp, _families(comp, sp.hv_kv))
                for fa in r.families:
                    c = comp.get(fa.z, 0.0)
                    if c < min_wt or fa.family != fitnet.default_family(fa.z, kv):
                        continue
                    # a reference needs a determined, detected peak (counted in the summary when it has none)
                    if not (np.isfinite(fa.net) and np.isfinite(fa.sigma) and fa.sigma > 0):
                        skip(f"{fa.name}: net counts undetermined")
                        continue
                    if fa.net < MIN_REF_SIGNIFICANCE * fa.sigma:
                        skip(f"{fa.name}: below {MIN_REF_SIGNIFICANCE:g} sigma in a standard that holds it")
                        continue
                    i_cps_na = fa.net / sp.live_time_s / cur_na
                    zaf_rel = (matrix.zaf(comp, fa.z, fa.family, kv, toa).intensity
                               / matrix.zaf({fa.z: 1.0}, fa.z, fa.family, kv, toa).intensity)
                    rows.append({"file": fp.name, "field": fld.name, "analysis": an.name, "standard": name,
                                 "z": fa.z, "family": fa.family, "c_std": c, "net": fa.net, "sigma": fa.sigma,
                                 "live_time_s": sp.live_time_s, "current_na": cur_na, "cup": cur_src,
                                 "i_cps_na": i_cps_na, "zaf_rel": zaf_rel, "p_cps_na": i_cps_na / (c * zaf_rel),
                                 "fit_problems": list(r.problems)})
        finally:
            proj.close()
    refs = _references(rows, leave_out)
    dropped = _leave_one_standard_out(refs, rows, comps, kv, toa)

    def spectra(rs):
        return len({(r["file"], r["field"], r["analysis"]) for r in rs})

    notes = []
    off = {n: t for n, t in totals_pct.items() if abs(t - 100.0) > 1.0 and any(r["standard"] == n for r in rows)}
    if off:
        notes.append("certificate totals renormalised to 100 %: "
                     + ", ".join(f"{n} {t:.2f} %" for n, t in sorted(off.items())))
    n_after = spectra([r for r in rows if "after the spectrum" in r["cup"]])
    if n_after:
        notes.append(f"{n_after} spectra normalised with a cup reading taken after them (none before, that day)")
    n_remark = spectra([r for r in rows if r["fit_problems"]])
    if n_remark:
        notes.append(f"{n_remark} spectra kept with a peak-fit remark (listed per spectrum in the spectra file)")
    if dropped:
        notes.append(f"leave-one-out error computed without {', '.join(dropped)} (matrix iteration did not converge)")
    lib = Library(kv=kv, toa_deg=toa, refs=refs, built=datetime.now().isoformat(timespec="seconds"),
                  spec=str(spec_path.resolve()), n_spectra=spectra(rows), skipped=skipped, min_std_wt=min_wt,
                  notes=notes)
    return lib, rows


def _z(sym: str) -> int:
    from ..io.elements import atomic_number
    return atomic_number(sym)


def _per_standard(rows, z, fam) -> dict[str, list[float]]:
    d: dict[str, list[float]] = {}
    for r in rows:
        if r["z"] == z and r["family"] == fam:
            d.setdefault(r["standard"], []).append(r["p_cps_na"])
    return d


def _references(rows, leave_out) -> dict[str, Reference]:
    refs = {}
    for z, fam in sorted({(r["z"], r["family"]) for r in rows}):
        d = _per_standard(rows, z, fam)
        lo = {k: v for k, v in leave_out.get(z, {}).items() if k in d}
        meds = {k: float(np.median(v)) for k, v in d.items() if k not in lo}
        if not meds:
            continue
        p = float(np.median(list(meds.values())))
        sd = float(np.std([m / p for m in meds.values()], ddof=1)) if len(meds) > 1 else float("nan")
        ref = Reference(z, fam, p, sd, {k: m / p for k, m in meds.items()},
                        sum(len(d[k]) for k in meds), left_out=lo)
        refs[ref.name] = ref
    return refs


def quantify(intensity: dict[tuple[int, str], float], refs: dict[tuple[int, str], float], kv: float, toa: float,
             o_by_stoichiometry: dict[int, float] | None = None, max_iter: int = 50, tol: float = 1e-6,
             fixed: dict[int, float] | None = None) -> dict[int, float]:
    """Normalised mass fractions from intensities (any common scale) and pure-element references (same scale).

    o_by_stoichiometry: {Z: mass of O per unit mass of element Z}; when set, O is added to the matrix by
    stoichiometry (not to the returned fractions).

    fixed: {Z: mass fraction of the whole sample} of atoms known to be there and not measured (an entered compound
    such as B2O3, its oxygen included). They are part of the matrix at those fractions, and the measured elements
    (with their stoichiometric O) share the rest. The entered elements other than O join the returned fractions,
    which then sum to 1 over the measured and the entered elements. The entered O is matrix only: it joins the
    stoichiometric O, or is dropped when O is measured (the measured O already holds it). An element both entered
    and measured is refused."""
    keys = list(intensity)
    measured = {z for z, _ in keys}
    fixed = {int(z): float(w) for z, w in (fixed or {}).items() if w > 0}
    both = sorted(symbol(z) for z in fixed if z in measured and z != 8)
    if both:
        raise RuntimeError(f"{', '.join(both)} is entered as not measured and is measured: keep one of the two")
    fix_el = {z: w for z, w in fixed.items() if z != 8}
    fix_o = 0.0 if 8 in measured else fixed.get(8, 0.0)
    f_fixed = sum(fix_el.values()) + fix_o
    if not f_fixed < 1.0:
        raise RuntimeError("the compounds entered as not measured make up the whole sample")
    o_per = o_by_stoichiometry or {}
    bad = [f"{symbol(z)} {fam}" for z, fam in keys if not (np.isfinite(refs[(z, fam)]) and refs[(z, fam)] > 0)]
    if bad:
        raise RuntimeError(f"reference intensity not above 0 for {', '.join(bad)}")
    raw = {k: intensity[k] / refs[k] for k in keys}
    tot = sum(max(v, 0.0) for v in raw.values())
    if not tot > 0:
        raise RuntimeError("no element with a net intensity above 0: nothing to quantify")
    c = {k[0]: max(raw[k], 0.0) / tot for k in keys}
    pure = {k: matrix.zaf({k[0]: 1.0}, k[0], k[1], kv, toa).intensity for k in keys}
    def sample(c):
        """Mass fractions of the whole sample for the relative fractions c of the measured elements: they and
        their stoichiometric O share what the entered atoms leave."""
        scale = (1.0 - f_fixed) / sum(v * (1.0 + o_per.get(z, 0.0)) for z, v in c.items())
        comp = {z: v * scale for z, v in c.items()}
        o = scale * sum(v * o_per.get(z, 0.0) for z, v in c.items()) + fix_o
        if o > 0:
            comp[8] = comp.get(8, 0.0) + o
        for z, w in fix_el.items():
            comp[z] = comp.get(z, 0.0) + w
        return comp, scale

    for _ in range(max_iter):
        comp, _scale = sample(c)
        new = {k[0]: max(raw[k], 0.0) * pure[k] / matrix.zaf(comp, k[0], k[1], kv, toa).intensity for k in keys}
        s = sum(new.values())
        new = {z: v / s for z, v in new.items()}
        done = max(abs(new[z] - c[z]) for z in new) < tol
        c = new
        if done:
            break
    else:
        raise RuntimeError(f"matrix iteration did not converge in {max_iter} steps")
    if not fix_el:
        return c
    _comp, scale = sample(c)
    out = {**{z: v * scale for z, v in c.items()}, **fix_el}
    n = sum(out.values())
    return {z: v / n for z, v in out.items()}


def _leave_one_standard_out(refs: dict[str, Reference], rows, comps, kv, toa) -> list[str]:
    """Quantify each standard (median intensity per element) with references built without it; store per element
    the median |C_pred / C_cert - 1| (compositions renormalised over the elements quantified). Returns the standards
    that could not be quantified (not part of the error)."""
    errs: dict[str, list[float]] = {k: [] for k in refs}
    dropped: list[str] = []
    for std in sorted({r["standard"] for r in rows}):
        mine = [r for r in rows if r["standard"] == std]
        inten, ref_wo = {}, {}
        for key, ref in refs.items():
            ps = [m * ref.p_cps_na for s, m in ref.standards.items() if s != std]
            vals = [r["i_cps_na"] for r in mine if r["z"] == ref.z and r["family"] == ref.family]
            if not ps or not vals:
                continue
            inten[(ref.z, ref.family)] = float(np.median(vals))
            ref_wo[(ref.z, ref.family)] = float(np.median(ps))
        if len(inten) < 2:
            continue
        comp = comps[std]
        # the matrix of the standard: its certified composition for what is not quantified (H, B ...)
        try:
            pred = quantify(inten, ref_wo, kv, toa)
        except RuntimeError:
            dropped.append(std)
            continue
        cert_tot = sum(comp[z] for z, _ in inten)
        for (z, fam) in inten:
            errs[f"{symbol(z)} {fam}"].append(abs(pred[z] / (comp[z] / cert_tot) - 1))
    for k, e in errs.items():
        refs[k].loo_rel_err = float(np.median(e)) if e else float("nan")
    return dropped


def calibration(lib: Library):
    """The library as a `composition.Calibration`: a = pure-element intensity, matrix correction on."""
    from .composition import Calibration, Sensitivity
    sens = {(r.z, r.family): Sensitivity(r.z, r.family, r.p_cps_na, r.rel_sd, len(r.standards), r.loo_rel_err)
            for r in lib.refs.values()}
    used = sorted({s for r in lib.refs.values() for s in r.standards})
    left = sorted({(s, f"{r.name}: {why}") for r in lib.refs.values() for s, why in r.left_out.items()})
    method, mat = f"{lib.method} (library built {lib.built})", {"kv": lib.kv, "toa_deg": lib.toa_deg}
    if lib.converted_from is not None:
        method += (f"; references measured at {lib.converted_from:g} kV, converted to {lib.kv:g} kV by the ratio of "
                   f"the emitted pure-element intensities of the same model (an estimate)")
        left += [(k, f"not converted: {why}") for k, why in lib.not_converted.items()]
        # a line below the overvoltage at which the peak fit would choose it freely: weak, and steep in beam energy
        weak = sorted(r.name for r in lib.refs.values()
                      if lib.kv / matrix.edge_kev(r.z, r.family) < MIN_OVERVOLTAGE)
        mat.update(converted_from_kv=lib.converted_from, conversion_factors=dict(lib.conversion),
                   near_threshold=weak)
    return Calibration(lib.kv, sens, used, left, method, matrix=mat)


def table(lib: Library) -> str:
    """Plain-text summary of a library: one row per element."""
    conv = "" if lib.converted_from is None else (f" (converted by calculation from the library measured at "
                                                  f"{lib.converted_from:g} kV: an estimate)")
    lines = [f"standards library: {lib.kv:g} kV{conv}, take-off {lib.toa_deg:g} deg, built {lib.built}, "
             f"{lib.n_spectra} spectra; skipped: " + (", ".join(f"{k} ({v})" for k, v in lib.skipped.items()) or "none"),
             f"{'line':6s} {'P (cps/nA)':>11s} {'spread':>7s} {'LOSO err':>8s}  standards (P relative to the median)"]
    for r in sorted(lib.refs.values(), key=lambda r: (r.z, r.family)):
        sd = f"{100 * r.rel_sd:5.1f} %" if np.isfinite(r.rel_sd) else "    n/a"
        lo = f"{100 * r.loo_rel_err:6.1f} %" if np.isfinite(r.loo_rel_err) else "     n/a"
        stds = "  ".join(f"{k} {v:.3f}" for k, v in sorted(r.standards.items(), key=lambda kv: kv[1]))
        out = f"; left out: {', '.join(f'{k} ({v})' for k, v in r.left_out.items())}" if r.left_out else ""
        if r.name in lib.conversion:
            out += f"; measured value x {lib.conversion[r.name]:.3f}"
        lines.append(f"{r.name:6s} {r.p_cps_na:11.0f} {sd:>7s} {lo:>8s}  {stds}{out}")
    lines += [f"not converted: {k} ({why})" for k, why in lib.not_converted.items()]
    if lib.converted_from is not None:
        lines.append(f"note: spread and LOSO err are those measured at {lib.converted_from:g} kV; the error of the "
                     f"conversion is not in them")
    lines += [f"note: {n}" for n in lib.notes]
    return "\n".join(lines)
