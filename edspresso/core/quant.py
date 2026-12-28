"""Quant table (EDAX's, or one computed by core.composition) -> wt%, at%, oxide wt%, oxide mol%, with sum checks.

Atomic weights: xraylib (lines.SOURCE). Oxide formulas: from a valence table that is an explicit
user assumption (edspresso/data/oxide_valences.json, overridable). EDAX's relative uncertainties apply
to wt fractions and are not propagated to at% or oxide wt% (shown blank there, not invented).
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

from ..config import load_json_with_override
from ..io.elements import symbol
from ..io.model import QuantResult
from . import lines as xlines
from .checks import WT_SUM_TOLERANCE, Flag

Z_O = 8
# Excluded elements above this wt fraction are flagged (they are missing from the oxide total).
EXCLUDED_FLAG_WT = 0.01


def load_valences() -> tuple[dict[str, int | None], list[str]]:
    data, used = load_json_with_override("oxide_valences.json")
    return {k: v for k, v in data.items() if not k.startswith("_")}, used


def oxide_formula(sym: str, valence: int) -> tuple[str, int, int]:
    """(formula, cations, oxygens) for a cation of valence v: MO(v/2) if v even, else M2Ov."""
    if valence <= 0:
        raise ValueError(f"valence must be positive, got {valence} for {sym}")
    x, y = (1, valence // 2) if valence % 2 == 0 else (2, valence)
    f = f"{sym}{x if x > 1 else ''}O{y if y > 1 else ''}"
    return f, x, y


# ------------------------------------------------------------------------------------------------ several spectra
@dataclass(frozen=True)
class Spread:
    """One quantity over several spectra: its mean and how much the spectra differ."""
    n: int
    mean: float
    sd: float  # sample standard deviation (n - 1) between the spectra; nan with one spectrum
    sem: float  # standard error of the mean, sd / sqrt(n); nan with one spectrum
    median_sigma: float  # median of the 1 sigma given for one spectrum; nan when none is known
    ratio: float  # sd / median_sigma: the scatter between the spectra in units of the uncertainty of one of them


def spread(values, sigmas=()) -> Spread | None:
    """Mean, sample standard deviation and standard error of the values of one row over the spectra that have one;
    None without a value. sigmas: the 1 sigma of each value (same order); those that are not known (nan) are not in
    the median, and the ratio is nan when none is known or with one spectrum. A value that is not a finite number
    is refused: the caller leaves out the cells with no value and says how many."""
    x = [float(v) for v in values]
    if not x:
        return None
    if not all(math.isfinite(v) for v in x):
        raise ValueError("spread: a value is not a finite number")
    n = len(x)
    mean = math.fsum(x) / n
    nan = float("nan")
    sd = math.sqrt(math.fsum((v - mean) ** 2 for v in x) / (n - 1)) if n > 1 else nan
    known = sorted(float(s) for s in sigmas if s is not None and math.isfinite(s) and s > 0)
    med = nan if not known else (known[len(known) // 2] if len(known) % 2 else
                                 0.5 * (known[len(known) // 2 - 1] + known[len(known) // 2]))
    return Spread(n, mean, sd, sd / math.sqrt(n) if n > 1 else nan, med, sd / med if n > 1 and known else nan)


# ------------------------------------------------------------------------------------------------ oxygen bookkeeping
def oxide_units(zs, valences: dict[str, int | None],
                entered: dict[int, tuple[str, float]] | None = None) -> dict[int, tuple[float, float]]:
    """{Z: (cations, oxygens) of one formula unit of its oxide} for the elements written as an oxide: by the valence
    table (`oxide_formula`), or as typed for a compound entered as not measured (`QuantResult.entered`; an element
    entered alone brings no oxygen). Oxygen itself and the elements with no valence are absent."""
    out: dict[int, tuple[float, float]] = {}
    for z in zs:
        z = int(z)
        if z == Z_O:
            continue
        if entered and z in entered:
            formula = entered[z][0]
            fr, molar = xlines.compound_mass_fractions(formula), xlines.compound_molar_mass(formula)
            out[z] = (fr[z] * molar / xlines.atomic_weight(z), fr.get(Z_O, 0.0) * molar / xlines.atomic_weight(Z_O))
            continue
        v = valences.get(symbol(z))
        if v:
            _, x, y = oxide_formula(symbol(z), int(v))
            out[z] = (float(x), float(y))
    return out


def atoms_per_oxygens(wt_frac: dict[int, float], units: dict[int, tuple[float, float]],
                      n_oxygens: float) -> dict[int, float]:
    """Atoms of each cation in a formula unit holding n_oxygens oxygens: the usual calculation of a mineral or glass
    formula from an analysis (W.A. Deer, R.A. Howie and J. Zussman, An Introduction to the Rock-Forming Minerals,
    appendix "Calculation of a chemical formula from a mineral analysis").

    wt_frac: mass fractions on any common scale (only their ratios count). units: `oxide_units`; a cation brings
    oxygens / cations oxygens (half its valence), so oxygen is taken by stoichiometry and a measured O is not
    used. moles_i = wt_i / A_i; atoms_i = moles_i x n_oxygens / sum(moles_j x oxygens_j / cations_j). Elements
    without a unit, or with nothing measured, are not in the result. ValueError when n_oxygens is not above 0 or
    when no cation brings oxygen."""
    if not (math.isfinite(n_oxygens) and n_oxygens > 0):
        raise ValueError(f"the number of oxygens of the formula must be above 0, got {n_oxygens}")
    moles = {z: float(wt_frac[z]) / xlines.atomic_weight(z) for z in units if wt_frac.get(z, 0.0) > 0}
    oxygens = math.fsum(n * units[z][1] / units[z][0] for z, n in moles.items())
    if not oxygens > 0:
        raise ValueError("no element with a valence: no oxygen to count the formula on")
    return {z: n * n_oxygens / oxygens for z, n in moles.items()}


def formula_atoms(q: QuantResult, n_oxygens: float, valences: dict[str, int | None] | None = None) -> dict[int, float]:
    """`atoms_per_oxygens` of a quant result: {Z: atoms per formula unit of n_oxygens oxygens}, cations by the
    valence table (the one in use when none is given), entered compounds as typed."""
    if valences is None:
        valences, _ = load_valences()
    wt = {int(z): float(w) for z, w in zip(q.z, q.wt_frac)}
    return atoms_per_oxygens(wt, oxide_units(q.z, valences, q.entered), n_oxygens)


def oxygen_check(wt_frac: dict[int, float],
                 units: dict[int, tuple[float, float]]) -> tuple[float, float, float] | None:
    """The oxygen measured against the oxygen the oxides of the cations hold: (ratio, measured O, O of the oxides),
    the last two as atomic fractions of the analysis as measured (the atoms of every element in wt_frac, measured
    O included), so that the ratio is their quotient and is also O atoms measured / O atoms the valences ask for.
    By hand from an at % table: O of the oxides = sum over the cations of at % x oxygens / cations (half the
    valence). 1 for a stoichiometric oxide. Facts, no verdict: water, carbonate, another valence than the table's
    or the calibration of O K all move it.

    None when it cannot be said: O not in wt_frac, an element other than O without a unit (`oxide_units`: its
    valence is missing), or cations that ask for no oxygen."""
    if not wt_frac.get(Z_O, 0.0) > 0 or any(z != Z_O and z not in units for z in wt_frac):
        return None
    moles = {z: float(w) / xlines.atomic_weight(z) for z, w in wt_frac.items()}
    total = math.fsum(moles.values())
    needed = math.fsum(n * units[z][1] / units[z][0] for z, n in moles.items() if z != Z_O)
    if not needed > 0:
        return None
    return moles[Z_O] / needed, moles[Z_O] / total, needed / total


def oxygen_ratio(q: QuantResult, valences: dict[str, int | None] | None = None) -> tuple[float, float, float] | None:
    """`oxygen_check` of a quant result (valence table in use when none is given, entered compounds as typed)."""
    if valences is None:
        valences, _ = load_valences()
    wt = {int(z): float(w) for z, w in zip(q.z, q.wt_frac)}
    return oxygen_check(wt, oxide_units(q.z, valences, q.entered))


def nominal_in_basis(compounds, basis: str, zs, units: dict[int, tuple[float, float]] | None = None,
                     in_total=()) -> dict[int, float]:
    """A composition given as compounds with their weights, in a basis of the Composition tab: {Z: fraction} for
    the rows zs, normalised to 1 over them. An element of the compounds that is not in zs is left out (the caller
    says which); a row the compounds do not hold is 0.

    compounds: [(formula, weight)], weights on any common scale (wt % as typed); the masses of the elements come
    from the formulas (xraylib's parser and atomic weights, `core.lines`).
    basis: "wt" mass fractions of the elements; "at" atomic fractions (mass / atomic weight); "oxwt" mass
    fractions of the oxides, each element of zs written as the oxide of `units` (`oxide_units`: (cations, oxygens)
    of the formula unit; mass of oxide = mass of the element x (x A + y A_O) / (x A)), whatever compound it was
    given in (FeO given, Fe2O3 listed when the table says so); "oxmol" mole fractions of those formula units
    (mass of the element / (x A)). In the oxide bases a row without a unit is not in the result.
    in_total: for "oxwt" only, elements that are not written as oxides and still count in the total (measured
    elements with no valence next to an entered compound, as in `quant_table`): the fractions then sum to less
    than 1. ValueError when the compounds hold none of the rows, or for another basis."""
    if basis not in ("wt", "at", "oxwt", "oxmol"):
        raise ValueError(f"no nominal composition in the basis '{basis}'")
    mass: dict[int, float] = {}
    for formula, weight in compounds:
        for z, f in xlines.compound_mass_fractions(formula).items():
            mass[z] = mass.get(z, 0.0) + float(weight) * f
    a_o = xlines.atomic_weight(Z_O)
    out: dict[int, float] = {}
    for z in zs:
        z, m = int(z), mass.get(int(z), 0.0)
        if basis == "wt":
            out[z] = m
        elif basis == "at":
            out[z] = m / xlines.atomic_weight(z)
        elif units is not None and z in units:
            x, y = units[z]
            out[z] = m * (x * xlines.atomic_weight(z) + y * a_o) / (x * xlines.atomic_weight(z)) if basis == "oxwt" \
                else m / (x * xlines.atomic_weight(z))
    total = math.fsum(out.values()) + (math.fsum(mass.get(int(z), 0.0) for z in in_total) if basis == "oxwt" else 0.0)
    if not total > 0:
        raise ValueError("the nominal composition holds none of the elements of the table")
    return {z: v / total for z, v in out.items()}


def oxygen_sentence(check: tuple[float, float, float]) -> str:
    """An `oxygen_check` in words, as the Composition tab and its export give it."""
    ratio, measured, needed = check
    return (f"O measured / O of the oxides = {ratio:.2f} (measured {100 * measured:.1f} at %, "
            f"{100 * needed:.1f} at % from the valences)")


@dataclass
class QuantRow:
    z: int
    symbol: str
    shell: str
    wt_frac: float
    wt_rel_unc: float
    net_cps: float
    net_rel_err: float
    at_frac: float
    oxide: str | None = None
    oxide_wt_frac: float | None = None  # normalized to the oxide total
    oxide_wt_frac_unnorm: float | None = None  # element wt fraction expressed as oxide, not normalized
    oxide_mol_frac: float | None = None  # moles of the oxide formula unit / moles of all oxides (normalized)


@dataclass
class QuantTable:
    label: str
    source: str
    rows: list[QuantRow]
    wt_sum: float
    at_sum: float
    oxide_sum_unnorm: float | None
    o_measured_wt_frac: float | None
    o_stoich_wt_frac: float | None
    excluded: list[str]
    flags: list[Flag] = field(default_factory=list)
    sources: dict = field(default_factory=dict)


def quant_table(q: QuantResult, label: str, valences: dict[str, int | None] | None = None,
                valence_files: list[str] | None = None) -> QuantTable:
    if valences is None:
        valences, valence_files = load_valences()
    flags: list[Flag] = [Flag("info", label, step) for step in q.processing]
    aw = {int(z): xlines.atomic_weight(int(z)) for z in q.z}
    moles = {int(z): float(w) / aw[int(z)] for z, w in zip(q.z, q.wt_frac)}
    mol_tot = sum(moles.values())
    rows = []
    for i, z in enumerate(q.z):
        z = int(z)
        rows.append(QuantRow(z=z, symbol=symbol(z), shell=q.shell[i], wt_frac=float(q.wt_frac[i]),
                             wt_rel_unc=float(q.wt_rel_unc[i]), net_cps=float(q.net_cps[i]),
                             net_rel_err=float(q.net_rel_err[i]),
                             at_frac=moles[z] / mol_tot if mol_tot > 0 else float("nan")))
    wt_sum = sum(r.wt_frac for r in rows)
    if abs(wt_sum - 1) > WT_SUM_TOLERANCE:
        flags.append(Flag("warning", label, f"weight fractions sum to {wt_sum:.4f}"))

    # oxides
    excluded, o_stoich, ox_unnorm = [], 0.0, {}
    a_o = xlines.atomic_weight(Z_O)
    # compounds typed as not measured are listed as typed, at the wt % typed (of the whole sample), whatever the
    # valence table says; the oxides of the measured elements share the rest
    entered = {int(z): (f, float(w)) for z, (f, w) in q.entered.items()}
    ent_unnorm = {}
    for r in rows:
        if r.z == Z_O:
            continue
        if r.z in entered:
            fr = xlines.compound_mass_fractions(entered[r.z][0])
            r.oxide = entered[r.z][0]
            r.oxide_wt_frac_unnorm = r.wt_frac / fr[r.z]
            ent_unnorm[r.z] = r.oxide_wt_frac_unnorm
            o_stoich += r.wt_frac * fr.get(Z_O, 0.0) / fr[r.z]
            continue
        v = valences.get(r.symbol)
        if v is None:
            excluded.append(r.symbol)
            if r.wt_frac > EXCLUDED_FLAG_WT:
                flags.append(Flag("warning", label, f"{r.symbol} ({100 * r.wt_frac:.2f} wt%) not converted to an oxide "
                                                     f"(valence not set); it is missing from the oxide total"))
            continue
        f, x, y = oxide_formula(r.symbol, int(v))
        factor = (x * aw[r.z] + y * a_o) / (x * aw[r.z])
        r.oxide = f
        r.oxide_wt_frac_unnorm = r.wt_frac * factor
        ox_unnorm[r.z] = r.oxide_wt_frac_unnorm
        o_stoich += r.wt_frac * y * a_o / (x * aw[r.z])
    ox_sum = sum(ox_unnorm.values()) if ox_unnorm else None
    # without an entry the oxides are normalised to 100 % among themselves (an element with no valence is missing
    # from that total, and flagged). With an entry the wt % are of the whole sample: the oxides and the measured
    # elements that are not converted share what the entries leave, so the oxide rows then add up to less than 100
    rest = 1.0 - sum(w for _, w in entered.values())
    share = (ox_sum or 0.0) + (sum(r.wt_frac for r in rows if r.symbol in excluded) if entered else 0.0)
    for r in rows:
        if r.z in ox_unnorm and share:
            r.oxide_wt_frac = rest * ox_unnorm[r.z] / share
        elif r.z in ent_unnorm:
            r.oxide_wt_frac = entered[r.z][1]
    if ent_unnorm:
        ox_sum = (ox_sum or 0.0) + sum(ent_unnorm.values())
    # oxide mol%: moles of each oxide formula unit (e.g. Na2O, SiO2) = oxide mass / its molar mass
    ox_mol = {}
    for r in rows:
        if r.z in ox_unnorm and r.oxide_wt_frac is not None:
            _, x, y = oxide_formula(r.symbol, int(valences[r.symbol]))
            ox_mol[r.z] = r.oxide_wt_frac / (x * aw[r.z] + y * a_o)
        elif r.z in ent_unnorm:
            ox_mol[r.z] = r.oxide_wt_frac / xlines.compound_molar_mass(entered[r.z][0])
    mol_sum = sum(ox_mol.values())
    for r in rows:
        if r.z in ox_mol and mol_sum > 0:
            r.oxide_mol_frac = ox_mol[r.z] / mol_sum
    o_meas = next((r.wt_frac for r in rows if r.z == Z_O), None)
    if any(r.wt_frac < 0 for r in rows):
        flags.append(Flag("error", label, "negative weight fraction"))
    return QuantTable(
        label=label, source=q.source, rows=rows, wt_sum=wt_sum, at_sum=sum(r.at_frac for r in rows),
        oxide_sum_unnorm=ox_sum, o_measured_wt_frac=o_meas,
        o_stoich_wt_frac=o_stoich if (ox_unnorm or ent_unnorm) else None,
        excluded=excluded, flags=flags,
        sources={"wt_frac, uncertainties, net intensities": "EDAX SPCXML (file)",
                 "processing of the stored values": list(q.processing),
                 "atomic weights": xlines.SOURCE, "oxide valences": valence_files or ["(given by caller)"],
                 "valences used": {r.symbol: valences.get(r.symbol) for r in rows if r.z != Z_O}},
    )
