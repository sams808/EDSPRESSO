"""Quant table (EDAX's, or one computed by core.composition) -> wt%, at%, oxide wt%, oxide mol%, with sum checks.

Atomic weights: xraylib (lines.SOURCE). Oxide formulas: from a valence table that is an explicit
user assumption (edspresso/data/oxide_valences.json, overridable). EDAX's relative uncertainties apply
to wt fractions and are not propagated to at% or oxide wt% (shown blank there, not invented).
"""

from __future__ import annotations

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
