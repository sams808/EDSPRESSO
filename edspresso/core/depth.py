"""Analysed depth: how deep the signal of a spectrum comes from, for the composition found in that spectrum.

Two depths, both as mass depths (ug/cm^2: depth x density), which is what the physics gives; a depth in micrometres
needs the density of the sample, which the file does not hold (`depth_um`).

- Per line family: the depth above which a fraction (`FRACTION`, 90 %) of the X-rays that leave the sample towards
  the detector are produced, from the depth distribution phi(rho z) of the XPP model (`core.matrix`, Pouchou &
  Pichoir 1991) and the absorption along the take-off direction. The same without absorption is the depth holding
  that fraction of the X-rays generated. Soft, strongly absorbed lines come from much nearer the surface than hard
  ones in the same spot.
- Per spectrum: the electron range of Kanaya & Okayama, J. Phys. D: Appl. Phys. 5 (1972) 43,
  rho R = 0.0276 A E0^1.67 / Z^0.889 (micrometres x g/cm^3, E0 in keV), the elements of a compound combined as
  1 / sum(w_i / (rho R)_i) on mass fractions as in NIST EPQ (ElectronRange.KanayaAndOkayama1972).

Assumptions, stated in the result: a flat, homogeneous, bulk sample (no coating, no layer, no inclusion smaller than
the depth); the matrix is the composition quantified in the spectrum, with O by stoichiometry (valence table) when
O is not quantified; X-rays excited by other X-rays (fluorescence), which come from deeper, are not counted.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

from ..io.elements import symbol
from . import lines as xlines
from . import matrix

FRACTION = 0.90  # share of the emitted X-rays that defines the depth (a choice, recorded in every result)
KO_SOURCE = ("electron range: Kanaya & Okayama, J. Phys. D 5 (1972) 43, rho R = 0.0276 A E0^1.67 / Z^0.889 "
             "um g/cm3; compounds as 1 / sum(w_i / (rho R)_i) (NIST EPQ)")
METHOD = (f"depth above which {100 * FRACTION:.0f} % of the emitted X-rays of a line are produced: XPP phi(rho z) "
          f"(Pouchou & Pichoir 1991) with absorption along the take-off direction, flat homogeneous bulk sample, "
          f"fluorescence not counted; " + KO_SOURCE)
_UG_PER_G = 1.0e6


def depth_um(mass_depth_ug_cm2: float, density_g_cm3: float) -> float:
    """Depth in micrometres of a mass depth in ug/cm^2 for a density in g/cm^3 (1 ug/cm^2 at 1 g/cm^3 = 0.01 um)."""
    if not density_g_cm3 > 0:
        raise ValueError(f"density must be above 0 g/cm3, got {density_g_cm3}")
    return mass_depth_ug_cm2 / (100.0 * density_g_cm3)


def electron_range_ug_cm2(comp: dict[int, float], e0_kev: float) -> float:
    """Kanaya-Okayama electron range of a composition {Z: mass fraction}, as a mass depth (ug/cm^2)."""
    comp = matrix._norm(comp)
    # 0.0276 um g/cm^3 = 2.76 ug/cm^2
    inv = sum(w / (2.76 * xlines.atomic_weight(z) * e0_kev ** 1.67 / z ** 0.889) for z, w in comp.items())
    return 1.0 / inv


def _cumulative(p: matrix.XPP, chi: float, t: float) -> float:
    """Integral from 0 to t (g/cm^2) of phi(rho z) exp(-chi rho z), phi = A exp(-a rz) + (B rz + phi0 - A) exp(-b rz)."""
    ka, kb = p.a + chi, p.b + chi
    return (p.big_a * -math.expm1(-ka * t) / ka + (p.phi0 - p.big_a) * -math.expm1(-kb * t) / kb
            + p.big_b * (1.0 - math.exp(-kb * t) * (1.0 + kb * t)) / (kb * kb))


def line_depth_ug_cm2(comp: dict[int, float], z: int, family: str, e0_kev: float, toa_deg: float | None,
                      fraction: float = FRACTION) -> float:
    """Mass depth (ug/cm^2) above which `fraction` of the X-rays of a line family are produced, among those that
    leave the sample at the take-off angle; toa_deg None: among those generated (no absorption)."""
    if not 0.0 < fraction < 1.0:
        raise ValueError(f"fraction must be between 0 and 1, got {fraction}")
    comp = matrix._norm(comp)
    p = matrix.xpp(comp, z, family, e0_kev)
    chi = 0.0 if toa_deg is None else matrix.mac(comp, matrix.line_kev(z, family)) / math.sin(math.radians(toa_deg))
    total = p.emitted(chi)
    if not (total > 0 and p.a + chi > 0 and p.b + chi > 0):
        raise ValueError(f"no depth distribution for {symbol(z)} {family} at {e0_kev:g} kV in this matrix")
    # the cumulative curve rises from 0 to the total: first step that passes the fraction, then bisection inside it
    lo, hi = 0.0, 0.05 / (p.b + chi)
    for _ in range(200):
        if _cumulative(p, chi, hi) >= fraction * total:
            break
        lo, hi = hi, hi * 1.5
    else:
        raise ValueError(f"depth of {symbol(z)} {family} not found")
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if _cumulative(p, chi, mid) >= fraction * total:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi) * _UG_PER_G


@dataclass
class LineDepth:
    z: int
    family: str
    emitted_ug_cm2: float  # nan with `note` when it cannot be computed
    generated_ug_cm2: float
    note: str = ""

    @property
    def name(self) -> str:
        return f"{symbol(self.z)} {self.family}"


@dataclass
class Depths:
    """Analysed depths of one spectrum (mass depths; `depth_um` for micrometres)."""
    beam_kv: float
    toa_deg: float
    matrix: dict[int, float]  # {Z: mass fraction} used
    range_ug_cm2: float
    lines: list[LineDepth] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)  # what the matrix is made of, in sentences

    def of(self, z: int) -> LineDepth | None:
        return next((ln for ln in self.lines if ln.z == z), None)

    def record(self) -> dict:
        return {"method": METHOD, "fraction": FRACTION, "beam_kv": self.beam_kv, "take_off_deg": self.toa_deg,
                "matrix_mass_fractions": {symbol(z): w for z, w in sorted(self.matrix.items())},
                "electron_range_ug_cm2": self.range_ug_cm2, "notes": list(self.notes),
                "lines": {ln.name: {"emitted_ug_cm2": ln.emitted_ug_cm2, "generated_ug_cm2": ln.generated_ug_cm2,
                                    **({"note": ln.note} if ln.note else {})} for ln in self.lines}}


def oxygen_per_mass(z: int) -> float:
    """Mass of oxygen bound to a unit mass of an element in its oxide of the valence table (0: no valence set)."""
    from .quant import Z_O, load_valences, oxide_formula
    valences, _ = load_valences()
    v = valences.get(symbol(z))
    if not v or z == Z_O:
        return 0.0
    _, x, y = oxide_formula(symbol(z), int(v))
    return y * xlines.atomic_weight(Z_O) / (x * xlines.atomic_weight(z))


def sample_matrix(wt: dict[int, float]) -> tuple[dict[int, float], list[str]]:
    """The matrix of a quantified spectrum: its mass fractions {Z: w} (measured and entered elements), with O added
    by stoichiometry from the valence table when O is not among them. Returns it normalised, and what was done."""
    from .quant import Z_O
    comp = {int(z): float(w) for z, w in wt.items() if w and w > 0}
    if not comp:
        raise ValueError("no quantified element: no matrix to compute a depth in")
    notes = []
    if Z_O not in comp:
        o = sum(w * oxygen_per_mass(z) for z, w in comp.items())
        if o > 0:
            comp[Z_O] = o
            notes.append("O not quantified: added to the matrix by stoichiometry from the valence table")
    return matrix._norm(comp), notes


def analysed(wt: dict[int, float], families: list[tuple[int, str]], beam_kv: float, toa_deg: float) -> Depths:
    """Depths for a spectrum quantified as `wt` ({Z: mass fraction}, any normalisation), for the line families
    fitted in it, at its beam energy and take-off angle."""
    if not (beam_kv and beam_kv > 0):
        raise ValueError("beam energy not recorded: no depth")
    comp, notes = sample_matrix(wt)
    out = Depths(float(beam_kv), float(toa_deg), comp, electron_range_ug_cm2(comp, beam_kv), notes=notes)
    for z, fam in families:
        nan = float("nan")
        if beam_kv <= matrix.edge_kev(z, fam):
            out.lines.append(LineDepth(z, fam, nan, nan, f"not excited at {beam_kv:g} kV"))
            continue
        try:
            gen = line_depth_ug_cm2(comp, z, fam, beam_kv, None)
            if not 0 < toa_deg <= 90:
                out.lines.append(LineDepth(z, fam, nan, gen, "take-off angle not recorded: generated depth only"))
                continue
            out.lines.append(LineDepth(z, fam, line_depth_ug_cm2(comp, z, fam, beam_kv, toa_deg), gen))
        except (ValueError, ZeroDivisionError, OverflowError) as exc:
            out.lines.append(LineDepth(z, fam, nan, nan, str(exc)))
    return out
