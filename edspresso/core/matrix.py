"""Matrix correction for bulk, flat, polished samples: XPP phi(rho z) (atomic number + absorption) and Reed
characteristic fluorescence.

Sources. The equations are those of
- J.L. Pouchou and F. Pichoir, "Quantitative analysis of homogeneous or stratified microvolumes applying the model
  PAP", in Electron Probe Quantitation, K.F.J. Heinrich and D.E. Newbury (eds), Plenum (1991) 31-75 (XPP),
- S.J.B. Reed, Electron Probe Microanalysis, 2nd ed., Cambridge University Press (1993) (fluorescence), with the
  ionisation depth ratio of S.J.B. Reed, Microbeam Analysis (1990) 109 and the Lenard coefficient of
  K.F.J. Heinrich, EPASA 2 (1967) paper 7,
- the mean ionisation potential of C. Zeller in J. Ruste and M. Gantois, J. Phys. D 8 (1975) 872,
as implemented in the NIST EPQ library of DTSA-II (N.W.M. Ritchie, public domain, github.com/usnistgov/EPQ:
XPP1991.java, BackscatterFactor/SurfaceIonization/StoppingPower/ProportionalIonizationCrossSection.java,
Fluorescence.java). This module is a Python port of those routines; numbers inside the equations are the
published coefficients of the papers above, not fitted here.

Physical data (edge and line energies, mass absorption coefficients, fluorescence yields, jump ratios, atomic
weights, radiative rates) come from xraylib (`core.lines.SOURCE`).

Differences from EPQ, stated so they can be checked:
- mass absorption coefficients are xraylib's CS_Total (EPQ default: Chantler 2005; Reed fluorescence: Heinrich);
- absorption is computed at the energy of the family's main line (K alpha1, L alpha1, M alpha1) instead of a
  weighted set of transitions;
- in the fluorescence sum, the weight of a primary family is the fraction of that family's emission (xraylib
  radiative rates of the primary element's main shell) above the edge; EPQ uses its own line-weight tables;
- continuum fluorescence is not included (as in EPQ's XPP default).

Units: energies in keV, mass depths in g/cm^2, mass absorption coefficients in cm^2/g, compositions as mass
fractions {Z: w}. Results are ratios, so the common constants of the phi(rho z) area cancel.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from functools import lru_cache

import xraylib as xrl

SHELL = {"K": xrl.K_SHELL, "L": xrl.L3_SHELL, "M": xrl.M5_SHELL}
MAIN_LINE = {"K": xrl.KA1_LINE, "L": xrl.LA1_LINE, "M": xrl.MA1_LINE}
FAMILY_RANK = {"K": 1, "L": 2, "M": 3}
# Lines of each family's main shell used to weight a fluorescing primary (radiative rates from xraylib).
_FAMILY_LINES = {
    "K": (xrl.K_SHELL, (xrl.KL1_LINE, xrl.KL2_LINE, xrl.KL3_LINE, xrl.KM1_LINE, xrl.KM2_LINE, xrl.KM3_LINE,
                        xrl.KM4_LINE, xrl.KM5_LINE, xrl.KN1_LINE, xrl.KN2_LINE, xrl.KN3_LINE, xrl.KN4_LINE,
                        xrl.KN5_LINE)),
    "L": (xrl.L3_SHELL, (xrl.L3M1_LINE, xrl.L3M2_LINE, xrl.L3M3_LINE, xrl.L3M4_LINE, xrl.L3M5_LINE,
                         xrl.L3N1_LINE, xrl.L3N4_LINE, xrl.L3N5_LINE, xrl.L3O1_LINE, xrl.L3O4_LINE, xrl.L3O5_LINE)),
    "M": (xrl.M5_SHELL, (xrl.M5N6_LINE, xrl.M5N7_LINE)),
}
# Reed (1993) family factor: ratio of ionisation probabilities between K, L and M shells (EPQ Fluorescence.java).
_FAMILY_FACTOR = {("K", "K"): 1.0, ("L", "L"): 1.0, ("M", "M"): 1.0, ("K", "L"): 1.0 / 0.24, ("L", "K"): 0.24,
                  ("M", "K"): 0.02, ("M", "L"): 0.02}
# Reed (1993) cut-off, as in EPQ: primaries more than 5 keV (K) / 3.5 keV (L, M) above the edge are ignored.
_FLUOR_DELTA_KEV = {"K": 5.0, "L": 3.5, "M": 3.5}
SOURCE = ("XPP: Pouchou & Pichoir, Electron Probe Quantitation (1991) 31; fluorescence: Reed, Electron Probe "
          "Microanalysis (1993); ported from NIST EPQ (DTSA-II); MACs and atomic data: xraylib")


def _norm(comp: dict[int, float]) -> dict[int, float]:
    s = sum(w for w in comp.values() if w > 0)
    if s <= 0:
        raise ValueError("composition with no positive mass fraction")
    return {int(z): w / s for z, w in comp.items() if w > 0}


@lru_cache(maxsize=None)
def edge_kev(z: int, family: str) -> float:
    return xrl.EdgeEnergy(int(z), SHELL[family])


@lru_cache(maxsize=None)
def line_kev(z: int, family: str) -> float:
    return xrl.LineEnergy(int(z), MAIN_LINE[family])


@lru_cache(maxsize=None)
def _mu_el(z: int, e_kev: float) -> float:
    return xrl.CS_Total(int(z), float(e_kev))


def mac(comp: dict[int, float], e_kev: float) -> float:
    """Mass absorption coefficient of a composition (cm^2/g), mass-fraction weighted."""
    return sum(w * _mu_el(z, round(e_kev, 6)) for z, w in comp.items())


def _mean_zb(comp: dict[int, float]) -> float:
    """PAP mean atomic number (sum C_i sqrt(Z_i))^2 (EPQ PAP1991.papMeanAtomicNumber)."""
    return sum(w * math.sqrt(z) for z, w in comp.items()) ** 2


def _eta(comp: dict[int, float]) -> float:
    """Backscatter coefficient, Pouchou & Pichoir 1991 (EPQ BackscatterCoefficient.PouchouAndPichoir91)."""
    zp = _mean_zb(comp)
    return 1.75e-3 * zp + 0.37 * (1.0 - math.exp(-0.015 * zp ** 1.3))


def _j_kev(comp: dict[int, float]) -> float:
    """Mean ionisation potential (keV): Zeller (1975) per element, ln-averaged with weights C Z / A."""
    m = lnj = 0.0
    for z, w in comp.items():
        cza = w * z / xrl.AtomicWeight(int(z))
        m += cza
        lnj += cza * math.log((10.04 + 8.25 * math.exp(-z / 11.22)) * z / 1000.0)
    return math.exp(lnj / m)


def _m_exponent(z: int, family: str) -> float:
    """Exponent of the PAP proportional ionisation cross section (Pouchou & Pichoir 1986, EPQ Pouchou86ICX)."""
    if family == "K":
        return 0.86 + 0.12 * math.exp(-z * z / 25.0)
    return 0.82 if family == "L" else 0.78


def _q_family(z: int, family: str, e0_kev: float) -> float:
    ec = edge_kev(z, family)
    u = e0_kev / ec
    return 0.0 if u <= 1.0 else math.log(u) / (ec * ec * u ** _m_exponent(z, family))


def _inv_stopping(comp: dict[int, float], z: int, family: str, e0_kev: float) -> float:
    """PAP 1/S integral (EPQ StoppingPower.Pouchou1991.computeInv, in g / (keV cm^2) units)."""
    big_m = sum(w * zz / xrl.AtomicWeight(int(zz)) for zz, w in comp.items())
    j = _j_kev(comp)
    v0 = e0_kev / j
    d = (6.6e-6, 1.12e-5 * (1.35 - 0.45 * j * j), 2.2e-6 / j)
    p = (0.78, 0.1, 0.25 * (j - 2.0))
    m = _m_exponent(z, family)
    u0 = e0_kev / edge_kev(z, family)
    tmp = 0.0
    for dk, pk in zip(d, p):
        tk = 1.0 + pk - m
        tmp += dk * (v0 / u0) ** pk * (tk * u0 ** tk * math.log(u0) - u0 ** tk + 1.0) / (tk * tk)
    return (u0 / (v0 * big_m)) * tmp


ETA_SOURCE = ("Pouchou & Pichoir, in Electron Probe Quantitation (Heinrich & Newbury eds., Plenum 1991), as in NIST "
              "EPQ BackscatterCoefficient.PouchouAndPichoir91")


def backscatter_coefficient(mean_zb):
    """Backscatter coefficient from the PAP mean atomic number (sum C_i sqrt(Z_i))^2: the formula of `_eta`, for a
    float or an array of mean atomic numbers (a map)."""
    import numpy as np
    zp = np.asarray(mean_zb, dtype=np.float64)
    return 1.75e-3 * zp + 0.37 * (1.0 - np.exp(-0.015 * zp ** 1.3))


def _backscatter_r(comp: dict[int, float], z: int, family: str, e0_kev: float) -> float:
    """Backscatter loss factor R (Pouchou & Pichoir 1991, EPQ BackscatterFactor.Pouchou1991)."""
    eta = _eta(comp)
    w = 0.595 + eta / 3.7 + eta ** 4.55
    u0 = e0_kev / edge_kev(z, family)
    ju = 1.0 + u0 * (math.log(u0) - 1.0)
    q = (2.0 * w - 1.0) / (1.0 - w)
    gu = (u0 - 1.0 - (1.0 - u0 ** -(1.0 + q)) / (1.0 + q)) / ((2.0 + q) * ju)
    return 1.0 - eta * w * (1.0 - gu)


def _phi0(comp: dict[int, float], z: int, family: str, e0_kev: float) -> float:
    """Surface ionisation phi(0) (Pouchou & Pichoir 1991, EPQ SurfaceIonization.Pouchou1991)."""
    eta = _eta(comp)
    u0 = e0_kev / edge_kev(z, family)
    r = 2.0 - 2.3 * eta
    return 1.0 + 3.3 * (1.0 - u0 ** -r) * eta ** 1.2


@dataclass(frozen=True)
class XPP:
    """Parameters of one phi(rho z) curve: A exp(-a rz) + (B rz + phi0 - A) exp(-b rz), rz in g/cm^2."""
    phi0: float
    big_a: float
    big_b: float
    a: float
    b: float
    eps: float
    area: float  # F, the integral of phi(rho z) (generated intensity, same arbitrary unit for std and unknown)
    r: float  # backscatter factor R

    def emitted(self, chi: float) -> float:
        """Integral of phi(rho z) exp(-chi rho z) (EPQ XPP1991.computeZACorrection); chi in cm^2/g."""
        b, a_eps = self.b, self.big_a * self.b * self.eps
        return ((self.phi0 + self.big_b / (b + chi)) - a_eps / (b * (1.0 + self.eps) + chi)) / (b + chi)

    def curve(self, rz_g_cm2: float) -> float:
        if rz_g_cm2 < 0:
            return 0.0
        return self.big_a * math.exp(-self.a * rz_g_cm2) + (self.big_b * rz_g_cm2 + self.phi0 - self.big_a) * \
            math.exp(-self.b * rz_g_cm2)


_TINY = 1.0e-6


def xpp(comp: dict[int, float], z: int, family: str, e0_kev: float) -> XPP:
    """The XPP phi(rho z) parameters for line family `family` of element `z` in `comp` (EPQ XPP1991.initialize)."""
    comp = _norm(comp)
    if e0_kev <= edge_kev(z, family):
        raise ValueError(f"beam {e0_kev} keV below the {family} edge of Z={z}")
    rr = _backscatter_r(comp, z, family, e0_kev)
    area = rr * _inv_stopping(comp, z, family, e0_kev) / _q_family(z, family, e0_kev)
    phi0 = _phi0(comp, z, family, e0_kev)
    zb = _mean_zb(comp)
    u0 = e0_kev / edge_kev(z, family)
    x = 1.0 + 1.3 * math.log(zb)
    y = 0.2 + zb / 200.0
    r_bar = area / (1.0 + x * math.log(1.0 + y * (1.0 - u0 ** -0.42)) / math.log(1.0 + y))
    if area / r_bar < phi0:
        r_bar = area / phi0
    g = 0.22 * math.log(4.0 * zb) * (1.0 - 2.0 * math.exp(zb * (1.0 - u0) / 15.0))
    h = 1.0 - 10.0 * (1.0 - 1.0 / (1.0 + u0 / 10.0)) / (zb * zb)
    gh4 = g * h ** 4
    b = math.sqrt(2.0) * (1.0 + math.sqrt(1.0 - r_bar * phi0 / area)) / r_bar
    limit = 0.9 * b * r_bar * r_bar * (b - 2.0 * phi0 / area)
    gh4 = min(gh4, limit)
    p = gh4 * area / (r_bar * r_bar)
    a = (p + b * (2.0 * phi0 - b * area)) / (b * area * (2.0 - b * r_bar) - phi0)
    eps = (a - b) / b
    if abs(eps) < _TINY:
        eps = math.copysign(_TINY, eps)
        a = b * (1.0 + eps)
    big_b = (b * b * area * (1.0 + eps) - p - phi0 * b * (2.0 + eps)) / eps
    big_a = ((big_b / b + phi0 - b * area) * (1.0 + eps)) / eps
    return XPP(phi0, big_a, big_b, a, b, eps, area, rr)


def _family_emission_above(z: int, family: str, edge: float, e0_kev: float) -> float:
    """Fraction of the family's emission (main shell radiative rates) with line energy >= edge."""
    shell, lines = _FAMILY_LINES[family]
    if xrl.EdgeEnergy(int(z), shell) >= e0_kev:
        return 0.0
    tot = above = 0.0
    for ln in lines:
        try:
            rate = xrl.RadRate(int(z), ln)
            e = xrl.LineEnergy(int(z), ln)
        except ValueError:
            continue
        tot += rate
        if e >= edge:
            above += rate
    return above / tot if tot > 0 else 0.0


def _primary_family(zb: int, edge: float) -> str | None:
    """EPQ Fluorescence.primaryExcitingLine: the highest family (L before K) with a line above the edge."""
    best = None
    for fam in ("K", "L", "M"):
        try:
            if xrl.LineEnergy(int(zb), MAIN_LINE[fam]) > edge:
                best = fam
        except ValueError:
            continue
    return best


def fluorescence(comp: dict[int, float], z: int, family: str, e0_kev: float, toa_deg: float) -> float:
    """Characteristic fluorescence factor 1 + sum I_f / I_p for line family `family` of `z` (Reed 1993)."""
    comp = _norm(comp)
    edge_a = edge_kev(z, family)
    sin_t = math.sin(math.radians(toa_deg))
    total = 0.0
    for zb, cb in comp.items():
        fam_b = _primary_family(zb, edge_a)
        if fam_b is None:
            continue
        try:
            e_b = line_kev(zb, fam_b)
            edge_b = edge_kev(zb, fam_b)
        except ValueError:
            continue
        if edge_b >= e0_kev or e_b >= edge_a + _FLUOR_DELTA_KEV[family]:
            continue
        w = _family_emission_above(zb, fam_b, edge_a, e0_kev)
        if w <= 0:
            continue
        mu_b_a = _mu_el(z, round(e_b, 6))  # primary radiation absorbed by the pure fluoresced element
        mu_b = mac(comp, e_b)
        jump = xrl.JumpFactor(int(z), SHELL[family])
        ion_frac = (jump - 1.0) / jump if jump >= 1.0 else 0.0
        omega_b = xrl.FluorYield(int(zb), SHELL[fam_b])
        u = mac(comp, line_kev(z, family)) / (sin_t * mu_b)
        lenard = 4.5e5 / (e0_kev ** 1.65 - edge_a ** 1.65)
        v = lenard / mu_b
        ua, ub = e0_kev / edge_a, e0_kev / edge_b
        depth = (ub * math.log(ub) - ub + 1.0) / (ua * math.log(ua) - ua + 1.0)
        ff = _FAMILY_FACTOR.get((family, fam_b), 0.0)
        total += w * ff * 0.5 * cb * (mu_b_a / mu_b) * ion_frac * omega_b * \
            (xrl.AtomicWeight(int(z)) / xrl.AtomicWeight(int(zb))) * depth * \
            (math.log(1.0 + u) / u + math.log(1.0 + v) / v)
    return 1.0 + total


@dataclass(frozen=True)
class ZAF:
    """Emitted intensity per unit mass fraction, in the common XPP unit, and its parts."""
    generated: float  # F (phi(rho z) area)
    emitted: float  # with absorption
    f_chi: float  # emitted / generated
    fluor: float  # 1 + characteristic fluorescence
    r: float  # backscatter factor
    chi: float  # mu/rho csc(take-off), cm^2/g

    @property
    def intensity(self) -> float:
        return self.emitted * self.fluor


def zaf(comp: dict[int, float], z: int, family: str, e0_kev: float, toa_deg: float) -> ZAF:
    comp = _norm(comp)
    p = xpp(comp, z, family, e0_kev)
    chi = mac(comp, line_kev(z, family)) / math.sin(math.radians(toa_deg))
    em = p.emitted(chi)
    return ZAF(p.area, em, em / p.area, fluorescence(comp, z, family, e0_kev, toa_deg), p.r, chi)


def pure_intensity(z: int, family: str, e0_kev: float, toa_deg: float) -> float:
    """Emitted intensity of a line family of the pure element per incident electron, up to the constants of the
    line (fluorescence yield, line weight, detector efficiency): ionisation cross section at E0 x phi(rho z) area x
    f(chi), that is R x (1/S) x f(chi) of Pouchou & Pichoir (1991): the ionisations an electron makes while it slows
    down from E0 to the edge, less the backscatter loss, times the fraction of the photons that leaves the sample.
    Unlike the other results of this module it is not a ratio at one beam energy: only its ratio between two beam
    energies, for the same line and take-off angle, has a meaning (how a pure-element reference moves with the beam
    energy; `standards.converted`)."""
    return _q_family(z, family, e0_kev) * zaf({z: 1.0}, z, family, e0_kev, toa_deg).intensity


def k_ratio(unk: dict[int, float], std: dict[int, float], z: int, family: str, e0_kev: float,
            toa_deg: float) -> float:
    """k = I_unk / I_std for the same line, beam and geometry; compositions as mass fractions (not normalised:
    the mass fraction of `z` in each multiplies its normalised-matrix ZAF)."""
    cu, cs = unk.get(z, 0.0), std.get(z, 0.0)
    if cs <= 0:
        raise ValueError(f"standard holds no Z={z}")
    return (cu * zaf(unk, z, family, e0_kev, toa_deg).intensity) / (cs * zaf(std, z, family, e0_kev, toa_deg).intensity)
