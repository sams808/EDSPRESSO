"""X-ray line energies, absorption edges and atomic weights from xraylib (cited, version recorded).

Source: xraylib (T. Schoonjans et al., Spectrochim. Acta B 66 (2011) 776-784; A. Brunetti et al.,
Spectrochim. Acta B 59 (2004) 1725-1731). Nothing in this module is typed in by hand: every number
comes from the library at run time, and `SOURCE` records which version produced it.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache

import xraylib as xrl

from ..io.elements import symbol

SOURCE = (f"xraylib {xrl.__version__} (Schoonjans et al., Spectrochim. Acta B 66 (2011) 776-784; "
          f"Brunetti et al., Spectrochim. Acta B 59 (2004) 1725-1731)")

# (label, xraylib line constant, shell that must be ionised, family, marker rank)
# Marker rank only sets the drawn marker height (1 = tallest); it is a display convention, not an intensity.
_LINES = [
    ("Kα", xrl.KA1_LINE, xrl.K_SHELL, "K", 1),
    ("Kβ", xrl.KB1_LINE, xrl.K_SHELL, "K", 2),
    ("Lα", xrl.LA1_LINE, xrl.L3_SHELL, "L", 1),
    ("Lβ1", xrl.LB1_LINE, xrl.L2_SHELL, "L", 2),
    ("Lβ2", xrl.LB2_LINE, xrl.L3_SHELL, "L", 2),
    ("Lγ1", xrl.LG1_LINE, xrl.L2_SHELL, "L", 3),
    ("Ll", xrl.LL_LINE, xrl.L3_SHELL, "L", 3),
    ("Mα", xrl.MA1_LINE, xrl.M5_SHELL, "M", 1),
    ("Mβ", xrl.MB_LINE, xrl.M4_SHELL, "M", 2),
    ("Mγ", xrl.MG_LINE, xrl.M3_SHELL, "M", 3),
]

# EDS-relevant elements: Be..Pu (H, He, Li have no K line in xraylib / no EDS line)
Z_MIN, Z_MAX = 4, 94


@dataclass(frozen=True)
class Line:
    z: int
    label: str  # "Kα", "Lβ1", ...
    family: str  # K / L / M
    energy_kev: float
    edge_kev: float  # absorption edge of the shell that must be ionised
    rank: int

    @property
    def name(self) -> str:
        return f"{symbol(self.z)} {self.label}"


@lru_cache(maxsize=None)
def element_lines(z: int) -> tuple[Line, ...]:
    """All tabulated lines of an element (no excitation filter)."""
    out = []
    for label, line, shell, fam, rank in _LINES:
        try:
            e = xrl.LineEnergy(z, line)
            edge = xrl.EdgeEnergy(z, shell)
        except ValueError:
            continue
        if e > 0:
            out.append(Line(z, label, fam, float(e), float(edge), rank))
    return tuple(out)


def excited_lines(z: int, beam_kev: float, emin_kev: float = 0.0, emax_kev: float = float("inf")) -> list[Line]:
    """Lines whose shell edge lies below the beam energy and whose energy is inside [emin, emax]."""
    return [ln for ln in element_lines(z) if ln.edge_kev < beam_kev and emin_kev <= ln.energy_kev <= emax_kev]


@lru_cache(maxsize=None)
def _all_lines() -> tuple[Line, ...]:
    return tuple(ln for z in range(Z_MIN, Z_MAX + 1) for ln in element_lines(z))


def nearest_lines(energy_kev: float, beam_kev: float, tol_kev: float, limit: int = 6) -> list[tuple[Line, float]]:
    """Excitable lines within +-tol of an energy, sorted by distance: [(line, delta_keV)]."""
    hits = [(ln, ln.energy_kev - energy_kev) for ln in _all_lines()
            if ln.edge_kev < beam_kev and abs(ln.energy_kev - energy_kev) <= tol_kev]
    hits.sort(key=lambda t: (abs(t[1]), t[0].rank))
    return hits[:limit]


# Default line choice only (user-adjustable, not a physical constant): prefer a family whose
# overvoltage E0 / E_edge is at least this value.
MIN_OVERVOLTAGE = 2.0


def main_line(z: int, beam_kev: float, emin_kev: float = 0.0, family: str | None = None,
              min_overvoltage: float = MIN_OVERVOLTAGE) -> Line | None:
    """Default analytical line of an element.

    family given (e.g. EDAX's shell for this element): the alpha line of that family.
    Otherwise: alpha line of the first family K, L, M with overvoltage >= min_overvoltage and
    energy >= emin; failing that, the alpha line with the highest overvoltage.
    """
    alphas = [ln for ln in excited_lines(z, beam_kev, emin_kev) if ln.rank == 1]
    if family is not None:
        return next((ln for ln in alphas if ln.family == family), None)
    for fam in ("K", "L", "M"):
        for ln in alphas:
            if ln.family == fam and beam_kev / ln.edge_kev >= min_overvoltage:
                return ln
    return max(alphas, key=lambda ln: beam_kev / ln.edge_kev, default=None)


def line_by_label(z: int, label: str) -> Line | None:
    return next((ln for ln in element_lines(z) if ln.label == label), None)


@lru_cache(maxsize=None)
def atomic_weight(z: int) -> float:
    """Atomic weight (g/mol) from xraylib; see SOURCE."""
    return float(xrl.AtomicWeight(z))


def compound_molar_mass(formula: str) -> float:
    """Mass (g/mol) of one formula unit such as "B2O3" (xraylib's compound parser, its atomic weights)."""
    return float(xrl.CompoundParser(formula)["molarMass"])


def compound_mass_fractions(formula: str) -> dict[int, float]:
    """{Z: mass fraction} of a chemical formula such as "B2O3" (xraylib's compound parser, its atomic weights).
    ValueError when the formula cannot be read."""
    c = xrl.CompoundParser(formula)
    return {int(z): float(w) for z, w in zip(c["Elements"], c["massFractions"])}


def has_lines(z: int) -> bool:
    return Z_MIN <= z <= Z_MAX and bool(element_lines(z))
