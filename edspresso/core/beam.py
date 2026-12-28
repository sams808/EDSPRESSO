"""Beam energy check: which line families of the marked elements a beam energy excites, and how well.

Overvoltage U = E0 / E_edge, E_edge the absorption edge of the shell a family needs. U < 1: the family is not
excited. The default line choice of the app (`core.lines.main_line`) prefers the first family K, L, M with
U >= `lines.MIN_OVERVOLTAGE` (a choice of the app, not a physical constant); a family used below it gives a weak
peak on a high continuum. For each family the table also gives the beam energy at which U reaches that value.
Edges and line energies: xraylib (`core.lines.SOURCE`).
"""

from __future__ import annotations

from dataclasses import dataclass

from ..io.elements import symbol
from . import lines as xlines

USED, EXCITED, WEAK, NOT_EXCITED = "used", "excited", "weak", "not excited"


@dataclass(frozen=True)
class FamilyCheck:
    z: int
    family: str  # K / L / M
    label: str  # its alpha line, "Kα"
    energy_kev: float
    edge_kev: float
    overvoltage: float  # E0 / edge
    kv_for_min: float  # beam energy at which the overvoltage is lines.MIN_OVERVOLTAGE
    used: bool  # the family the element is quantified on at this beam energy
    status: str  # NOT_EXCITED (U < 1), WEAK (1 <= U < MIN_OVERVOLTAGE), EXCITED

    @property
    def name(self) -> str:
        return f"{symbol(self.z)} {self.label}"

    @property
    def words(self) -> str:
        u = xlines.MIN_OVERVOLTAGE
        if self.status == NOT_EXCITED:
            return f"not excited (edge above the beam energy; needs {self.kv_for_min:.1f} kV for U = {u:g})"
        if self.status == WEAK:
            return (f"{'used, ' if self.used else ''}weak: U below {u:g} ({self.kv_for_min:.1f} kV would give "
                    f"U = {u:g})")
        return "used for this element" if self.used else "excited"


def check(zs, beam_kev: float) -> list[FamilyCheck]:
    """One row per line family (its alpha line) of each element, in the order given, K then L then M."""
    out = []
    for z in zs:
        main = xlines.main_line(int(z), beam_kev)
        for fam in ("K", "L", "M"):
            ln = next((x for x in xlines.element_lines(int(z)) if x.family == fam and x.rank == 1), None)
            if ln is None:
                continue
            u = beam_kev / ln.edge_kev
            status = NOT_EXCITED if u < 1 else WEAK if u < xlines.MIN_OVERVOLTAGE else EXCITED
            out.append(FamilyCheck(int(z), fam, ln.label, ln.energy_kev, ln.edge_kev, u,
                                   xlines.MIN_OVERVOLTAGE * ln.edge_kev,
                                   main is not None and main.family == fam, status))
    return out


def summary(rows: list[FamilyCheck], beam_kev: float) -> list[str]:
    """What the table says, in sentences: the elements with no family excited, and those quantified on a weak one."""
    out = []
    by_z: dict[int, list[FamilyCheck]] = {}
    for r in rows:
        by_z.setdefault(r.z, []).append(r)
    none = [symbol(z) for z, rs in by_z.items() if all(r.status == NOT_EXCITED for r in rs)]
    weak = [r for r in rows if r.used and r.status == WEAK]
    if none:
        out.append(f"No line excited at {beam_kev:g} kV: {', '.join(none)}.")
    for r in weak:
        out.append(f"{r.name} is used with U = {r.overvoltage:.2f}: a weak peak; {r.kv_for_min:.1f} kV would give "
                   f"U = {xlines.MIN_OVERVOLTAGE:g}.")
    if rows and not none and not weak:
        out.append(f"Every element has a line with U of {xlines.MIN_OVERVOLTAGE:g} or more at {beam_kev:g} kV.")
    return out
