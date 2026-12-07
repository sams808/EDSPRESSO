"""Element identification helpers: which lines could explain a peak, which marked lines overlap, and where escape
and sum peaks of the marked lines fall. Every energy comes from xraylib through `core.lines` (see `lines.SOURCE`);
nothing here is a typed-in number except the display conventions named below.

Overlap criterion: two lines closer than the detector FWHM at their energy are not resolved (the FWHM comes from
`core.spectrum.fwhm_ev`, i.e. the file's own detector resolution and the cited Fiori & Newbury model).

Escape peaks: a photon above the Si K edge can lose a Si Kα photon from the detector, appearing at E - E(Si Kα).
EDAX detectors are silicon drift detectors; the file does not record the detector material, so the silicon
assumption is stated wherever escape peaks are shown (`ESCAPE_NOTE`).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from itertools import combinations_with_replacement

from . import lines as xlines

DETECTOR_Z = 14  # silicon (assumed; see ESCAPE_NOTE)
ESCAPE_NOTE = ("escape peaks assume a silicon detector (EDAX SDDs are silicon; the file does not record the detector "
               "material): E - E(Si Kα)")
SUM_NOTE = "sum (pile-up) peaks: E1 + E2 of two alpha lines of the marked elements"


@dataclass(frozen=True)
class Candidate:
    line: xlines.Line
    delta_kev: float  # line energy - clicked energy
    marked: bool  # element already marked
    companions: tuple[xlines.Line, ...] = ()  # the element's other excited lines in range (what else to look for)

    @property
    def z(self) -> int:
        return self.line.z


def candidates(energy_kev: float, beam_kev: float, tol_kev: float, marked: set[int] | frozenset = frozenset(),
               emin_kev: float = 0.0, emax_kev: float | None = None, limit: int = 8) -> list[Candidate]:
    """Elements with an excited line within +-tol of a peak, best first: one entry per element (its closest line).

    Order: alpha lines before weaker lines, then distance; marked elements first among equals. The order is a reading
    aid only: it is not a probability.
    """
    emax_kev = beam_kev if emax_kev is None else emax_kev
    best: dict[int, tuple[xlines.Line, float]] = {}
    for ln, d in xlines.nearest_lines(energy_kev, beam_kev, tol_kev, limit=10_000):
        if ln.z not in best or (ln.rank, abs(d)) < (best[ln.z][0].rank, abs(best[ln.z][1])):
            best[ln.z] = (ln, d)
    out = []
    for z, (ln, d) in best.items():
        comp = tuple(c for c in xlines.excited_lines(z, beam_kev, emin_kev, emax_kev)
                     if c.label != ln.label and c.rank <= 2)
        out.append(Candidate(ln, d, z in marked, comp))
    out.sort(key=lambda c: (c.line.rank > 1, not c.marked, abs(c.delta_kev)))
    return out[:limit]


@dataclass(frozen=True)
class Overlap:
    a: xlines.Line
    b: xlines.Line
    separation_ev: float
    fwhm_ev: float  # detector FWHM at the mean energy


def overlaps(zs, beam_kev: float, fwhm_at, emin_kev: float = 0.0, emax_kev: float | None = None,
             max_rank: int = 2) -> list[Overlap]:
    """Pairs of lines of DIFFERENT marked elements closer than the detector FWHM (not resolved).

    fwhm_at: callable energy_kev -> FWHM in eV (e.g. `lambda e: fwhm_ev(spectrum, e)`).
    """
    emax_kev = beam_kev if emax_kev is None else emax_kev
    pool = [ln for z in sorted(set(zs)) for ln in xlines.excited_lines(z, beam_kev, emin_kev, emax_kev)
            if ln.rank <= max_rank]
    out = []
    for i, a in enumerate(pool):
        for b in pool[i + 1:]:
            if a.z == b.z:
                continue
            sep = abs(a.energy_kev - b.energy_kev) * 1000.0
            w = fwhm_at(0.5 * (a.energy_kev + b.energy_kev))
            if sep < w:
                out.append(Overlap(a, b, sep, w))
    out.sort(key=lambda o: o.separation_ev)
    return out


@dataclass(frozen=True)
class Artefact:
    kind: str  # "escape" | "sum"
    energy_kev: float
    parents: tuple[xlines.Line, ...]
    note: str = field(default="")

    @property
    def label(self) -> str:
        if self.kind == "escape":
            return f"{self.parents[0].name} esc"
        a, b = self.parents
        return f"{a.name} ×2" if a == b else f"{a.name} + {b.name}"


def escape_peaks(zs, beam_kev: float, emin_kev: float = 0.0, emax_kev: float | None = None) -> list[Artefact]:
    """Si escape peaks of the alpha and beta lines of the marked elements that lie above the Si K edge."""
    si_ka = xlines.line_by_label(DETECTOR_Z, "Kα")
    si_edge = si_ka.edge_kev
    emax_kev = beam_kev if emax_kev is None else emax_kev
    out = []
    for z in sorted(set(zs)):
        for ln in xlines.excited_lines(z, beam_kev):
            if ln.rank <= 2 and ln.energy_kev > si_edge:
                e = ln.energy_kev - si_ka.energy_kev
                if emin_kev <= e <= emax_kev:
                    out.append(Artefact("escape", e, (ln,), ESCAPE_NOTE))
    return out


def sum_peaks(zs, beam_kev: float, emin_kev: float = 0.0, emax_kev: float | None = None) -> list[Artefact]:
    """Sum peaks of pairs of alpha lines of the marked elements (each line with itself and with the others)."""
    emax_kev = beam_kev if emax_kev is None else emax_kev
    alphas = [ln for z in sorted(set(zs)) for ln in xlines.excited_lines(z, beam_kev) if ln.rank == 1]
    out = []
    for a, b in combinations_with_replacement(alphas, 2):
        e = a.energy_kev + b.energy_kev
        if emin_kev <= e <= emax_kev:
            out.append(Artefact("sum", e, (a, b), SUM_NOTE))
    return out
