"""Element identification helpers: which lines could explain a peak, which marked lines overlap, and where escape
and sum peaks of the marked lines fall. Every energy comes from xraylib through `core.lines` (see `lines.SOURCE`);
nothing here is a typed-in number except the display conventions named below. The size of an escape peak is
calculated (`escape_fraction`, silicon data from xraylib); the size of a sum peak is not: it depends on the pulse
processor, which the file does not describe.

Overlap criterion: two lines closer than the detector FWHM at their energy are not resolved (the FWHM comes from
`core.spectrum.fwhm_ev`, i.e. the file's own detector resolution and the cited Fiori & Newbury model).

Escape peaks: a photon above the Si K edge can lose a Si Kα photon from the detector, appearing at E - E(Si Kα).
EDAX detectors are silicon drift detectors; the file does not record the detector material, so the silicon
assumption is stated wherever escape peaks are shown (`ESCAPE_NOTE`).
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from functools import lru_cache
from itertools import combinations_with_replacement

import numpy as np
import xraylib as xrl

from . import lines as xlines

DETECTOR_Z = 14  # silicon (assumed; see ESCAPE_NOTE)
ESCAPE_NOTE = ("escape peaks assume a silicon detector (EDAX SDDs are silicon; the file does not record the detector "
               "material): E - E(Si Kα)")
SUM_NOTE = "sum (pile-up) peaks: E1 + E2 of two alpha lines of the marked elements"
ESCAPE_SOURCE = ("escape peak size: photon absorbed at normal incidence in thick silicon, Si Kα emitted in every "
                 "direction and lost through the entrance face (closed form in core.identify.escape_fraction); "
                 "silicon data from " + xlines.SOURCE)


@lru_cache(maxsize=4096)
def escape_fraction(energy_kev: float) -> float:
    """Share of the photons of one energy stopped in a silicon detector that are recorded in the escape peak at
    E - E(Si Kα) and not in the peak itself. 0 at and below the silicon K edge.

    A photon entering at normal incidence is absorbed at mass depth t with probability mu_E exp(-mu_E t) dt. A share
    (1 - 1/r) of the absorptions empties the K shell (r: K jump ratio), which then emits a Si Kα photon with
    probability omega_K p_Kα, in any direction; at the angle theta to the outward normal it leaves through the
    entrance face with probability exp(-mu_K t / cos theta). Integrated over the depth and over the outward half of
    the directions:

        k(E) = omega_K p_Kα (1 - 1/r) / 2 * [1 - (mu_K / mu_E) ln(1 + mu_E / mu_K)]

    with mu_E and mu_K the mass attenuation coefficients of silicon at E and at Si Kα.

    Literature (both read; the code rests on the derivation above and agrees with them):
    - R. L. Myklebust, C. E. Fiori, K. F. J. Heinrich, FRAME C, NBS Technical Note 1106 (1979),
      doi:10.6028/NBS.TN.1106, Eq. 15-16, "that due to Reed and Ware": epsilon = 1/2 {1 - [mu(Si,Si) /
      mu(Si,E)] ln[1 + mu(Si,E) / mu(Si,Si)]}, the bracket above with its factor 1/2, and the ratio of the
      escape peak to its parent, 0.038 epsilon / (1 - 0.038 epsilon).
    - G. I. Johansson, X-Ray Spectrom. 11 (1982) 194, doi:10.1002/xrs.1300110412, Eq. 1 and the line under
      it: the same epsilon, and eta = omega_K (r - 1)/r epsilon, the counts of the escape peak over escape
      plus full-energy peak: the share returned here. Its Table 2 (4 to 10 keV) gives eta calculated (with
      its uncertainty, 10 to 13 %) and measured on single-element foils: this function is within 5 % of the
      first and 6 % of the second (`tests/test_identify.py`).
    Both cite S. J. B. Reed and N. G. Ware, J. Phys. E: Sci. Instrum. 5 (1972) 582,
    doi:10.1088/0022-3735/5/6/029; that paper itself was not read (its expression is known here through the
    two above). Differences with the printed forms: p_Kα is kept here (Johansson counts the escape of Si Kβ
    with that of Kα: 3 % more); the coefficients are xraylib's total attenuation coefficients (photoelectric
    ones in Johansson: under 2 % on the share from 4 to 10 keV); omega_K (r - 1)/r is 0.0455 with xraylib's
    values (0.038 in TN 1106, 0.0442 in Johansson); the ratio to the parent peak, eta / (1 - eta), is under
    2 % above the share.
    Left out: losses through the back and the sides of the crystal, a dead layer, oblique
    incidence, the Si Kβ escape (p_Kβ, a few percent of this one, at another energy).
    Checked against a Monte Carlo of the same geometry and against the escape peaks measured on standards (K alpha
    lines from Ca to Cu): they agree within the counting noise of the measured peaks."""
    si_ka = xlines.line_by_label(DETECTOR_Z, "Kα")
    if not energy_kev > si_ka.edge_kev:
        return 0.0
    mu_e = float(xrl.CS_Total(DETECTOR_Z, float(energy_kev)))
    mu_k = float(xrl.CS_Total(DETECTOR_Z, si_ka.energy_kev))
    r = float(xrl.JumpFactor(DETECTOR_Z, xrl.K_SHELL))
    emitted = float(xrl.FluorYield(DETECTOR_Z, xrl.K_SHELL)) * float(xrl.RadRate(DETECTOR_Z, xrl.KA_LINE))
    return emitted * (1 - 1 / r) / 2 * (1 - mu_k / mu_e * math.log(1 + mu_e / mu_k))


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

    @property
    def key(self) -> str:
        """Name of the artefact that does not depend on the beam energy ('escape|26:Kα', 'sum|8:Kα+14:Kα'): what
        a label put on it is kept by (`artefact_of` reads it back)."""
        return self.kind + "|" + "+".join(f"{ln.z}:{ln.label}" for ln in self.parents)


def artefact_of(key: str, beam_kev: float) -> Artefact | None:
    """The escape or sum peak named by an `Artefact.key`; None when a parent line is not excited at this beam
    energy, cannot escape (at or below the Si K edge) or the key is not one."""
    kind, _, rest = key.partition("|")
    parents = []
    for part in rest.split("+"):
        z, _, label = part.partition(":")
        ln = xlines.line_by_label(int(z), label) if z.isdigit() else None
        if ln is None or not ln.edge_kev < beam_kev:
            return None
        parents.append(ln)
    si_ka = xlines.line_by_label(DETECTOR_Z, "Kα")
    if kind == "escape" and len(parents) == 1 and parents[0].energy_kev > si_ka.edge_kev:
        return Artefact("escape", parents[0].energy_kev - si_ka.energy_kev, tuple(parents), ESCAPE_NOTE)
    if kind == "sum" and len(parents) == 2:
        return Artefact("sum", parents[0].energy_kev + parents[1].energy_kev, tuple(parents), SUM_NOTE)
    return None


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


# Which sum peaks get a marker on a spectrum (choices of the display, not properties of the detector). n marked
# elements have about n (n + 1) / 2 pairs of alpha lines under the beam energy: some 190 markers for nineteen
# elements, nearly all at places where no sum peak can stand. A sum peak holds k tau N_a N_b / T counts
# (`core.autoid._pair_time_ns`; k = 2 for two different lines) with one pulse-pair time tau for every pair of a
# spectrum: its size goes as the product of its two lines, and the largest is that of the strongest lines.
SUM_LINE_SIGMA = 3.0  # a line counts when its peak stands this many sigma above the local continuum
SUM_SHOWN_SHARE = 0.01  # a pair is drawn when its product reaches this share of the largest product
SUM_SHOWN_MAX = 12  # ... the largest first, at most this many
SUM_SHOWN_NOTE = (f"Sum (pile-up) peaks: E1 + E2 of two alpha lines of the marked elements. Drawn: the pairs whose "
                  f"two peaks stand out of the spectrum shown, down to {100 * SUM_SHOWN_SHARE:g} % of the largest "
                  f"product of two peaks (the size of a sum peak goes as that product), one per place, "
                  f"{SUM_SHOWN_MAX} at most. Any other pair: right-click the spectrum > Label a peak here")


def line_strengths(spec, lines) -> list[float]:
    """Rough counts of the peak at each line. Place: the highest channel of the spectrum within half a detector
    width of the line; a K line below `fitnet.LOW_LINE_KEV` is looked for over the range the peak fit searches it
    in as well (`fitnet._ANCHOR_BOUNDS_KEV`: the C K peak of a real map stood 20 eV under its tabulated energy).
    Size: the top-hat filtered spectrum there (`fitnet.top_hat`: height above the local continuum, counts per
    channel) times the detector width in channels.
    0 when the highest channel is at the edge of the window (the spectrum rises towards a neighbouring peak, there
    is none here: on the same map Ti Lα, 73 eV under O Kα, otherwise read as strong as oxygen), when the filtered
    height is under SUM_LINE_SIGMA of its counting noise, or when the line is off the axis. The place is not read
    off the filtered spectrum: under C K, on the low-energy shelf of the detector, its highest point lay beyond the
    search range. The window holds a channel on each side of the nearest one at least (channels wider than a
    third of the detector width left two channels in it, and no line counted). Lines within half a width of
    each other are not separated (each gets the whole peak) and the
    filter does not return the exact height: a ranking of what is strong, within a factor of about two, not a
    measurement."""
    from . import fitnet
    from .spectrum import fwhm_ev
    y = np.asarray(spec.counts, dtype=np.float64)
    h = fitnet.top_hat(spec)
    yf = np.convolve(y, h, mode="same")
    sd = np.sqrt(np.convolve(np.maximum(y, 0), h ** 2, mode="same"))
    e = np.asarray(spec.energy_kev, dtype=np.float64)
    out = []
    for ln in lines:
        w_kev = fwhm_ev(spec, max(ln.energy_kev, 0.1)) / 1000
        reach = max(w_kev / 2, 1.5 * spec.ev_per_channel / 1000)
        lo, hi = -reach, reach
        if ln.family == "K" and ln.energy_kev < fitnet.LOW_LINE_KEV:
            lo, hi = min(lo, fitnet._ANCHOR_BOUNDS_KEV[0]), max(hi, fitnet._ANCHOR_BOUNDS_KEV[1])
        k = np.flatnonzero((e - ln.energy_kev >= lo) & (e - ln.energy_kev <= hi))
        at = int(np.argmax(y[k])) if k.size >= 3 else -1
        top = int(k[at]) if at >= 0 else -1
        seen = 0 < at < k.size - 1 and yf[top] > 0 and yf[top] >= SUM_LINE_SIGMA * sd[top]
        out.append(float(yf[top] * 1000 * w_kev / spec.ev_per_channel) if seen else 0.0)
    return out


def sum_peaks_shown(spectra, zs, beam_kev: float, emin_kev: float = 0.0,
                    emax_kev: float | None = None) -> list[Artefact]:
    """The sum peaks of `sum_peaks` that get a marker on these spectra, largest first. Kept: both lines stand out
    of one of the spectra (`line_strengths`) and their product, twice for two different peaks, reaches
    SUM_SHOWN_SHARE of the largest product of that spectrum (two lines within half a detector width of each
    other are read off one peak: their pair is that peak with itself, once. Counted twice, "Al Kα + Br Lα"
    took the place of "Al Kα ×2" as soon as bromine was marked beside aluminium); one per place (within half a detector width, the
    largest); SUM_SHOWN_MAX at most. Without a spectrum nothing ranks them: every pair.
    The others are not lost: any pair is labelled by hand where it falls (`artefact_of`, right-click > Label a
    peak here), and Auto ID reads the residual at every pair of found lines whatever is drawn."""
    from .spectrum import fwhm_ev
    pairs = sum_peaks(zs, beam_kev, emin_kev, emax_kev)
    spectra = [sp for sp in spectra if sp is not None]
    if not spectra or not pairs:
        return pairs
    lines = sorted({ln for a in pairs for ln in a.parents}, key=lambda ln: (ln.z, ln.label))
    score: dict[str, float] = {}
    for sp in spectra:
        strength = dict(zip(lines, line_strengths(sp, lines)))

        def one_peak(a, b, sp=sp):
            return a == b or abs(a.energy_kev - b.energy_kev) <= fwhm_ev(sp, max(a.energy_kev, 0.1)) / 2000

        prod = [(1 if one_peak(*a.parents) else 2) * strength[a.parents[0]] * strength[a.parents[1]]
                for a in pairs]
        top = max(prod)
        if top > 0:
            for a, p in zip(pairs, prod):
                score[a.key] = max(score.get(a.key, 0.0), p / top)
    out: list[Artefact] = []
    for a in sorted((a for a in pairs if score.get(a.key, 0.0) >= SUM_SHOWN_SHARE), key=lambda a: -score[a.key]):
        half = fwhm_ev(spectra[0], max(a.energy_kev, 0.1)) / 2000
        if all(abs(a.energy_kev - b.energy_kev) > half for b in out):
            out.append(a)
        if len(out) == SUM_SHOWN_MAX:
            break
    return out
