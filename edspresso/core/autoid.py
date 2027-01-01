"""Automatic element identification: which elements explain the peaks of a spectrum.

Method (peak stripping with trial fits, on the top-hat filtered spectrum of `core.fitnet`):

1. Fit the elements found so far (none at the start) with their companion families and take the strongest peak of
   what is left. Escape and sum peaks of the elements found are not peaks to explain: a peak standing AT the place
   of one (counts of a peak of the detector width there, `_gauss_counts`, at SEEN_SIGMA or more, and not clearly
   less than the same reading at the peak's own position: a peak centred beside the place is searched) and holding
   no more than it can (an escape peak up to ESCAPE_MARGIN times its calculated size, `identify.escape_fraction`;
   a sum peak up to a small share of its weaker parent). Nor are the few-percent residuals on the flanks of a huge
   fitted peak: on the high side REL_NEIGHBOUR, on the low side (its tail) REL_NEIGHBOUR_TAIL for a line centred
   up to NEAR_FWHM detector widths above and, below a peak from fitnet.LOW_LINE_KEV up, REL_NEIGHBOUR_FAR beyond
   (`_scan`, which keeps what it sets aside and why).
2. Every element whose line nearest that peak (its alpha line when it has one near, else a beta line) lies within
   half a detector width of it is tried: its line families
   are fitted with the elements already found. A candidate counts only when its main family (the element's default
   analytical line at this beam energy) is detected, a peak at Fe Lα is not iron when Fe Kα is excited and absent,
   and when it takes the peak away (EXPLAIN_MAX), not only improves the fit somewhere else.
3. The candidate that lowers the chi-square the most is kept. When others do nearly as well, a K line is preferred
   to an L line and an L line to an M line (the simplest reading of one peak: Al Kα before Br Lα), and the choice
   is reported as a doubt.
4. A candidate is only named as possible, not kept:
   - when the peak can also be a line of an element already found, one the fit models (N Kα on Ti Ll, V Kα on
     Ti Kβ: line ratios and shapes are not known well enough to tell) or one of the weak lines it leaves out
     (`_every_line`: V Kα on Ba Lβ3), the peak is no larger than that element can give (SHARED_MAX) and no other
     line of the candidate stands as a peak of its own away from those lines;
   - when it is matched on one L line and its other strong L line, resolved and free, is not seen;
   - when its line lies below AUTO_EMIN_KEV, where L and M lines of many elements crowd (B Kα);
   - when its main line lies outside the acquired energy range (Br at 30 kV on a 10 keV axis: no Br Kα);
   - when nothing explains the peak and only its beta line is there, its alpha line falling on a line of an
     element already found (W Mβ beside Si Kα);
   - when the peak is small and sits at the silicon K line (the detector's own fluorescence).
5. Repeat until no peak is left above the threshold; then the elements whose main family ended below the threshold
   in the final fit are dropped. The peaks reported as left are those of the unexplained-peak check
   (`composition.unexplained_peaks`) on the final fit and every other peak the search had to explain and did not
   (that check starts at 0.6 keV and at four times MIN_SHARE: a peak between the two thresholds was searched,
   found no element, and was in no list; the Composition tab reads this search, `composition.left_out`). Two kinds of such residual are not peaks to count as unexplained and
   are only said in the report (`AutoId.unread`): below fitnet.LOW_LINE_KEV, where every fit leaves the shelf and
   the shifts of the light-element lines, and at a line of a found element (line ratios and shapes are not
   exact). On the standards nine spectra in ten have one or the other.
6. What the search knows beyond the list is said (`AutoId.report`): per found element its reasons to look again
   (`Identified.checks`: detected below CHECK_SIGMA; another element fitting the peak better, the kept one being
   the simpler reading; a calculated escape peak, or a sum peak the spectrum allows, under its line) and its other
   families seen; the escape peaks calculated from the found lines and the sum peaks standing in the final
   residual, each with the counts seen there (`ArtefactPeak`; a sum peak with the pulse-pair time its size would
   need, against the longest time the spectrum allows, `AutoId.pair_max_ns`); the peaks under MIN_SHARE of the
   counts, named and not searched (`SmallPeak`). A found element whose line stands where a sum peak of two other
   found lines falls may be that sum peak: the pairs it would form itself are left out of the bound its check is
   made with (a line that is not there has no sum peak, and "nothing seen" at its pairs made the bound so short
   that the element read clear and the real sum peaks read as too large).

A map or a line scan is searched as its sum spectrum first, then in parts (`map_spectra`, `line_spectra`: blocks of
pixels, stretches of the line) with everything found so far taken as known: a part only adds what the sum did not
show, a phase held by a few pixels. The spectra of a list (a spectra view, the Compare tab) are each searched from
nothing (`identify_many(..., independent=True)`): what one sample holds says nothing about the next.

Light-element K lines sit below their tabulated energy at low energy (incomplete charge collection): the search
window reaches further down for lines below 1 keV, and `fitnet` fits such a line only when a peak stands there.
Noble gases and the elements without a stable isotope except Th and U (NOT_SEARCHED) are never proposed: mark them
by hand when the sample holds them.

The thresholds are choices of this search, not physical constants: it is meant to mark what is clearly there and to
say what it is unsure of, never to replace the analyst. Line energies: xraylib (`core.lines.SOURCE`).
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from functools import lru_cache

import numpy as np
import xraylib as xrl

from ..io.elements import symbol
from ..io.model import Spectrum
from . import fitnet
from . import lines as xlines
from .composition import (ARTEFACT_MAX_SHARE, COMPANION_SIGMA, UNEXPLAINED_REL_NEIGHBOUR, UNEXPLAINED_SIGMA,
                          unexplained_peaks)
from .identify import Artefact, Candidate, candidates, escape_fraction, escape_peaks, sum_peaks
from .spectrum import fwhm_ev

PEAK_SIGMA = UNEXPLAINED_SIGMA  # a peak of the filtered residual must stand this many sigma out to be explained
MIN_SHARE = 5.0e-4  # ... and hold at least this share of the spectrum's counts (order of magnitude of its area)
NEIGHBOUR_FWHM = 3.0  # ... and not be a flank residual of a huge fitted peak within this many FWHM. Below the big
# peak (its low-energy tail: incomplete charge collection) it must exceed REL_NEIGHBOUR_TAIL of that peak
# (filtered), the fraction core.composition asks on both sides; above it, where a peak ends sharply, REL_NEIGHBOUR.
# On two standards without fluorine the high side of O K left 0.4 to 0.5 % of it at F K, and the F K of a standard
# with 3.7 wt% F is 12 % of its O K: a real F K next to O K must stay visible.
REL_NEIGHBOUR_TAIL = UNEXPLAINED_REL_NEIGHBOUR
REL_NEIGHBOUR = 0.02
# The tail fraction holds up to NEAR_FWHM widths below the big peak. Further down (to NEIGHBOUR_FWHM) a peak from
# fitnet.LOW_LINE_KEV up leaves much less: with the true elements fitted, the standards kept at most 1.6 % of it
# two widths or more below (2.8 % where a weak line of the same element sits), against 4 to 7 % below O K. With one
# fraction for the whole reach, Al Kα at 7 % of a Si Kα three widths above it (130 sigma) was read as its tail.
NEAR_FWHM = 2.0
REL_NEIGHBOUR_FAR = 0.03
# An escape peak explains a residual up to this many times its calculated size (`identify.escape_fraction`: the
# measured ones were 0.8 to 1.2 times it on standards; the residual height is a rough measure of an area).
ESCAPE_MARGIN = 2.0
SEEN_SIGMA = 3.0  # an escape peak is listed when its calculated size reaches this many sigma of a peak there
ESCAPE_CHECK_SHARE = 0.2  # an escape peak calculated at this share of a found line under it is said with the element
# A sum peak that needs more than this many times the longest pair time the spectrum allows (`_pair_max_ns`) is said
# to be something else, or not only a sum peak (a choice: on one map with five sum peaks free of any line their
# times were within a factor 2.5 of each other, and within a factor 2 on a standard with three: one time for every
# pair is an approximation, pairs of lines of higher energy need a little less).
PAIR_TIME_FACTOR = 3.0
CHECK_SIGMA = 15.0  # an element kept below this many sigma is listed as "to check" (a grade of the report, a choice)
LEVEL_CHECK = "detected at "  # start of the reason that says so (it is about one detection, see `identify_many`)
# A peak that can be a line of an element already found is held back when it is no larger than this fraction of
# that element's fitted family: 1 for a line the fit models (its ratio to the alpha line is not known well: Ti Ll),
# 0.2 for the weak lines the fit leaves out (Ba Lβ3, Lγ2,3). Choices of the search.
SHARED_MAX = {True: 1.0, False: 0.2}
EXPLAIN_MAX = 0.5  # a candidate must take at least half of the peak's filtered residual away
RESOLVED_FWHM = 1.5  # two lines of unequal height closer than this many detector widths show one maximum
ID_MIN_SIGMA = 5.0  # an element is kept when its main family is detected at this many sigma
SECOND_FAMILY_SIGMA = 3.0  # the family of the matched line, when it is not the main one, must be seen too
DOUBT_RATIO = 0.8  # candidates with this fraction of the best chi-square drop count as fitting nearly as well
EMIN_KEV = 0.15  # no peak is searched below (detector noise peak and its flank)
AUTO_EMIN_KEV = 0.25  # an element whose matched line lies below is named as possible, never kept (B K at 0.18 keV)
LOW_SEARCH_KEV = 0.04  # extra reach of the search towards higher line energies, for lines below fitnet.LOW_LINE_KEV
MAX_ELEMENTS = 30
# Parts of a map or a line scan searched after the sum spectrum (choices of the search: one fit or more per part,
# 0.1 to 0.5 s each, and enough counts in a part for a peak of a percent of them to stand PEAK_SIGMA out).
MAP_PARTS = 16
LINE_PARTS = 8
PART_MIN_COUNTS = 2.0e4
SAME_PEAK_KEV = 0.05  # peaks left in two spectra of one dataset closer than this are reported once
SMALL_SI_SHARE = 0.01  # a Si K peak below this share of the counts gets the note below (a threshold of the note)
# Goldstein et al., Scanning Electron Microscopy and X-ray Microanalysis (4th ed., Springer 2018), ch. 16: the
# silicon internal fluorescence peak of a silicon detector.
SMALL_SI_NOTE = "Si Kα is small: it can be the silicon fluorescence peak of the detector itself"
# Never proposed (a choice of the search): noble gases, and the elements without a stable isotope other than Th, U.
NOT_SEARCHED = frozenset({2, 10, 18, 36, 54, 86, 43, 61, 84, 85, 87, 88, 89, 91, 93, 94})
_FAMILY_ORDER = {"K": 0, "L": 1, "M": 2}
METHOD = ("peak stripping with trial fits on the top-hat filtered spectrum: strongest peak left first, the element "
          "whose line families lower the chi-square most and whose main family is detected "
          f"(>= {ID_MIN_SIGMA:g} sigma); peaks >= {PEAK_SIGMA:g} sigma and >= {100 * MIN_SHARE:g} % of the counts")


@dataclass
class Identified:
    z: int
    family: str  # the main family the element was detected with
    net: float
    sigma: float
    energy_kev: float  # the line matched to the peak that brought the element in
    line: str  # its name, "Cu Kα"
    where: str  # label of the spectrum it was found in
    given: bool = False  # not searched: given to the search as already known
    also: list[str] = field(default_factory=list)  # its other families seen in the final fit ("Cu L")
    checks: list[str] = field(default_factory=list)  # reasons to look at it again, in words; empty: clear
    tags: list[str] = field(default_factory=list)  # the same reasons in a word or two each ("11 σ", "or Mo")

    @property
    def tagged(self) -> str:
        """'S (or Mo)': the symbol with its short reasons."""
        return symbol(self.z) + (f" ({', '.join(self.tags)})" if self.tags else "")

    @property
    def significance(self) -> float:
        return self.net / self.sigma if self.sigma > 0 else float("nan")


@dataclass
class ArtefactPeak:
    """An escape or sum peak of found lines, with what the final fit leaves at its place."""
    kind: str  # "escape" | "sum"
    label: str  # "S Kα esc", "O Kα ×2"
    key: str  # identify.Artefact.key: the name a label on it is kept by
    energy_kev: float
    seen: float  # counts of a peak of the detector width there, in the residual of the final fit
    sigma: float  # counting noise of `seen`
    calculated: float | None  # escape peak: counts calculated from its parent line; None for a sum peak
    pair_time_ns: float | None  # sum peak: pulse-pair time its size would need (`_pair_time_ns`); None: not known
    on: str  # a line of a found element at the same place ("": none)
    where: str
    on_fitted: bool = False  # that line is one the fit models: the counts of the artefact are inside its peak
    pair_max_ns: float | None = None  # sum peak: the longest pair time the other pairs of the spectrum allow

    @property
    def free(self) -> bool:
        """No line of a found element at its place: what is seen there is the peak itself."""
        return not self.on

    def text(self) -> str:
        t = f"{self.label:<16} {self.energy_kev:6.3f} keV   "
        if self.on and self.on_fitted:  # nothing is left to see: the fit counted it with the line
            if self.calculated is not None:
                return t + f"calculated {self.calculated:.0f} counts, counted inside the fitted {self.on} peak"
            return t + f"at {self.on}: cannot be told from it"
        if self.calculated is not None:
            t += f"calculated {self.calculated:.0f} counts, "
        t += f"seen {self.seen:.0f} ± {self.sigma:.0f}"
        if self.more_than_escape:
            t += f": more than an escape peak (one is taken up to {ESCAPE_MARGIN:g} times its calculated size)"
        if self.pair_time_ns is not None and self.seen > 0:
            t += f" (needs a pair time of {time_text(self.pair_time_ns)}"
            if self.too_large:
                t += f", the spectrum allows {time_text(self.pair_max_ns)}: not a sum peak, or not only"
            t += ")"
        if self.on:
            t += f"; {self.on}, a weak line the fit does not model, falls there too"
        return t

    @property
    def more_than_escape(self) -> bool:
        """The place of an escape peak, free of the found elements' lines, where more stands than it can hold."""
        return (self.kind == "escape" and self.calculated is not None and not self.on
                and self.seen > ESCAPE_MARGIN * self.calculated + SEEN_SIGMA * self.sigma)

    @property
    def too_large(self) -> bool:
        """A sum peak whose size needs a pair time beyond what the other pairs of the spectrum allow."""
        return (self.pair_time_ns is not None and self.pair_max_ns is not None
                and self.pair_time_ns > PAIR_TIME_FACTOR * self.pair_max_ns)


def time_text(ns: float) -> str:
    return f"{ns:.0f} ns" if ns < 1000 else f"{ns / 1000:.3g} µs" if ns < 1e6 else f"{ns / 1e6:.3g} ms"


@dataclass
class SmallPeak:
    """A peak of the final residual above PEAK_SIGMA and under MIN_SHARE of the counts: named, not searched."""
    energy_kev: float
    significance: float
    share: float
    could_be: list[str]  # alpha lines of elements not found within half a detector width ("Ca Kα")
    could_be_z: list[int]
    line_of_found: str  # a weak line of a found element at the same place ("": none)
    where: str

    def text(self) -> str:
        names = list(self.could_be) + ([f"a weak line of a found element ({self.line_of_found})"]
                                       if self.line_of_found else [])
        return (f"{self.energy_kev:.2f} keV  {self.significance:.0f} sigma, {100 * self.share:.2g} % of the counts"
                + (":  " + " or ".join(names) if names else ":  no alpha line within half a detector width"))


@dataclass
class AutoId:
    found: list[Identified] = field(default_factory=list)
    doubts: list[str] = field(default_factory=list)
    possible: list[str] = field(default_factory=list)  # elements a peak could be, not kept (in words)
    possible_z: list[int] = field(default_factory=list)  # ... and their atomic numbers, one per entry of `possible`
    left: list[tuple[float, str]] = field(default_factory=list)  # (energy keV, spectrum label) nothing explains
    dropped: list[str] = field(default_factory=list)  # tried and not kept, in words
    spectra: list[str] = field(default_factory=list)  # labels of the spectra searched
    independent: bool = False  # several spectra searched each on its own (else: the first, then its parts)
    method: str = METHOD
    artefacts: list[ArtefactPeak] = field(default_factory=list)  # escape and sum peaks of the found lines
    small: list[SmallPeak] = field(default_factory=list)  # peaks under MIN_SHARE of the counts: named, not searched
    left_at: dict[float, str] = field(default_factory=dict)  # energy of a peak left -> the escape or sum peak there
    # residual searched without result and not counted as unexplained: (energy keV, the line of a found element
    # there, or "" below fitnet.LOW_LINE_KEV, spectrum label)
    unread: list[tuple[float, str, str]] = field(default_factory=list)
    pair_max_ns: float | None = None  # longest pulse-pair time the (first) spectrum allows; None: no pair to tell
    # (spectra searched each on their own: None, each sum peak carries the bound of its spectrum)
    no_live_time: bool = False  # a spectrum without a recorded live time: no pair time can be given for it

    def _hold(self, z: int, text: str):
        self.possible.append(text)
        self.possible_z.append(int(z))

    @property
    def possible_zs(self) -> list[int]:
        """Elements named as possible and not found, each once."""
        found = {f.z for f in self.found}
        return sorted({z for z in self.possible_z if z not in found})

    def not_found(self, marked) -> list[int]:
        """Of the elements given (those marked before the search), the ones the search did not find."""
        found = {f.z for f in self.found}
        return sorted({int(z) for z in marked} - found)

    def report(self, marked=()) -> str:
        """The result in plain text: what was found and on which line, what is only possible, the doubts, the
        peaks left, and how the search works. `marked`: the elements marked before the search."""
        many = len(self.spectra) > 1
        out = [f"Auto ID: {len(self.spectra)} spectr{'a' if many else 'um'} searched"
               + (" (each on its own)" if many and self.independent
                  else f" ({self.spectra[0]} first, then its parts)" if many else f" ({self.spectra[0]})"
                  if self.spectra else ""), ""]
        rows = sorted(self.found, key=lambda f: f.z)
        clear, check = self.clear, self.to_check
        if check:  # the conclusion first: what stands, what to look at again
            out += ["Clear:    " + (", ".join(symbol(f.z) for f in clear) or "none"),
                    "To check: " + ", ".join(f.tagged for f in check), ""]
        out.append("Found")
        if not rows:
            out.append("  nothing above the thresholds")
        for f in rows:
            where = f"  [{f.where}]" if many and (self.independent or f.where != self.spectra[0]) else ""
            if f.given:
                out.append(f"  {symbol(f.z):<3} taken as known")
            else:
                out.append(f"  {symbol(f.z):<3} {f.line:<8} {f.energy_kev:6.3f} keV   {f.family} net "
                           f"{f.net:.0f} ± {f.sigma:.0f} counts ({f.significance:.0f} sigma){where}")
                if f.also:
                    out.append(f"        also seen: {', '.join(f.also)}")
                if f.checks:
                    out.append(f"        to check: {'; '.join(f.checks)}")
        for title, items in (("Possible, not marked", self.possible), ("Doubts", self.doubts),
                             ("Tried and dropped", self.dropped)):
            if items:
                out += ["", title] + [f"  {t}" for t in items]
        if self.left:
            out += ["", "Peaks nothing explains"]
            for e, w in self.left:
                at = self.left_at.get(round(e, 3), "")
                out.append(f"  {e:.2f} keV" + (f"  [{w}]" if many else "") + (f"   where {at} falls" if at else ""))
        if self.unread:
            low = list(dict.fromkeys(f"{e:.2f}" for e, name, _ in self.unread if not name))
            at = list(dict.fromkeys(f"{e:.2f} keV at {name}" for e, name, _ in self.unread if name))
            out += ["", "Residual of the fit searched without result, not counted as a peak"]
            if low:
                out.append(f"  below {fitnet.LOW_LINE_KEV:g} keV (the shelf and the shifts of the light-element "
                           f"lines): {', '.join(low)} keV")
            if at:
                out.append(f"  at a line of a found element (line ratios and shapes are not exact): {', '.join(at)}")
        if self.artefacts:
            out += ["", "Escape and sum peaks of the found lines (not elements)"]
            out += [f"  {a.text()}" + (f"  [{a.where}]" if many and (self.independent or a.where != self.spectra[0])
                                       else "") for a in sorted(self.artefacts, key=lambda a: a.energy_kev)]
            out += ["  An escape peak is calculated from its parent line (silicon detector). The size of a sum peak",
                    "  cannot be: the pulse-pair time of the pulse processor is not in the file. The time each one",
                    "  would need is given (mean count rate). One setting gives about one time for every pair of",
                    "  lines, and what is seen where the other pairs fall bounds it" + self._pair_bound_text()]
        if self.small:
            out += ["", f"Small peaks, not searched (under {100 * MIN_SHARE:g} % of the counts)"]
            out += [f"  {s.text()}" + (f"  [{s.where}]" if many else "")
                    for s in sorted(self.small, key=lambda s: s.energy_kev)]
        missing = self.not_found(marked)
        if missing:
            out += ["", "Marked before the search, not found by it",
                    "  " + ", ".join(symbol(z) for z in missing),
                    "  (not found is not absent: a trace below the thresholds, or a line the search does not "
                    "mark, B Kα for one)"]
        out += ["", "Method", f"  {self.method}.", f"  Line energies: {xlines.SOURCE}.",
                "  A search to mark what is clearly there and to say what is unsure: check it against what the "
                "sample can hold."]
        return "\n".join(out)

    def _pair_bound_text(self) -> str:
        if self.pair_max_ns is not None:
            return f": at most {time_text(self.pair_max_ns)} here."
        by = {a.where: a.pair_max_ns for a in self.artefacts if a.pair_max_ns is not None}
        if by:  # spectra searched each on their own: one bound per spectrum
            return ": at most " + ", ".join(f"{time_text(t)} [{w}]" for w, t in by.items()) + "."
        if self.no_live_time:
            return " (the live time is not recorded: no time can be given)."
        return " (no pair to tell here)."

    @property
    def zs(self) -> list[int]:
        return sorted(f.z for f in self.found)

    @property
    def new(self) -> list[Identified]:
        return sorted((f for f in self.found if not f.given), key=lambda f: f.z)

    @property
    def to_check(self) -> list[Identified]:
        """Found elements with a reason to look at them again (`Identified.checks`), by atomic number."""
        return [f for f in self.new if f.checks]

    @property
    def clear(self) -> list[Identified]:
        return [f for f in self.new if not f.checks]

    def summary(self) -> str:
        new = self.new
        parts = [("found " + ", ".join(symbol(f.z) for f in new)) if new else "no new element found"]
        if self.to_check:
            parts.append("to check: " + ", ".join(f.tagged for f in self.to_check))
        if self.left:
            parts.append(f"{len(self.left)} peak{'s' if len(self.left) > 1 else ''} not explained ("
                         + ", ".join(f"{e:.2f} keV" for e, _ in self.left[:4]) + ")")
        if self.possible:
            parts.append(f"{len(self.possible)} possible, not marked")
        if self.doubts:
            parts.append(f"{len(self.doubts)} doubt{'s' if len(self.doubts) > 1 else ''}")
        return "; ".join(parts)

    def record(self) -> dict:
        return {"method": self.method, "spectra": list(self.spectra),
                "found": [{"element": symbol(f.z), "family": f.family, "net_counts": f.net, "sigma": f.sigma,
                           "matched_line": f.line, "line_kev": f.energy_kev, "spectrum": f.where, "given": f.given,
                           "also_seen": list(f.also), "to_check": list(f.checks)}
                          for f in sorted(self.found, key=lambda f: f.z)],
                "doubts": list(self.doubts), "possible_not_kept": list(self.possible), "dropped": list(self.dropped),
                "peaks_left": [{"energy_kev": e, "spectrum": w, "escape_or_sum_peak_there": self.left_at.get(
                    round(e, 3), "")} for e, w in self.left],
                "residual_not_read": [{"energy_kev": e, "line_of_found_element": name, "spectrum": w}
                                      for e, name, w in self.unread],
                "pair_time_max_ns": self.pair_max_ns,
                "escape_and_sum_peaks": [{"kind": a.kind, "peak": a.label, "energy_kev": a.energy_kev,
                                          "seen_counts": a.seen, "sigma": a.sigma,
                                          "calculated_counts": a.calculated, "pair_time_ns": a.pair_time_ns,
                                          "pair_time_max_ns": a.pair_max_ns,
                                          "under_line": a.on, "spectrum": a.where} for a in self.artefacts],
                "small_peaks_not_searched": [{"energy_kev": s.energy_kev, "significance": s.significance,
                                              "share_of_counts": s.share, "could_be": list(s.could_be),
                                              "line_of_found_element": s.line_of_found, "spectrum": s.where}
                                             for s in self.small],
                "line_energies": xlines.SOURCE}


def _beam(spec: Spectrum) -> float:
    return float(spec.hv_kv) if spec.hv_kv and spec.hv_kv > 0 else float(spec.energy_kev[-1])


def _chi2(r: fitnet.FitResult) -> float:
    m = r.fitted
    return float(np.sum((r.filtered[m] - r.model[m]) ** 2 / r.filtered_var[m]))


@dataclass
class _Residual:
    """A peak of the filtered residual of a fit, and why the search does not try to explain it ("" when it does)."""
    significance: float
    energy_kev: float
    share: float  # rough share of the spectrum's counts
    why: str = ""  # "artefact" (an escape or sum peak of the found lines), "flank" (of a huge fitted peak), "small"
    artefact: Artefact | None = None


def _line_counts(r: fitnet.FitResult, ln: xlines.Line) -> float | None:
    """Fitted counts of one line: the net of its family times the weight of the line in it. None when the family
    is not in the fit or does not hold the line."""
    f = next((x for x in r.families if (x.z, x.family) == (ln.z, ln.family) and np.isfinite(x.net)), None)
    w = next((w for label, _, w in f.lines if label == ln.label), None) if f is not None else None
    return None if w is None else max(float(f.net), 0.0) * float(w)


def _escape_counts(r: fitnet.FitResult, a: Artefact) -> float | None:
    """Calculated counts of an escape peak: the fitted counts of its parent line (what stayed in the peak) times
    k / (1 - k), k = `identify.escape_fraction`. None when the parent line is not in the fit."""
    n = _line_counts(r, a.parents[0])
    k = escape_fraction(a.parents[0].energy_kev)
    return None if n is None else n * k / (1 - k)


def _pair_time_ns(spec: Spectrum, r: fitnet.FitResult, a: Artefact, counts: float) -> float | None:
    """Pulse-pair time a sum peak of this size would need. Photons of two lines arrive at random at the rates
    N_a / T and N_b / T (T: live time); a second photon within tau of a first one is recorded as one event of their
    summed energy, so the sum peak holds A = k tau N_a N_b / T counts, k = 1 for a line with itself and 2 for two
    lines (either order). tau = A T / (k N_a N_b), for the mean count rate of the spectrum (a map whose rate varies
    piles up more than its mean rate says). None when a parent line is not in the fit or the live time is not
    recorded. Coincidence (sum) peaks: Goldstein et al., Scanning Electron Microscopy and X-ray Microanalysis
    (4th ed., Springer 2018), ch. 16."""
    na, nb = (_line_counts(r, ln) for ln in a.parents)
    t = float(spec.live_time_s) if spec.live_time_s and spec.live_time_s > 0 else None
    if not na or not nb or t is None or not counts > 0:
        return None
    return 1e9 * counts * t / ((1 if a.parents[0] == a.parents[1] else 2) * na * nb)


def _pair_max_ns(spec: Spectrum, r: fitnet.FitResult, zs, beam: float, without=()) -> float | None:
    """Longest pulse-pair time the spectrum allows. One time holds for every pair of lines, so each pair of found
    alpha lines whose sum falls free of the found elements' lines (none within 1.5 detector widths) bounds it by
    what stands there: the counts seen, or 0 when negative, plus SEEN_SIGMA sigma. The smallest bound is returned;
    None when no pair is free or no live time is recorded. Other elements' lines at a pair only loosen its bound.
    A place gives no bound where nothing can be read: on the flank of a strong fitted line, or where the residual
    is clearly negative.
    `without`: found elements whose pairs do not count (an element that may itself be a sum peak: if it is one,
    its line is not there and nothing stands at its pairs, which says nothing about the pair time)."""
    bounds = []
    e, centre = r.energy_kev, _centres(r)
    for a in sum_peaks([z for z in zs if z not in without], beam):
        w = fwhm_ev(spec, max(a.energy_kev, 0.1)) / 1000
        if any(_shared_with(spec, a.energy_kev + d, zs, beam) is not None for d in (-w, 0.0, w)):
            continue
        # On the flank of a strong fitted line (the rule of the residual scan) a peak of the size of the bound
        # would not be seen: the refined width and position of that line take up part of it (a sum peak of 1800
        # counts 2.2 widths below a line of a million read 750). Such a place gives no bound.
        k = int(np.argmin(np.abs(e - a.energy_kev)))
        if not r.fitted[k] or (r.filtered[k] - r.model[k] + SEEN_SIGMA * np.sqrt(r.filtered_var[k])
                               <= _flank_height(spec, r, centre, a.energy_kev)):
            continue
        got, sg = _gauss_counts(spec, r, a.energy_kev)
        # A place where the residual is clearly negative is a misfit of the neighbouring lines (the foot of a strong
        # peak): nothing can be read there. Taken as "no counts", one such place bounded the pair time of a
        # standard five times too short, and its real sum peak then read as too large for one.
        if np.isfinite(got) and sg > 0 and got >= -SEEN_SIGMA * sg:
            t = _pair_time_ns(spec, r, a, max(got, 0.0) + SEEN_SIGMA * sg)
            if t is not None:
                bounds.append(t)
    return min(bounds, default=None)


def _centres(r: fitnet.FitResult) -> np.ndarray:
    """Channels where the fitted model peaks: the place of a line. The rising side of a line centred further up
    is not one."""
    centre = np.zeros(len(r.energy_kev), dtype=bool)
    centre[1:-1] = (r.model[1:-1] > 0) & (r.model[1:-1] >= r.model[:-2]) & (r.model[1:-1] > r.model[2:])
    return centre


def _flank_height(spec: Spectrum, r: fitnet.FitResult, centre: np.ndarray, ek: float) -> float:
    """Height of the filtered residual up to which a peak at ek is the flank of a stronger fitted peak (the three
    fractions of step 1 of the module text)."""
    e = r.energy_kev
    w = fwhm_ev(spec, max(ek, 0.1)) / 1000
    near = (e > ek) & (e <= ek + NEAR_FWHM * w)
    far = (e > ek + NEAR_FWHM * w) & (e <= ek + NEIGHBOUR_FWHM * w)
    below = (e < ek) & (e >= ek - NEIGHBOUR_FWHM * w)
    # near: the lines CENTRED there. The highest channel of the window was, for a line centred just beyond it, the
    # rising side of that line: the fraction of a near neighbour then reached 2.4 widths
    height = max(REL_NEIGHBOUR_TAIL * float(np.max(r.model[near & centre], initial=0.0)),
                 REL_NEIGHBOUR * float(np.max(r.model[below], initial=0.0)))
    if far.any():
        kf = np.flatnonzero(far)[int(np.argmax(r.model[far]))]
        share = REL_NEIGHBOUR_FAR if e[kf] >= fitnet.LOW_LINE_KEV else REL_NEIGHBOUR_TAIL
        height = max(height, share * float(max(r.model[kf], 0.0)))
    return height


def _gauss_counts(spec: Spectrum, r: fitnet.FitResult, energy_kev: float) -> tuple[float, float]:
    """(counts, counting sigma) of a peak of the detector width at an energy, read from the filtered residual of a
    fit taken as known: least squares of the residual on the filtered Gaussian, over the channels of its centre
    (as `fitnet._support`); the energy axis and the width are those the fit refined. NaN when the place is outside
    the fitted range."""
    h = fitnet.top_hat(spec)
    sh = (r.refined.get("offset_ev", 0.0) / 1000, r.refined.get("gain_rel", 0.0))
    col = np.convolve(fitnet.reference(spec, (("", float(energy_kev), 1.0),), sh,
                                       r.refined.get("fwhm2_add_ev2", 0.0)), h, mode="same")
    top = float(np.max(col[r.fitted], initial=0.0))
    if not top > 0:
        return float("nan"), float("nan")
    m = np.where(r.fitted & (col >= 0.5 * top), col / r.filtered_var, 0.0)
    den = float(np.sum(m * col))
    g = np.convolve(m, h[::-1], mode="same") / den
    counts = np.maximum(np.asarray(spec.counts, dtype=np.float64), 0.0)
    return float(np.sum(m * (r.filtered - r.model)) / den), float(np.sqrt(np.sum(g * g * counts)))


def _scan(spec: Spectrum, r: fitnet.FitResult, zs, beam: float) -> list[_Residual]:
    """Every peak of the filtered residual of a fit above PEAK_SIGMA, with why it is set aside when it is (the
    rules of step 1 of the module text), in energy order."""
    e = r.energy_kev
    res = np.where(r.fitted, r.filtered - r.model, 0.0)
    sig = np.sqrt(r.filtered_var)
    ok = r.fitted & (e >= EMIN_KEV)
    wc = r.kernel_channels[0]
    total = float(np.sum(spec.counts))
    centre = _centres(r)
    artefacts = []
    for a in escape_peaks(zs, beam) + sum_peaks(zs, beam):
        # of the parent LINE, not of its element's main family: Ti Lα ×2 cannot hold a share of the Ti K counts.
        # A line whose family is not in the fit was not seen: no escape or sum peak of it either.
        if a.kind == "escape":
            cap = ESCAPE_MARGIN * (_escape_counts(r, a) or 0.0)
        else:
            cap = ARTEFACT_MAX_SHARE * min(_line_counts(r, ln) or 0.0 for ln in a.parents)
        if cap > 0:
            artefacts.append((a, 1.5 * fwhm_ev(spec, max(a.energy_kev, 0.1)) / 1000, cap))
    out = []
    i, n = 0, len(e)
    while i < n:
        if not ok[i] or res[i] <= PEAK_SIGMA * sig[i]:
            i += 1
            continue
        j = i
        while j + 1 < n and ok[j + 1] and res[j + 1] > PEAK_SIGMA * sig[j + 1]:
            j += 1
        k = i + int(np.argmax(res[i:j + 1]))
        i = j + 1
        ek = float(e[k])
        area = float(res[k]) * wc  # order of magnitude: a peak of area A filtered by the top-hat peaks near A / width
        peak = _Residual(float(res[k] / sig[k]), ek, area / total)
        out.append(peak)
        # An escape or sum peak: a peak standing AT its place, with no more counts than it can hold. Counts of a
        # peak of the detector width there, not the height of the filtered residual: that height times the kernel
        # width is 0.8 of the counts near 3 keV and 0.4 near 8 keV, so the caps were that much wider than written;
        # and a peak beside the place (within the 1.5 widths of the match) reads as nothing or less at the place:
        # it is not the escape or sum peak, and was set aside as one and then listed nowhere
        # ... nor is a peak that reads clearly more at its own position than at the place: it is centred beside it,
        # and the part of it read at the place can pass under the cap (a chlorine K peak 0.8 widths below a sum
        # place of a real map was set aside as that sum peak, and chlorine lost from the sum spectrum).
        hit = None
        here = _gauss_counts(spec, r, ek)[0]
        for a, _, cap in sorted((x for x in artefacts if abs(ek - x[0].energy_kev) <= x[1]),
                                key=lambda x: abs(x[0].energy_kev - ek)):
            got, sg = _gauss_counts(spec, r, a.energy_kev)
            if (np.isfinite(got) and sg > 0 and SEEN_SIGMA * sg <= got <= cap + SEEN_SIGMA * sg
                    and not here - got > SEEN_SIGMA * sg):
                hit = a
                break
        if hit is not None:
            peak.why, peak.artefact = "artefact", hit
            continue
        if res[k] <= _flank_height(spec, r, centre, ek):
            peak.why = "flank"
        elif not area > MIN_SHARE * total:
            peak.why = "small"
    return out


def _peaks(spec: Spectrum, r: fitnet.FitResult, zs, beam: float) -> list[tuple[float, float, float]]:
    """(significance, energy keV, rough share of the spectrum's counts) of the peaks left in the filtered residual
    of a fit that the search has to explain, strongest first."""
    return sorted(((p.significance, p.energy_kev, p.share) for p in _scan(spec, r, zs, beam) if not p.why),
                  reverse=True)


def _describe(spec: Spectrum, r: fitnet.FitResult, zs, beam: float, out: "AutoId", alternatives: dict,
              held_at=()):
    """What the search knows beyond its list, from the final fit `r` of the found elements `zs` (step 6 of the
    module text): fills `out.artefacts`, `out.small`, `out.left_at` and the `also` / `checks` of `out.found`, and
    completes `out.left`. `held_at`: energies of the peaks a possible element was named for."""
    where = spec.label

    def half(ek):
        return fwhm_ev(spec, max(ek, 0.1)) / 2000

    def line_of_found(ek):  # (name, the fit models it) of a found element's line at an energy
        s = _shared_with(spec, ek, zs, beam)
        return (s[0], bool(s[3])) if s is not None else ("", False)

    scan = _scan(spec, r, zs, beam)
    escapes = [(a, _escape_counts(r, a)) for a in escape_peaks(zs, beam)]
    # Every peak the search had to explain and did not is said. The check of `composition.unexplained_peaks` has
    # higher thresholds (from 0.6 keV, 0.2 % of the counts): a peak under them was searched, found no element, and
    # was in no list. A peak a possible element was named for is said there.
    # Not every such residual is a peak, though: below fitnet.LOW_LINE_KEV a fit leaves the shelf and the shifts
    # of the light-element lines, and at a line of a found element its ratio and shape are not exact. Those are
    # said as what they are (`AutoId.unread`), not as peaks nothing explains.
    for p in scan:
        w = 2 * half(p.energy_kev)
        if p.why or any(abs(p.energy_kev - e0) <= w for e0 in [*held_at, *(e0 for e0, _ in out.left)]):
            continue
        name = line_of_found(p.energy_kev)[0]
        if p.energy_kev < fitnet.LOW_LINE_KEV:
            out.unread.append((p.energy_kev, "", where))
        elif name:
            out.unread.append((p.energy_kev, name, where))
        else:
            out.left.append((p.energy_kev, where))
    out.left.sort()
    # Sum peaks. A found element whose line stands where a sum peak of two other found lines falls may be that sum
    # peak; its own pairs are then left out of the bound (see `_pair_max_ns`), for its check and, when the check
    # holds, for the spectrum.
    own: dict[int, tuple[str, float]] = {}  # found element -> (label of its matched line, fitted counts of it)
    on_sum: dict[int, list[Artefact]] = {}  # found element -> the sum peaks of the others that fall on that line
    for f in out.found:
        label = f.line.split(" ", 1)[1]
        ln = xlines.line_by_label(f.z, label)
        counts = _line_counts(r, ln) if ln is not None and not f.given else None
        if not counts:
            continue
        own[f.z] = (label, counts)
        at = [a for a in sum_peaks([z for z in zs if z != f.z], beam)
              if abs(a.energy_kev - f.energy_kev) <= half(f.energy_kev)]
        if at:
            on_sum[f.z] = at
    # The pair time each would need for all of its line, and the bound. The bound starts from the pairs of the
    # elements standing at no sum place. An element it clears (no sum peak of the others can be ESCAPE_CHECK_SHARE
    # of its line) is a real line: its pairs count from then on, and the shorter bound is tried on the rest, until
    # nothing changes. Leaving out for good every element at a sum place gave a bound tens of times too long on
    # standards where most major lines stand at one (the sum of two weak lines falls on a strong line), and
    # certified elements then read as possible sum peaks.
    needs = {z: [(a, t) for a in at if (t := _pair_time_ns(spec, r, a, own[z][1])) is not None]
             for z, at in on_sum.items()}
    doubted, bound = set(on_sum), None
    while doubted:
        bound = _pair_max_ns(spec, r, zs, beam, without=doubted)
        cleared = set() if bound is None else {z for z in doubted
                                               if all(bound < ESCAPE_CHECK_SHARE * t for _a, t in needs[z])}
        if not cleared:
            break
        doubted -= cleared
    maybe_sum: dict[int, list[tuple[Artefact, float]]] = {}
    for z in doubted:
        at = [(a, t) for a, t in needs[z] if bound is not None and bound >= ESCAPE_CHECK_SHARE * t]
        if at:
            maybe_sum[z] = at
    out.pair_max_ns = pair_max = _pair_max_ns(spec, r, zs, beam, without=set(maybe_sum))
    if not (spec.live_time_s and spec.live_time_s > 0):
        out.no_live_time = True
    listed = set()
    for a, calc in escapes:  # the escape peaks large enough to be seen
        got, sg = _gauss_counts(spec, r, a.energy_kev)
        if calc is None or not (np.isfinite(sg) and sg > 0) or calc < SEEN_SIGMA * sg:
            continue
        listed.add(a.key)
        on, on_fitted = line_of_found(a.energy_kev)
        out.artefacts.append(ArtefactPeak("escape", a.label, a.key, a.energy_kev, got, sg, calc, None, on, where,
                                          on_fitted))
    for p in scan:  # the residual peaks the search set aside as an escape or sum peak
        a = p.artefact
        if a is None or a.key in listed:
            continue
        listed.add(a.key)
        got, sg = _gauss_counts(spec, r, a.energy_kev)
        on, on_fitted = line_of_found(a.energy_kev)
        # a sum peak is listed where a peak stands at its place, away from the lines the fit holds (a residual
        # there is the misfit of that line: nothing to read)
        if not np.isfinite(got) or (a.kind == "sum" and (on_fitted or got < SEEN_SIGMA * sg)):
            continue
        out.artefacts.append(ArtefactPeak(a.kind, a.label, a.key, a.energy_kev, got, sg,
                                          _escape_counts(r, a) if a.kind == "escape" else None,
                                          _pair_time_ns(spec, r, a, got) if a.kind == "sum" else None,
                                          on, where, on_fitted, pair_max if a.kind == "sum" else None))
        # Too large for a sum peak in this spectrum, and no weak line of a found element there: a peak nothing
        # explains, counted as one (the remark on its line of the report alone was easy to miss). It was set
        # aside by the search and no element was tried for it: the analyst decides. From LOW_LINE_KEV up, as for
        # the other residual peaks (below it the residual is the shelf of the light-element lines).
        if out.artefacts[-1].too_large and not on and a.energy_kev >= fitnet.LOW_LINE_KEV and not any(
                abs(a.energy_kev - e0) <= half(a.energy_kev) for e0, _ in out.left):
            out.left.append((a.energy_kev, where))
    out.left.sort()
    every = [a for a, _ in escapes] + sum_peaks(zs, beam)
    for ek, _ in out.left:  # a peak left where an escape or sum peak falls: named, the analyst decides
        a = min((a for a in every if abs(a.energy_kev - ek) <= half(ek)), key=lambda a: abs(a.energy_kev - ek),
                default=None)
        if a is not None:
            out.left_at[round(ek, 3)] = f"{a.label} ({a.energy_kev:.3f} keV)"
    for p in scan:
        if p.why != "small":
            continue
        cands = [c for c in candidates(p.energy_kev, beam, half(p.energy_kev), limit=12)
                 if c.line.rank == 1 and c.z not in zs and c.z not in NOT_SEARCHED
                 and fitnet.default_family(c.z, beam) is not None][:3]
        out.small.append(SmallPeak(p.energy_kev, p.significance, p.share, [c.line.name for c in cands],
                                   [c.z for c in cands], line_of_found(p.energy_kev)[0], where))
    for f in out.found:
        if f.given:
            continue
        f.also = [x.name for x in r.families if x.z == f.z and x.family != f.family and np.isfinite(x.net)
                  and x.sigma > 0 and x.net >= fitnet.COMPANION_MIN_SIGMA * x.sigma]
        if f.significance < CHECK_SIGMA:
            f.checks.append(f"{LEVEL_CHECK}{f.significance:.0f} sigma (clear from {CHECK_SIGMA:g})")
            f.tags.append(f"{f.significance:.0f} σ")
        others = alternatives.get(f.z)
        if others:
            f.checks.append(f"{' or '.join(others)} fit{'s' if len(others) == 1 else ''} the peak better; {f.line} "
                            f"was kept as the simpler reading (a K line before an L line before an M line)")
            f.tags.append("or " + "/".join(dict.fromkeys(name.split(" ")[0] for name in others)))
        if f.z not in own:
            continue
        label, counts = own[f.z]
        for a, calc in escapes:
            if (calc and abs(a.energy_kev - f.energy_kev) <= half(f.energy_kev)
                    and calc >= ESCAPE_CHECK_SHARE * counts):
                f.checks.append(f"{a.label} is calculated at {100 * calc / counts:.0f} % of its {label} peak "
                                f"({calc:.0f} counts)")
                f.tags.append("escape peak")
        for a, need in maybe_sum.get(f.z, ()):
            f.checks.append(f"up to {100 * min(bound / need, 1.0):.0f} % of its {label} peak can be the sum peak "
                            f"{a.label}, which falls on it (pair time at most {time_text(bound)} in this spectrum, "
                            f"from the other pairs of lines)")
            f.tags.append("sum peak?")
        if out.no_live_time and f.z in on_sum:  # cannot be sized: said, not passed over
            f.checks.append(f"its {label} peak stands where the sum peak {on_sum[f.z][0].label} falls, and the live "
                            f"time is not recorded: how much of it a sum peak can be is not known")
            f.tags.append("sum peak?")


def _candidates(spec: Spectrum, ek: float, beam: float, zs) -> list:
    """Elements not yet found with an alpha or beta line that can be the peak at ek."""
    half = fwhm_ev(spec, max(ek, 0.1)) / 2000
    out = []
    # one line per element, its alpha line when that is anywhere near (`identify.candidates`), then the window: an
    # element whose alpha line is near the peak but not at it is NOT offered with its beta line. A beta line has
    # no peak without its alpha line, and offering it marked V (Lβ1 on O Kα, "confirmed" by Ti Kβ at V Kα) in a
    # titanium oxide standard. `_beta_only` names the case where the alpha line can be hidden.
    for c in candidates(ek, beam, half + LOW_SEARCH_KEV, limit=40):
        low = c.line.energy_kev < fitnet.LOW_LINE_KEV
        if (c.z in zs or c.z in NOT_SEARCHED or c.line.rank > 2 or c.delta_kev < -half
                or c.delta_kev > half + (LOW_SEARCH_KEV if low else 0.0)):
            continue
        if fitnet.default_family(c.z, beam) is not None:
            out.append(c)
    return out


def _beta_only(spec: Spectrum, ek: float, beam: float, zs, offered) -> list[tuple]:
    """(candidate, its alpha line, name of the line hiding it) for the elements not offered by `_candidates` whose
    beta line is at the peak while the alpha line of that family falls on a line of an element already found
    (W Mβ beside Si Kα, with W Mα under it). Such an element can only be named as possible."""
    half = fwhm_ev(spec, max(ek, 0.1)) / 2000
    out = []
    for ln, d in xlines.nearest_lines(ek, beam, half, limit=100_000):  # d = line - peak
        if ln.rank != 2 or ln.z in zs or ln.z in NOT_SEARCHED or ln.z in offered \
                or fitnet.default_family(ln.z, beam) is None or any(c.z == ln.z for c, _, _ in out):
            continue
        alpha = next((x for x in xlines.excited_lines(ln.z, beam) if x.family == ln.family and x.rank == 1), None)
        hidden = _shared_with(spec, alpha.energy_kev, zs, beam) if alpha is not None else None
        if hidden is not None:
            comp = tuple(c for c in xlines.excited_lines(ln.z, beam, 0.0, beam) if c.label != ln.label and c.rank <= 2)
            out.append((Candidate(ln, d, False, comp), alpha, hidden[0]))
    return out


_SHELLS = {"K": ("K", xrl.K_SHELL), "L1": ("L", xrl.L1_SHELL), "L2": ("L", xrl.L2_SHELL), "L3": ("L", xrl.L3_SHELL),
           "M1": ("M", xrl.M1_SHELL), "M2": ("M", xrl.M2_SHELL), "M3": ("M", xrl.M3_SHELL), "M4": ("M", xrl.M4_SHELL),
           "M5": ("M", xrl.M5_SHELL)}
_ALPHA = {"K": xrl.KA1_LINE, "L": xrl.LA1_LINE, "M": xrl.MA1_LINE}
MIN_RATE = 0.005  # lines holding less than this fraction of their shell's radiative rate are not looked at (the
# Lγ5 line of Ba, 0.53 % of its L2 rate in xraylib, stands out of the spectrum of a Ba-rich standard, where V Kβ
# would be)


@lru_cache(maxsize=None)
def _every_line(z: int) -> tuple[tuple[float, float, str, str], ...]:
    """(energy keV, edge keV, name, family) of every line xraylib tabulates for the element (all K, L1-3 and M1-5
    transitions holding MIN_RATE of their shell's radiative rate), in the families whose alpha line exists: the
    lines a found element can put in the spectrum beyond the ten the fit models (Ba Lβ3 at Ti Kβ, Ba Lγ2,3 at Eu Lα).
    K and Ca have no Lα (no 3d electron): their L l lines are left out, as in the fit. Transitions inside one
    shell (L1-L3, M1-M3) are left out too."""
    out = []
    for name in dir(xrl):
        m = re.fullmatch(r"(K|L[123]|M[1-5])([LMNOP][1-7])_LINE", name)
        if m is None or m.group(1)[0] == m.group(2)[0]:
            continue
        family, shell = _SHELLS[m.group(1)]
        try:
            if not xrl.LineEnergy(z, _ALPHA[family]) > 0:
                continue
            e, rate = float(xrl.LineEnergy(z, getattr(xrl, name))), float(xrl.RadRate(z, getattr(xrl, name)))
            edge = float(xrl.EdgeEnergy(z, shell))
        except ValueError:
            continue
        if e > 0.05 and rate >= MIN_RATE:
            out.append((e, edge, f"{symbol(z)} {m.group(1)}-{m.group(2)}", family))
    return tuple(out)


def _shared_with(spec: Spectrum, energy_kev: float, zs, beam: float) -> tuple[str, int, str, bool] | None:
    """(name, Z, family, modelled by the fit) of a line of an element already found that the data cannot tell from
    a line at `energy_kev` (within half a detector width): one of the fit's lines by its usual name, else any
    tabulated line (`_every_line`)."""
    half = fwhm_ev(spec, max(energy_kev, 0.1)) / 2000
    near = [(abs(ln.energy_kev - energy_kev), 0, (ln.name, z, ln.family, True))
            for z in zs for ln in xlines.excited_lines(z, beam)
            if abs(ln.energy_kev - energy_kev) <= half and (ln.family == "K" or xlines.line_by_label(
                z, ln.family + "α") is not None)]
    near += [(abs(e - energy_kev), 1, (name, z, family, False)) for z in zs
             for e, edge, name, family in _every_line(z) if edge < beam and abs(e - energy_kev) <= half]
    return min(near, key=lambda t: t[:2], default=(0, 0, None))[2]


def _line_seen(spec: Spectrum, r: fitnet.FitResult, ln: xlines.Line) -> bool:
    """The line stands out of the residual of a fit as a peak of its own: within half a detector width of it the
    residual reaches COMPANION_SIGMA, and its highest point is not at the edge of that window (the flank of a
    neighbouring peak rises all the way to the edge)."""
    k = np.flatnonzero(np.abs(r.energy_kev - ln.energy_kev) <= fwhm_ev(spec, max(ln.energy_kev, 0.1)) / 2000)
    if k.size < 3 or not r.fitted[k].all():
        return False
    s = (r.filtered[k] - r.model[k]) / np.sqrt(r.filtered_var[k])
    top = int(np.argmax(s))
    return float(s[top]) >= COMPANION_SIGMA and 0 < top < k.size - 1


def _other_line_seen(spec: Spectrum, r: fitnet.FitResult, cand, zs, beam: float) -> bool:
    """Another alpha or beta line of the candidate stands out of the residual, away from the found elements'
    lines. Only lines from `fitnet.LOW_LINE_KEV` up count: below, the residual of a fit holds the shelf and the
    shifts of the light-element lines, not peaks to rely on."""
    return any(_line_seen(spec, r, ln) for ln in cand.companions
               if ln.rank <= 2 and ln.energy_kev >= fitnet.LOW_LINE_KEV
               and _shared_with(spec, ln.energy_kev, zs, beam) is None)


def _residual_at(r: fitnet.FitResult, ek: float) -> float:
    """Filtered residual of a fit at the channel nearest to an energy."""
    k = int(np.argmin(np.abs(r.energy_kev - ek)))
    return float(r.filtered[k] - r.model[k])


def _l_partner_missing(spec: Spectrum, r: fitnet.FitResult, cand, zs, beam: float) -> xlines.Line | None:
    """For a candidate matched on an L line: its other strong L line (Lβ1 for Lα, Lα for a beta line) when that
    line is excited, in the fitted range, resolved from the matched line (more than RESOLVED_FWHM detector widths
    away: the Lα and Lβ1 of Zr are one peak), not shared with a found element, and not seen: one L line alone is
    not an L family (Nd Lα on an unmodelled Ba line)."""
    if cand.line.family != "L":
        return None
    ln = xlines.line_by_label(cand.z, "Lβ1" if cand.line.label == "Lα" else "Lα")
    if (ln is None or not ln.edge_kev < beam or not r.fit_range_kev[0] <= ln.energy_kev <= r.fit_range_kev[1]
            or abs(ln.energy_kev - cand.line.energy_kev) <= RESOLVED_FWHM * fwhm_ev(spec, ln.energy_kev) / 1000
            or _shared_with(spec, ln.energy_kev, zs, beam) is not None or _line_seen(spec, r, ln)):
        return None
    return ln


def _main_off_axis(cand, beam: float, fit_range_kev) -> xlines.Line | None:
    """The main line of the candidate's element when it lies outside the fitted energy range (a 10 keV axis at
    30 kV has no Br Kα): the element cannot be confirmed there. None when the main line is in the range."""
    ln = xlines.main_line(cand.z, beam)
    return ln if ln is not None and not fit_range_kev[0] <= ln.energy_kev <= fit_range_kev[1] else None


def _trial(spec: Spectrum, zs, cand, beam: float, off_axis: bool = False):
    """Fit the found elements plus a candidate (no refinement): the fit, and whether the candidate is detected.
    off_axis: its main line is outside the fitted range, so it is judged on the family of the matched line alone
    (the caller then holds it as possible: it cannot be confirmed)."""
    main = fitnet.default_family(cand.z, beam)
    fams = fitnet.display_families(sorted(set(zs) | {cand.z}), beam)
    if cand.line.family != main:
        fams.append((cand.z, cand.line.family))
    r = fitnet.fit(spec, fams, refine=False)

    def seen(family, n_sigma):
        f = next((x for x in r.families if (x.z, x.family) == (cand.z, family)), None)
        return (f is not None and np.isfinite(f.net) and np.isfinite(f.sigma) and f.sigma > 0
                and f.net >= n_sigma * f.sigma)

    if off_axis:
        return r, cand.line.family != main and seen(cand.line.family, ID_MIN_SIGMA)
    return r, seen(main, ID_MIN_SIGMA) and (cand.line.family == main or seen(cand.line.family, SECOND_FAMILY_SIGMA))


def identify(spec: Spectrum, given=(), cancelled=None) -> AutoId:
    """Elements that explain the peaks of one spectrum (see the module text). `given`: elements taken as known (they
    stay in every fit and are not judged)."""
    beam = _beam(spec)
    where = spec.label
    out = AutoId(spectra=[where])
    if not (spec.hv_kv and spec.hv_kv > 0):  # said: every choice of line below depends on it
        out.doubts.append(f"the beam energy is not recorded in this spectrum: lines were chosen as if it were the "
                          f"end of the energy axis ({beam:.4g} keV)")
    given = sorted({int(z) for z in given if fitnet.default_family(int(z), beam) is not None})
    zs: list[int] = list(given)
    matched: dict[int, xlines.Line] = {}
    alternatives: dict[int, list[str]] = {}  # found element -> the lines of other elements that fit the peak better
    si_ka = xlines.line_by_label(14, "Kα")
    skip: list[tuple[float, float]] = []  # (energy, tolerance) of the peaks already looked at
    held_at: list[float] = []  # peaks a possible element was named for: said there, not again as unexplained

    def hold(z: int, text: str):
        out._hold(z, text)
        held_at.append(ek)

    for _ in range(4 * MAX_ELEMENTS):
        if cancelled is not None and cancelled():
            break
        r = fitnet.fit(spec, fitnet.display_families(zs, beam), companions=True)
        peaks = [p for p in _peaks(spec, r, zs, beam) if not any(abs(p[1] - e0) <= t for e0, t in skip)]
        if not peaks or len(zs) - len(given) >= MAX_ELEMENTS:
            break
        _, ek, share = peaks[0]
        r0 = fitnet.fit(spec, fitnet.display_families(zs, beam), refine=False)
        base, before = _chi2(r0), _residual_at(r0, ek)
        tried = []
        off_axis: dict[int, xlines.Line] = {}
        offered = _candidates(spec, ek, beam, zs)
        for c in offered:
            far = _main_off_axis(c, beam, r0.fit_range_kev)
            if far is not None:
                off_axis[c.z] = far
            rt, detected = _trial(spec, zs, c, beam, off_axis=far is not None)
            # the candidate must take the peak away, not only improve the fit somewhere else (Ti K next to Ba L:
            # its Kα sits under Ba Lα and its Kβ, a fixed fraction of it, leaves the peak at Ba Lβ3 as it was)
            # (from fitnet.LOW_LINE_KEV up: a light-element line is shifted in a fit that is not refined)
            if detected and not (ek >= fitnet.LOW_LINE_KEV and before > 0
                                 and _residual_at(rt, ek) > EXPLAIN_MAX * before):
                tried.append((base - _chi2(rt), c))
        tried = sorted((t for t in tried if t[0] > 0), key=lambda t: -t[0])
        skip.append((ek, fwhm_ev(spec, max(ek, 0.1)) / 1000))  # each peak is explained once
        if not tried:
            # nothing explains the peak with a line of its own: an element whose beta line is here and whose alpha
            # line is hidden under a found element's line is named, never marked
            for c, alpha, hiding in _beta_only(spec, ek, beam, zs, {c.z for c in offered}):
                rt, detected = _trial(spec, zs, c, beam)
                if detected and not (ek >= fitnet.LOW_LINE_KEV and before > 0
                                     and _residual_at(rt, ek) > EXPLAIN_MAX * before):
                    hold(c.z, f"peak at {ek:.2f} keV: {c.line.name} possible (not marked: only its β line "
                               f"is at this peak; its {alpha.label} line at {alpha.energy_kev:.2f} keV would "
                               f"lie under {hiding})")
            continue
        close = [c for g, c in tried if g >= DOUBT_RATIO * tried[0][0]]
        best = min(close, key=lambda c: (_FAMILY_ORDER[c.line.family], abs(c.delta_kev)))
        if best.z in off_axis:
            far = off_axis[best.z]
            hold(best.z, f"peak at {ek:.2f} keV: {best.line.name} possible (not marked: its main line "
                         f"{far.label} at {far.energy_kev:.2f} keV is outside the acquired energy range, so the "
                         f"element cannot be confirmed)")
            continue
        if best.line.energy_kev < AUTO_EMIN_KEV:
            hold(best.z, f"peak at {ek:.2f} keV: {best.line.name} possible (not marked: below "
                         f"{AUTO_EMIN_KEV:g} keV the L and M lines of many elements crowd)")
            continue
        if (14 not in zs and share < SMALL_SI_SHARE
                and si_ka.energy_kev - fwhm_ev(spec, si_ka.energy_kev) / 2000 <= ek <= si_ka.edge_kev):
            hold(best.z, f"peak at {ek:.2f} keV: small, at the silicon line of the detector itself "
                         f"(its internal fluorescence); {best.line.name} possible, not marked")
            continue
        partner = _l_partner_missing(spec, r, best, zs, beam)
        if partner is not None:
            hold(best.z, f"peak at {ek:.2f} keV: {best.line.name} possible (not marked: its "
                         f"{partner.label} line at {partner.energy_kev:.2f} keV is not seen)")
            continue
        # a line of a found element at the candidate's line, or at the peak itself
        shared = _shared_with(spec, best.line.energy_kev, zs, beam) or _shared_with(spec, ek, zs, beam)
        if shared is not None:
            name, sz, sfam, modelled = shared
            owner = next((f.net for f in r.families if (f.z, f.family) == (sz, sfam) and np.isfinite(f.net)), 0.0)
            if (share * float(np.sum(spec.counts)) <= SHARED_MAX[modelled] * owner
                    and not _other_line_seen(spec, r, best, zs, beam)):
                hold(best.z, f"peak at {ek:.2f} keV: {best.line.name} possible, or more {name} than "
                             f"fitted (not marked: no other {symbol(best.z)} line to tell them apart)")
                continue
        zs.append(best.z)
        matched[best.z] = best.line
        others = [c.line.name + (" (its main line is outside the acquired range)" if c.z in off_axis else "")
                  for c in close if c is not best]
        if others:
            # a reason to check the element only when another fits better and the simpler reading was kept. From
            # fitnet.LOW_LINE_KEV up: below, a light-element line sits under its tabulated energy and the trial
            # fits are not refined, so a line a few eV lower wins for that reason alone (V Lα against O Kα on
            # oxide standards without vanadium)
            gain = {id(c): g for g, c in tried}
            better = [c.line.name for c in close if c is not best and gain[id(c)] > gain[id(best)]]
            if better and ek >= fitnet.LOW_LINE_KEV:
                alternatives[best.z] = better
            out.doubts.append(f"peak at {ek:.2f} keV: {best.line.name} kept, {' or '.join(others)} "
                              f"fit{'s' if len(others) == 1 else ''} nearly as well")
    # the final fit decides: an element whose main family ended below the threshold is dropped
    for _ in range(3):
        r = fitnet.fit(spec, fitnet.display_families(zs, beam), companions=True)
        weak = []
        for z in zs:
            f = r.net_of(z)
            if z not in given and not (f is not None and np.isfinite(f.net) and np.isfinite(f.sigma) and f.sigma > 0
                                       and f.net >= ID_MIN_SIGMA * f.sigma):
                weak.append(z)
        if not weak:
            break
        for z in weak:
            out.dropped.append(f"{matched[z].name}: below {ID_MIN_SIGMA:g} sigma once the other elements are fitted")
            zs.remove(z)
    else:  # the last pass dropped elements too: the numbers below are those of the elements kept
        r = fitnet.fit(spec, fitnet.display_families(zs, beam), companions=True)
    for z in zs:
        f = r.net_of(z)
        ln = matched.get(z) or xlines.main_line(z, beam)
        out.found.append(Identified(z, f.family, float(f.net), float(f.sigma), ln.energy_kev, ln.name, where,
                                    given=z in given))
    out.left = [(p.energy_kev, where) for p in unexplained_peaks(spec, zs, r)]
    _describe(spec, r, zs, beam, out, alternatives, held_at)
    si = next((f for f in out.found if f.z == 14 and not f.given), None)
    total = float(np.sum(spec.counts))
    if si is not None and total > 0 and si.net < SMALL_SI_SHARE * total:
        out.doubts.append(f"{SMALL_SI_NOTE} ({100 * si.net / total:.2g} % of the counts)")
    return out


def identify_many(spectra: list[Spectrum], given=(), progress=None, cancelled=None,
                  independent: bool = False) -> AutoId:
    """`identify` over several spectra.

    One dataset (default; the sum first, then its parts: regions, blocks of a map, stretches of a line): each
    spectrum is searched with everything found before taken as known, so a part only adds what the sum did not
    show (a phase held by a few pixels). Spectra at another beam energy than the first are searched on their own
    terms (an element without a line there is left out of that fit).

    independent (the spectra of a list, each a sample or an area of its own): each is searched from `given` alone.
    What one spectrum holds says nothing about the next: taking the Mo of one as known in another would hide the
    S of that one under Mo L. An element found in several is reported with its most significant detection, the
    spectra it was found in, and what is to check in each of them (another reading of its peak in one spectrum
    stands whatever the others show; "detected at N sigma" is said of the detection kept only)."""
    out = AutoId(independent=independent and len(spectra) > 1)
    known: dict[int, Identified] = {}
    start = {int(z) for z in given}
    many = len(spectra) > 1
    for i, sp in enumerate(spectra):
        if cancelled is not None and cancelled():
            break
        if progress is not None:
            progress(i / len(spectra))
        one = identify(sp, sorted(start if independent else start | set(known)), cancelled)
        out.spectra += one.spectra
        out.doubts += [f"{sp.label}: {d}" for d in one.doubts] if many else one.doubts
        for z, text in zip(one.possible_z, one.possible):  # said once: a part repeats what the sum showed
            if z not in out.possible_z:
                out._hold(z, f"{sp.label}: {text}" if many else text)
        out.dropped += one.dropped
        out.left += [(e, w) for e, w in one.left if not any(abs(e - e0) <= SAME_PEAK_KEV for e0, _ in out.left)]
        out.left_at.update(one.left_at)
        if independent or i == 0:  # of one dataset, those of the sum: a part repeats them with fewer counts
            out.artefacts += one.artefacts
            out.small += one.small
            out.unread += one.unread
        out.no_live_time = out.no_live_time or one.no_live_time
        if i == 0 and not out.independent:  # each on its own: one bound per spectrum, kept with its sum peaks
            out.pair_max_ns = one.pair_max_ns
        for f in one.found:
            if out.independent and not f.given:  # what is to check holds for the spectrum it was seen in
                f.checks = [f"{sp.label}: {c}" for c in f.checks]
            if f.z not in known:
                f.given = f.z in start
                known[f.z] = f
            elif independent and not f.given:  # found again in a spectrum of its own: say where, keep the strongest
                k = known[f.z]
                keep, other = (f, k) if f.significance > k.significance else (k, f)
                # "detected at N sigma" is about one detection: only that of the detection kept is said
                other.checks = [c for c in other.checks if LEVEL_CHECK not in c]
                other.tags = [t for t in other.tags if not t.endswith(" σ")]
                checks, tags = k.checks + f.checks, list(dict.fromkeys(k.tags + f.tags))  # in the order of the spectra
                keep.checks, keep.tags, keep.where = checks, tags, f"{k.where}; {f.where}"
                known[f.z] = keep
    out.found = [known[z] for z in sorted(known)]
    if not independent:  # a small peak of the sum that a part explained with an element is no longer one to name
        out.small = [s for s in out.small if not set(s.could_be_z) & set(known)]
    return out


def map_spectra(an, progress=None, cancelled=None) -> list[Spectrum]:
    """The parts of a map to search after its sum spectrum: the summed spectra of about MAP_PARTS square blocks of
    pixels holding at least PART_MIN_COUNTS counts each on average (one pass over the cube). Empty when the map
    is too small or too poor for more than one block."""
    from . import maptools
    from .mapline import _derived
    m = an.map_data
    edge = maptools.block_edge_px(m, float(np.sum(an.spectrum.counts)), MAP_PARTS, PART_MIN_COUNTS)
    if edge >= max(m.n_lines, m.n_points):
        return []
    sums = maptools.block_spectra(m, edge, progress, cancelled)
    out = []
    for i in range(sums.shape[0]):
        for j in range(sums.shape[1]):
            r0, c0 = i * edge, j * edge
            r1, c1 = min(m.n_lines, r0 + edge), min(m.n_points, c0 + edge)
            n_px = (r1 - r0) * (c1 - c0)
            where = f"rows {r0}–{r1 - 1}, cols {c0}–{c1 - 1}"
            out.append(_derived(an, sums[i, j], m.energy_kev, n_px * m.dwell_us * 1e-6 * m.n_frames,
                                f"{an.label}, {where}", f"{m.source}[{r0}:{r1}, {c0}:{c1}] summed over pixels",
                                f"sum of SPD pixel spectra, {where} ({n_px} px)"))
    return out


def line_spectra(an) -> list[Spectrum]:
    """The parts of a line scan to search after its sum spectrum: the summed spectra of LINE_PARTS stretches of
    consecutive points (fewer when a stretch would hold under PART_MIN_COUNTS counts on average). Empty when the
    line is too short or too poor for more than one stretch."""
    from .mapline import _derived
    ln = an.line_data
    total = float(np.sum(ln.spectra))
    n = int(min(LINE_PARTS, ln.n_points, total // PART_MIN_COUNTS))
    if n < 2:
        return []
    edges = np.linspace(0, ln.n_points, n + 1).round().astype(int)
    out = []
    for i0, i1 in zip(edges[:-1], edges[1:]):
        where = f"points {i0}–{i1 - 1} ({float(ln.distance_um[i0]):.2f}–{float(ln.distance_um[i1 - 1]):.2f} µm)"
        out.append(_derived(an, np.asarray(ln.spectra[i0:i1], dtype=np.int64).sum(axis=0), ln.energy_kev,
                            (i1 - i0) * ln.dwell_s, f"{an.label}, {where}", f"{ln.source}[0, {i0}:{i1}] summed",
                            f"sum of LSD points {i0} to {i1 - 1}; live time = {i1 - i0} points x dwell "
                            f"{ln.dwell_s:g} s"))
    return out
