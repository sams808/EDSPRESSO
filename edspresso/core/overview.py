"""Project overview: one row per analysis with the numbers that tell a good acquisition from a poor one (beam
energy, live time, counts, count rate, dead time), as the file records them. Nothing is computed beyond the sum of
the counts; a value the file does not record is None (shown as "not recorded"), never 0.

`net_rates` adds, for chosen elements, the net count rate of each analysis from the peak fit of the Net intensities
table (`fitnet.fit` on the default families): where an element is, across the whole file."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from ..io.model import Analysis, Project

COLUMNS = ("Specimen", "Field", "Analysis", "Kind", "kV", "Live time (s)", "Counts", "Rate (kcps)",
           "Dead time (as recorded)", "EDAX elements")  # SPC.DeadTime: the number stored, its unit is not verified


@dataclass
class OverviewRow:
    analysis: Analysis
    specimen: str
    field: str
    name: str
    kind: str  # spectrum kind, "map" or "line scan"
    hv_kv: float | None
    live_time_s: float | None
    counts: int | None
    rate_kcps: float | None
    dead_time_recorded: float | None
    elements: str

    def cells(self) -> list[str]:
        def num(v, fmt):
            return "not recorded" if v is None else format(v, fmt)
        return [self.specimen, self.field, self.name, self.kind, num(self.hv_kv, "g"), num(self.live_time_s, ".4g"),
                num(self.counts, ","), num(self.rate_kcps, ".3g"), num(self.dead_time_recorded, ".3g"),
                self.elements]


def _finite(v) -> float | None:
    return float(v) if v is not None and np.isfinite(v) and v > 0 else None


def beam_energies(rows: list[OverviewRow]) -> str:
    """The beam energies of the rows in words: "15 kV (6 analyses), 10 kV (2)"; most frequent first."""
    n: dict[float, int] = {}
    for r in rows:
        if r.hv_kv is not None:
            n[r.hv_kv] = n.get(r.hv_kv, 0) + 1
    parts = [f"{kv:g} kV ({k})" for kv, k in sorted(n.items(), key=lambda t: (-t[1], t[0]))]
    missing = sum(r.hv_kv is None for r in rows)
    return ", ".join(parts + ([f"not recorded ({missing})"] if missing else []))


def net_rates(rows: list[OverviewRow], zs, progress=None, cancelled=None) -> list[dict]:
    """Per row, {Z: (net count rate in cps, its counting uncertainty) or None}: the main family of each element in
    the stored spectrum of the analysis, by the fit the Net intensities table uses (same families, same cache).
    None: no line excited at that beam energy, no line in the fitted range, or no live time recorded. Count rates
    compare between analyses only at one beam energy and beam current."""
    from . import fitnet
    from .maptools import Cancelled
    out = []
    for i, r in enumerate(rows):
        if cancelled is not None and cancelled():
            raise Cancelled()
        sp = r.analysis.spectrum
        vals: dict = {int(z): None for z in zs}
        fams = fitnet.display_families(zs, sp.hv_kv)
        if fams and sp.live_time_s > 0:
            fit = fitnet.fit(sp, fams, companions=True)
            for z, _ in fams:
                f = fit.net_of(z)
                if f is not None and np.isfinite(f.net) and np.isfinite(f.sigma) and f.sigma > 0:
                    vals[z] = (f.net / sp.live_time_s, f.sigma / sp.live_time_s)
        out.append(vals)
        if progress is not None:
            progress((i + 1) / len(rows))
    return out


def rows(project: Project) -> list[OverviewRow]:
    """Every analysis of the file with a spectrum, in file order (a map or a line scan: its sum spectrum)."""
    out = []
    for spec, fld, an in project.iter_analyses():
        sp = an.spectrum
        if sp is None:
            continue
        kind = "map" if an.is_map else "line scan" if an.is_line else an.kind
        dead = sp.dead_time_recorded
        out.append(OverviewRow(an, spec.name, fld.name, an.name, kind, _finite(sp.hv_kv), _finite(sp.live_time_s),
                               int(np.sum(sp.counts)), _finite(sp.count_rate_kcps),
                               None if dead is None else float(dead), ", ".join(sp.elements)))
    return out
