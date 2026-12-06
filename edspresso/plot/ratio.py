"""Ratio plots (e.g. Se Lα / Si Kα net counts vs nominal Se content)."""

from __future__ import annotations

from dataclasses import dataclass, field

import matplotlib as mpl
import numpy as np
from matplotlib.figure import Figure

from ..core.checks import Flag
from .style import DEFAULT, Style

MARKERS = ["o", "s", "^", "D", "v", "P", "X"]


@dataclass
class RatioPoint:
    label: str
    x: float | None  # user-supplied nominal value, or None
    value: float
    sigma: float
    flags: list[Flag] = field(default_factory=list)


def draw_ratio(fig: Figure, points: list[RatioPoint], ylabel: str, xlabel: str = "Nominal content",
               groups: dict[str, list[str]] | None = None, style: Style = DEFAULT) -> dict:
    """Error bars = 1 sigma (Poisson, propagated). Flagged points (error level) are drawn as open
    markers and listed in the record; they are never removed. Without nominal x values the
    spectra are placed in order and labelled on the axis.

    groups: optional {group name: [label prefixes]} (e.g. {"ISG": ["ISG"], "LAW": ["LAW"]});
    each group gets its own colour + marker + line style.
    """
    record = {"figure": "ratio", "ylabel": ylabel, "points": [], "style_files": style.files}
    use_x = all(p.x is not None for p in points)
    if groups is None:
        groups = {"": [p.label for p in points]}
    with mpl.rc_context(style.rc):
        ax = fig.add_subplot()
        for gi, (gname, prefixes) in enumerate(groups.items()):
            pts = [p for p in points if any(p.label.startswith(pre) for pre in prefixes)]
            if not pts:
                continue
            xs = np.array([p.x if use_x else points.index(p) for p in pts], dtype=float)
            order = np.argsort(xs)
            s = style.series(gi)
            ys = np.array([p.value for p in pts])[order]
            es = np.array([p.sigma for p in pts])[order]
            bad = np.array([any(f.level == "error" for f in p.flags) for p in pts])[order]
            mk = MARKERS[gi % len(MARKERS)]
            ax.errorbar(xs[order], ys, yerr=es, fmt="none", ecolor=s["color"], capsize=2, lw=0.6)
            ax.plot(xs[order], ys, color=s["color"], linestyle=s["linestyle"], lw=0.6, marker=mk, ms=4,
                    label=gname or None)
            if bad.any():  # flagged points: open markers drawn over the filled ones
                ax.plot(xs[order][bad], ys[bad], linestyle="none", marker=mk, ms=4, mfc="white", mec=s["color"])
            for p in pts:
                record["points"].append({"label": p.label, "x": p.x, "value": p.value, "sigma": p.sigma, "group": gname,
                                         "flags": [f.message for f in p.flags]})
        if use_x:
            ax.set_xlabel(xlabel)
        else:
            ax.set_xticks(range(len(points)), [p.label.split(" / ")[0] for p in points], rotation=45, ha="right")
        ax.set_ylabel(ylabel)
        if any(len(v) for v in groups.values()) and len(groups) > 1:
            ax.legend()
        if any(any(f.level == "error" for f in p.flags) for p in points):
            record["note"] = "open markers: ratio has error flags (e.g. non-positive net counts)"
            ax.text(0.01, 0.99, "open = flagged", transform=ax.transAxes, va="top", fontsize="x-small", color="0.4")
    return record
