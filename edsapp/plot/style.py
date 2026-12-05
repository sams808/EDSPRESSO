"""Plot style: one place for defaults. A user style file (later phases) overrides these."""

from __future__ import annotations

from dataclasses import dataclass, field

# Okabe & Ito (2008), "Color Universal Design" palette (colorblind-safe), black first.
OKABE_ITO = ["#000000", "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7"]
LINESTYLES = ["-", "--", "-.", ":"]

RC_BASE = {
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans"],
    "font.size": 9,
    "axes.linewidth": 0.8,
    "axes.labelsize": 9,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.top": True,
    "ytick.right": True,
    "lines.linewidth": 1.0,
    "legend.frameon": False,
    "svg.fonttype": "none",  # text stays text in SVG
    "pdf.fonttype": 42,  # TrueType embedded in PDF
    "savefig.dpi": 600,
}


@dataclass
class Style:
    rc: dict = field(default_factory=lambda: dict(RC_BASE))
    colors: list[str] = field(default_factory=lambda: list(OKABE_ITO))
    linestyles: list[str] = field(default_factory=lambda: list(LINESTYLES))
    image_cmap: str = "gray"


DEFAULT = Style()
