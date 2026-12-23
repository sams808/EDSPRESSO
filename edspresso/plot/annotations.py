"""Annotations drawn over images and maps: text notes and numbered markers placed by the user.

Positions are in micrometres of the stored image (x to the right, y down, origin at the top-left corner), so the same
annotation sits at the same place on every map tile of a field, on the RGB composite and on a cropped or rotated
export. Annotations are display only: they never change a value, and an export records each one it draws.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass

import matplotlib.patheffects as pe

KINDS = ("text", "marker")
DEFAULT_COLOR = "#FFFFFF"


@dataclass
class Annotation:
    kind: str  # "text": the text at the point; "marker": a ring at the point, its text to the right
    x_um: float
    y_um: float
    text: str = ""
    color: str = DEFAULT_COLOR

    def to_dict(self) -> dict:
        return asdict(self)

    @classmethod
    def from_dict(cls, d: dict) -> "Annotation":
        kind = str(d.get("kind", "text"))
        if kind not in KINDS:
            raise ValueError(f"unknown annotation kind {kind!r}")
        return cls(kind, float(d["x_um"]), float(d["y_um"]), str(d.get("text", "")), str(d.get("color", DEFAULT_COLOR)))


def halo_color(color: str) -> str:
    """Black outline around light text, white around dark text: readable on any part of an image."""
    from matplotlib.colors import to_rgb
    r, g, b = to_rgb(color)
    return "black" if 0.2126 * r + 0.7152 * g + 0.0722 * b > 0.5 else "white"


def draw_annotations(ax, annotations, fontsize: float, record: dict, to_axes=None, bounds=None):
    """Draw annotations on an image axes whose data coordinates are micrometres.

    to_axes(x_um, y_um) -> (x, y) maps stored-image micrometres to the axes' coordinates (crop and rotation of a
    micrograph export); identity when None. bounds = (x0, x1, y0, y1) of what the axes show: annotations outside are
    not drawn and are listed as such in the record."""
    out = record.setdefault("annotations", [])
    for a in annotations:
        x, y = (a.x_um, a.y_um) if to_axes is None else to_axes(a.x_um, a.y_um)
        x, y = float(x), float(y)
        rec = {**a.to_dict(), "drawn_at": [x, y]}
        if bounds is not None:
            x0, x1, y0, y1 = bounds
            if not (min(x0, x1) <= x <= max(x0, x1) and min(y0, y1) <= y <= max(y0, y1)):
                out.append({**rec, "drawn": False, "why": "outside the exported view"})
                continue
        halo = [pe.withStroke(linewidth=2.0, foreground=halo_color(a.color))]
        if a.kind == "marker":
            ax.plot([x], [y], marker="o", markersize=fontsize * 0.9, markerfacecolor="none", markeredgecolor=a.color,
                    markeredgewidth=1.3, linestyle="none", zorder=7, path_effects=halo, gid="annotation_marker")
            if a.text:
                ax.annotate(a.text, (x, y), xytext=(fontsize * 0.7, 0), textcoords="offset points", color=a.color,
                            fontsize=fontsize, ha="left", va="center", zorder=7, path_effects=halo,
                            annotation_clip=False)
        else:
            ax.text(x, y, a.text, color=a.color, fontsize=fontsize, ha="left", va="center", zorder=7,
                    path_effects=halo, clip_on=False)
        out.append({**rec, "drawn": True})
