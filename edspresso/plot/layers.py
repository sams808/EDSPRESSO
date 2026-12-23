"""Figures of map layers: a grid of maps, one map with its colour bar (optionally over the electron image), or an RGB
composite. Used by the export dialog of the map view.

Every panel is drawn at the map's true pixel aspect in micrometres (nothing resampled; PNG output renders pixels by
nearest neighbour, PDF/SVG embed the arrays). Display levels and colour tables are display-only and recorded with
each panel; the values themselves are the stored or recomputed counts named in the panel's note.
"""

from __future__ import annotations

from dataclasses import dataclass

import matplotlib as mpl
import matplotlib.patheffects as pe
import numpy as np
from matplotlib.colors import Colormap, LinearSegmentedColormap, Normalize
from matplotlib.figure import Figure

from ..core.image import nice_scale_length_um, scale_label
from .style import DEFAULT, MM_PER_INCH, Style, image_cmap

TITLE_MM = 5.0  # room above each panel for its title
GAP_MM = 2.5
COLORBAR_MM = 14.0  # colour bar and its tick labels, right of a single map


@dataclass
class Panel:
    title: str
    values: np.ndarray  # 2-D values, or (rows, cols, 3) RGB in 0..1
    cmap: str | Colormap | None = "viridis"
    levels: tuple[float, float] | None = None
    unit: str = "counts"
    note: str = ""
    title_color: str = "black"
    underlay: np.ndarray | None = None  # grey image beneath (single-map overlay)
    underlay_levels: tuple[float, float] | None = None


def element_cmap(color: str) -> Colormap:
    """Black to the element's colour (the on-screen 'element colour' table)."""
    return LinearSegmentedColormap.from_list(f"black_to_{color}", ["black", color])


def _cmap(c) -> Colormap:
    if isinstance(c, Colormap):
        return c
    return image_cmap(c or "viridis")


def grid_height_mm(n: int, columns: int, width_mm: float, aspect: float, colorbar: bool = False,
                   title: bool = False, titles: bool = True) -> float:
    cols = max(1, min(columns or n, n))
    rows = int(np.ceil(n / cols))
    usable = width_mm - (COLORBAR_MM if colorbar else 0.0) - GAP_MM * (cols - 1)
    panel_w = usable / cols
    t = TITLE_MM if titles else 0.0
    return rows * (panel_w * aspect + t) + GAP_MM * (rows - 1) + (TITLE_MM if title else 0.0) + (1.0 if t or title
                                                                                                  else 0.0)


def draw_scale_bar(ax, width_um: float, height_um: float, fontsize: float, record: dict, color: str = "white"):
    length = nice_scale_length_um(width_um)
    margin = 0.05 * width_um
    x0 = width_um - margin - length
    y = height_um - margin
    halo = "black" if color != "black" else "white"
    stroke = [pe.withStroke(linewidth=2.2, foreground=halo)]
    ax.plot([x0, x0 + length], [y, y], color=color, linewidth=2.5, solid_capstyle="butt", zorder=5,
            path_effects=stroke, gid="scale_bar")
    ax.text(x0 + length / 2, y - 0.03 * height_um, scale_label(length), color=color, fontsize=fontsize,
            ha="center", va="bottom", zorder=5, path_effects=stroke)
    record["scale_bar"] = {"length_um": length, "label": scale_label(length), "on": "first panel; all panels share it"}


def draw_panels(fig: Figure, panels: list[Panel], width_um: float, height_um: float, columns: int = 0,
                scale_bar: bool = True, colorbar: bool = False, title: str = "", style: Style = DEFAULT,
                source: str = "", titles: bool = True, scale_color: str = "white", annotations=None) -> dict:
    """Draw panels in a grid (row-major). colorbar=True only for a single 2-D panel. titles=False: no panel titles
    and no room kept for them (the bare image). annotations (plot.annotations.Annotation, micrometres of the map) are
    drawn on every panel and recorded once."""
    n = len(panels)
    cols = max(1, min(columns or int(np.ceil(np.sqrt(n * 1.3))), n))
    rows = int(np.ceil(n / cols))
    record = {"figure": "map layers", "source": source, "panels": [], "style_files": style.files,
              "pixels": "drawn at their true aspect in micrometres; not resampled", "notes": []}
    w_in, h_in = fig.get_figwidth(), fig.get_figheight()
    w_mm, h_mm = w_in * MM_PER_INCH, h_in * MM_PER_INCH
    cb = colorbar and n == 1 and panels[0].values.ndim == 2
    usable_w = w_mm - (COLORBAR_MM if cb else 0.0) - GAP_MM * (cols - 1)
    top_title = TITLE_MM if title else 0.0
    t_mm = TITLE_MM if titles else 0.0
    panel_w = usable_w / cols
    panel_h = min(panel_w * height_um / width_um,
                  (h_mm - top_title - (1.0 if (titles or title) else 0.0) - rows * t_mm - GAP_MM * (rows - 1)) / rows)
    panel_w = panel_h * width_um / height_um
    with mpl.rc_context(style.rc):
        fs = mpl.rcParams["font.size"]
        for i, p in enumerate(panels):
            r, c = divmod(i, cols)
            left = c * (panel_w + GAP_MM)
            top = top_title + r * (panel_h + t_mm + GAP_MM) + t_mm
            ax = fig.add_axes((left / w_mm, 1 - (top + panel_h) / h_mm, panel_w / w_mm, panel_h / h_mm))
            extent = (0.0, width_um, height_um, 0.0)
            rec = {"title": p.title, "unit": p.unit, "note": p.note}
            if p.underlay is not None:
                ulo, uhi = p.underlay_levels or (float(np.min(p.underlay)), float(np.max(p.underlay)))
                ax.imshow(p.underlay, cmap=image_cmap("gray"), norm=Normalize(ulo, uhi, clip=True), extent=extent,
                          interpolation="none", origin="upper")
                rec["underlay"] = {"what": "electron image (MAPIMAGE)", "levels": [ulo, uhi]}
            if p.values.ndim == 3:
                im = ax.imshow(np.clip(p.values, 0, 1), extent=extent, interpolation="none", origin="upper")
                rec["display"] = "RGB composite: each channel scaled 0..1 between its display levels (display only)"
            else:
                lo, hi = p.levels or (float(np.nanmin(p.values)), float(np.nanmax(p.values)))
                cmap = _cmap(p.cmap)
                kw = {}
                if p.underlay is not None:
                    # the layer added over the grey image: transparent where it is black (screen: additive blend)
                    vals = np.clip((np.asarray(p.values, float) - lo) / (hi - lo), 0, 1)
                    rgba = cmap(vals)
                    rgba[..., 3] = vals
                    im = ax.imshow(rgba, extent=extent, interpolation="none", origin="upper")
                    im.set_cmap(cmap)
                    im.set_norm(Normalize(lo, hi))
                else:
                    im = ax.imshow(p.values, cmap=cmap, norm=Normalize(lo, hi, clip=True), extent=extent,
                                   interpolation="none", origin="upper", **kw)
                rec["display_levels"] = [lo, hi]
                rec["colour_table"] = getattr(cmap, "name", str(cmap))
            ax.set_xlim(0, width_um)
            ax.set_ylim(height_um, 0)
            ax.set_axis_off()
            if titles:
                ax.set_title(p.title, fontsize=fs, color=p.title_color, pad=2)
            if scale_bar and i == 0:
                draw_scale_bar(ax, width_um, height_um, fs - 1, record, scale_color)
            if annotations:
                from .annotations import draw_annotations
                draw_annotations(ax, annotations, fs - 1, record if i == 0 else {}, bounds=(0.0, width_um, 0.0,
                                                                                            height_um))
            if cb:
                cax = fig.add_axes(((left + panel_w + 2.0) / w_mm, 1 - (top + panel_h) / h_mm, 3.0 / w_mm,
                                    panel_h / h_mm))
                bar = fig.colorbar(mpl.cm.ScalarMappable(norm=Normalize(*rec["display_levels"]), cmap=_cmap(p.cmap)),
                                   cax=cax)
                bar.set_label(p.unit, fontsize=fs - 1)
                bar.ax.tick_params(labelsize=fs - 1)
            record["panels"].append(rec)
        if title:
            fig.text(0.5, 1 - 1.0 / h_mm, title, ha="center", va="top", fontsize=fs + 1)
    return record


def rgb_composite(channels: list[np.ndarray | None], levels: list[tuple[float, float] | None]) -> np.ndarray:
    """(rows, cols, 3) in 0..1: each channel (lo..hi) -> (0..1), clipped for display. A missing channel stays black."""
    shape = next(c.shape for c in channels if c is not None)
    out = np.zeros((*shape, 3), dtype=np.float64)
    for k, (c, lv) in enumerate(zip(channels, levels)):
        if c is None:
            continue
        lo, hi = lv or (float(np.nanmin(c)), float(np.nanmax(c)))
        out[..., k] = np.clip((np.asarray(c, dtype=np.float64) - lo) / (hi - lo if hi > lo else 1.0), 0, 1)
    return out
