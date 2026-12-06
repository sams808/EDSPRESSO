"""Figures for spectrum maps and line scans: f(data, options, style) -> record. GUI preview and export share them.

Maps are drawn with extent in micrometres (pixel edges at 0 .. n x pixel size), so non-square pixels keep their
true aspect; each panel has its own colour scale in counts per pixel, shown by its colour bar. Nothing is smoothed,
binned or clipped: the colour scale spans the panel's min..max unless the options say otherwise, and the record says
which.
"""

from __future__ import annotations

import math
from dataclasses import asdict, dataclass

import matplotlib as mpl
import numpy as np
from matplotlib.figure import Figure

from ..io.mapline import ChannelWindowMap, LineData, MapData
from .style import DEFAULT, MM_PER_INCH, Style, image_cmap


@dataclass
class MapFigureOptions:
    labels: list[str] | None = None  # element map labels to draw (None = all stored)
    include_total: bool = True  # total counts per pixel (CPS dataset)
    include_electron: bool = True  # MAPIMAGE
    cmap: str = "viridis"
    columns: int = 0  # 0 = automatic
    panel_mm: float = 55.0
    title: str = ""

    def to_dict(self) -> dict:
        return asdict(self)


@dataclass
class LineFigureOptions:
    labels: list[str] | None = None
    per_second: bool = False  # counts / dwell time instead of counts per point
    width_mm: float = 160.0
    panel_height_mm: float = 22.0
    title: str = ""

    def to_dict(self) -> dict:
        return asdict(self)


def map_panels(m: MapData, opts: MapFigureOptions) -> list[tuple[str, np.ndarray, str, str]]:
    """(title, array, colour-bar label, source) per panel, in drawing order."""
    panels = []
    if opts.include_electron and m.electron_image is not None:
        panels.append(("electron image", m.electron_image, "grey level", f"{m.h5path}/MAPIMAGE"))
    if opts.include_total and m.total_counts is not None:
        panels.append(("all channels", m.total_counts, "counts / pixel", f"{m.h5path}/CPS (total counts per pixel)"))
    want = None if opts.labels is None else set(opts.labels)
    for e in m.element_maps:
        if want is None or e.label in want:
            panels.append((f"{e.label}  {e.start_kev:.2f}–{e.end_kev:.2f} keV", e.counts, "counts / pixel",
                           e.source))
    return panels


def new_map_figure(m: MapData, opts: MapFigureOptions) -> Figure:
    n = max(1, len(map_panels(m, opts)))
    cols = opts.columns or min(4, n)
    rows = math.ceil(n / cols)
    aspect = (m.n_lines * m.pixel_um_y) / (m.n_points * m.pixel_um_x)
    w_mm = cols * opts.panel_mm
    # the image takes ~72 % of a panel's width (colour bar and y labels take the rest); 16 mm for title + x labels
    h_mm = rows * (0.72 * opts.panel_mm * aspect + 16) + (8 if opts.title else 0)
    return Figure(figsize=(w_mm / MM_PER_INCH, h_mm / MM_PER_INCH))


def draw_map_figure(fig: Figure, m: MapData, opts: MapFigureOptions, style: Style = DEFAULT) -> dict:
    panels = map_panels(m, opts)
    n = max(1, len(panels))
    cols = opts.columns or min(4, n)
    rows = math.ceil(n / cols)
    w_um, h_um = m.n_points * m.pixel_um_x, m.n_lines * m.pixel_um_y
    record = {"figure": "map", "map": m.h5path, "options": opts.to_dict(), "panels": [],
              "extent_um": [0.0, w_um, h_um, 0.0], "pixel_um": [m.pixel_um_x, m.pixel_um_y],
              "pixel_size_source": "MAPIMAGEIPR.MicronsPerPixelX/Y", "processing": [],
              "colour_scale": "each panel: its own min..max (no clipping)"}
    with mpl.rc_context(style.rc):
        for i, (title, arr, unit, src) in enumerate(panels):
            ax = fig.add_subplot(rows, cols, i + 1)
            cmap = image_cmap("gray") if unit == "grey level" else mpl.colormaps[opts.cmap]
            vmin, vmax = float(np.min(arr)), float(np.max(arr))
            im = ax.imshow(arr, cmap=cmap, extent=(0, w_um, h_um, 0), interpolation="nearest",
                           vmin=vmin, vmax=vmax if vmax > vmin else vmin + 1)
            ax.set_title(title, fontsize="small")
            ax.set_xlabel("x (µm)", fontsize="x-small")
            ax.set_ylabel("y (µm)", fontsize="x-small")
            ax.tick_params(labelsize="x-small")
            cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
            cb.set_label(unit, fontsize="x-small")
            cb.ax.tick_params(labelsize="x-small")
            record["panels"].append({"title": title, "source": src, "shape": list(arr.shape),
                                     "dtype": str(arr.dtype), "vmin": vmin, "vmax": vmax, "unit": unit})
        if opts.title:
            fig.suptitle(opts.title, fontsize="medium")
        fig.tight_layout()
    return record


def line_panels(ln: LineData, opts: LineFigureOptions) -> list[ChannelWindowMap]:
    want = None if opts.labels is None else set(opts.labels)
    return [p for p in ln.profiles if want is None or p.label in want]


def new_line_figure(ln: LineData, opts: LineFigureOptions) -> Figure:
    n = max(1, len(line_panels(ln, opts)))
    h_mm = n * opts.panel_height_mm + 18 + (8 if opts.title else 0)
    return Figure(figsize=(opts.width_mm / MM_PER_INCH, h_mm / MM_PER_INCH))


def draw_line_figure(fig: Figure, ln: LineData, opts: LineFigureOptions, style: Style = DEFAULT) -> dict:
    profiles = line_panels(ln, opts)
    n = max(1, len(profiles))
    x = np.asarray(ln.distance_um, dtype=np.float64)
    unit = "counts / s" if opts.per_second else "counts / point"
    record = {"figure": "line", "line": ln.h5path, "options": opts.to_dict(), "profiles": [],
              "x": "CSV.Distance (µm)", "dwell_s": ln.dwell_s,
              "processing": [f"counts divided by the dwell time {ln.dwell_s:g} s"] if opts.per_second else []}
    with mpl.rc_context(style.rc):
        axes = fig.subplots(n, 1, sharex=True, squeeze=False)[:, 0]
        for i, (ax, p) in enumerate(zip(axes, profiles)):
            y = p.counts / ln.dwell_s if opts.per_second else p.counts
            ax.plot(x, y, "-o", ms=2.2, lw=1.0, color=style.series(i)["color"])
            ax.set_ylabel(p.label, rotation=0, ha="right", va="center", fontsize="small")
            ax.tick_params(labelsize="x-small")
            ax.margins(x=0.01)
            record["profiles"].append({"label": p.label, "channels": [p.start_channel, p.end_channel],
                                       "kev": [p.start_kev, p.end_kev], "source": p.source})
        axes[-1].set_xlabel("distance along the line (µm)")
        fig.text(0.01, 0.5, unit, rotation=90, va="center", fontsize="small")
        if opts.title:
            fig.suptitle(opts.title, fontsize="medium")
        fig.tight_layout(rect=(0.03, 0, 1, 1))
    return record
