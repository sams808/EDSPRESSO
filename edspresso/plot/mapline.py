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

from matplotlib.patches import Patch, Rectangle

from ..core.image import dtype_range
from ..io.mapline import UNALLOCATED_ARGB, ChannelWindowMap, LineData, MapData, argb_to_rgb
from ..io.model import FovImage, Spectrum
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


# ------------------------------------------------------------------ interactive views (GUI)
# Layers of a map view: 'electron' (MAPIMAGE), 'total' (CPS), 'phases' (PHASEOVERLAYDAT colours as stored),
# 'el:<label>' (a stored element map).
def map_layers(m: MapData) -> list[tuple[str, str]]:
    """(key, display text) of every layer the file holds, in menu order."""
    out = []
    out += [(f"el:{e.label}", f"{e.label}  ({e.start_kev:.2f}–{e.end_kev:.2f} keV)") for e in m.element_maps]
    if m.total_counts is not None:
        out.append(("total", "all channels (total counts)"))
    if m.electron_image is not None:
        out.append(("electron", "electron image"))
    if m.phase_colors is not None:
        out.append(("phases", "phases (as stored by APEX)"))
    return out


def layer_values(m: MapData, layer: str) -> tuple[np.ndarray | None, str, str]:
    """(array of stored values or None for 'phases', unit, source) of a layer."""
    if layer == "electron":
        return m.electron_image, "grey level", f"{m.h5path}/MAPIMAGE"
    if layer == "total":
        return m.total_counts, "counts / pixel", f"{m.h5path}/CPS (total counts per pixel)"
    if layer.startswith("el:"):
        e = next((e for e in m.element_maps if e.label == layer[3:]), None)
        if e is None:
            raise ValueError(f"no element map {layer[3:]!r} in {m.h5path}")
        return e.counts, "counts / pixel", e.source
    if layer == "phases":
        return None, "phase", f"{m.h5path}/PHASEOVERLAYDAT"
    raise ValueError(f"unknown layer {layer!r}")


def phase_rgb(m: MapData) -> np.ndarray:
    """The stored phase image as RGB floats (rows, cols, 3): each pixel shows its stored colour, nothing remapped."""
    v = m.phase_colors.astype(np.uint32)
    return np.stack([((v >> 16) & 255), ((v >> 8) & 255), (v & 255)], axis=-1).astype(np.float64) / 255.0


def phase_legend(m: MapData) -> list[tuple[str, tuple[float, float, float], int]]:
    """(text, colour, pixels) for every colour in the phase image: listed phases, unallocated, unmatched colours."""
    cols = m.phase_colors
    values, counts = np.unique(cols, return_counts=True)
    n_by = {int(v): int(c) for v, c in zip(values, counts)}
    out, seen = [], set()
    for p in m.phases:
        if p.name == "Unallocated":
            continue
        out.append((p.label, argb_to_rgb(p.color_argb), n_by.get(p.color_argb, 0)))
        seen.add(p.color_argb)
    if UNALLOCATED_ARGB in n_by:
        out.append(("unallocated", argb_to_rgb(UNALLOCATED_ARGB), n_by[UNALLOCATED_ARGB]))
        seen.add(UNALLOCATED_ARGB)
    for v, n in n_by.items():
        if v not in seen:
            out.append((f"0x{v:08X}: no listed phase", argb_to_rgb(v), n))
    return out


def _draw_spectrum(ax, sp: Spectrum, windows, log_y: bool, style: Style):
    e = np.asarray(sp.energy_kev, dtype=np.float64)
    ax.plot(e, sp.counts, lw=0.8, color=style.series(0)["color"])
    half = sp.ev_per_channel / 2000.0
    for i, (label, s_kev, e_kev) in enumerate(windows):
        ax.axvspan(s_kev - half, e_kev + half, color=style.series(i + 1)["color"], alpha=0.18, lw=0)
        if len(windows) > 3:
            continue  # labels would collide: the shading has the colour of its profile
        ax.text((s_kev + e_kev) / 2, 0.98, label, transform=ax.get_xaxis_transform(), ha="center", va="top",
                fontsize="x-small")
    hi = min(float(e[-1]), sp.hv_kv) if np.isfinite(sp.hv_kv) and sp.hv_kv > 0 else float(e[-1])
    ax.set_xlim(0, hi)
    if log_y:
        ax.set_yscale("symlog", linthresh=1.0)
    else:
        ax.set_ylim(bottom=0)
    ax.set_xlabel("energy (keV)", fontsize="small")
    ax.set_ylabel("counts", fontsize="small")
    ax.set_title(sp.label, fontsize="small", loc="left")
    ax.tick_params(labelsize="x-small")


def draw_map_view(fig: Figure, m: MapData, layer: str, cmap: str, sp: Spectrum, region: tuple[int, int, int, int] | None,
                  log_y: bool = False, style: Style = DEFAULT) -> dict:
    """One map layer (top) and a spectrum (bottom): the whole map, a pixel or a region (rows r0..r1-1, cols c0..c1-1),
    outlined on the map. Display only: the colour scale spans the layer's min..max; nothing is resampled."""
    w_um, h_um = m.n_points * m.pixel_um_x, m.n_lines * m.pixel_um_y
    values, unit, src = layer_values(m, layer)
    rec = {"figure": "map view", "map": m.h5path, "layer": layer, "source": src, "region": region,
           "spectrum": sp.label, "log_counts": log_y, "extent_um": [0.0, w_um, h_um, 0.0]}
    with mpl.rc_context(style.rc):
        gs = fig.add_gridspec(2, 1, height_ratios=[3, 2])
        ax = fig.add_subplot(gs[0])
        axs = fig.add_subplot(gs[1])
        ext = (0, w_um, h_um, 0)
        windows = []
        if values is None:
            ax.imshow(phase_rgb(m), extent=ext, interpolation="nearest")
            handles = [Patch(facecolor=c, edgecolor="0.4", label=f"{t} ({n} px)") for t, c, n in phase_legend(m)]
            ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.0, -0.09), fontsize="x-small",
                      frameon=False, borderaxespad=0, ncol=2 if len(handles) > 3 else 1)
            rec["legend"] = [h.get_label() for h in handles]
        else:
            grey = unit == "grey level"
            vmin, vmax = (dtype_range(values) if grey and np.issubdtype(values.dtype, np.integer)
                          else (float(np.min(values)), float(np.max(values))))
            im = ax.imshow(values, cmap=image_cmap("gray") if grey else mpl.colormaps[cmap], extent=ext,
                           interpolation="nearest", vmin=vmin, vmax=vmax if vmax > vmin else vmin + 1)
            cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02)
            cb.set_label(unit, fontsize="x-small")
            cb.ax.tick_params(labelsize="x-small")
            rec.update(vmin=vmin, vmax=vmax, unit=unit)
            if layer.startswith("el:"):
                e = next(e for e in m.element_maps if e.label == layer[3:])
                windows = [(e.label, e.start_kev, e.end_kev)]
        if region is not None:
            r0, r1, c0, c1 = region
            col = style.series(1)["color"]
            ax.add_patch(Rectangle((c0 * m.pixel_um_x, r0 * m.pixel_um_y), (c1 - c0) * m.pixel_um_x,
                                   (r1 - r0) * m.pixel_um_y, fill=False, lw=1.4, ec=col))
            if (r1 - r0) * (c1 - c0) == 1:
                ax.plot([(c0 + 0.5) * m.pixel_um_x], [(r0 + 0.5) * m.pixel_um_y], "+", ms=14, mew=1.4, color=col)
        ax.set_xlim(0, w_um)
        ax.set_ylim(h_um, 0)
        ax.set_xlabel("x (µm)", fontsize="x-small")
        ax.set_ylabel("y (µm)", fontsize="x-small")
        ax.tick_params(labelsize="x-small")
        ax.set_title(f"{m.n_points} × {m.n_lines} px, {m.pixel_um_x:.4g} × {m.pixel_um_y:.4g} µm/px", fontsize="small",
                     loc="left")
        _draw_spectrum(axs, sp, windows, log_y, style)
    rec["axes"] = {"map": ax, "spectrum": axs}
    return rec


def line_point_um(ln: LineData, i: int) -> tuple[float, float]:
    """Position of point i on the field (µm), placed along the REGION line at its stored distance."""
    (x1, y1), (x2, y2) = ln.start_um, ln.end_um
    f = float(ln.distance_um[i]) / ln.length_um if ln.length_um > 0 else 0.0
    return x1 + f * (x2 - x1), y1 + f * (y2 - y1)


def draw_line_view(fig: Figure, ln: LineData, image: FovImage | None, labels: list[str] | None, per_second: bool,
                   point: int | None, sp: Spectrum, log_y: bool = False, style: Style = DEFAULT) -> dict:
    """Field image with the line (top left), a spectrum (top right: a point or the line sum), profiles (below).
    Profiles are counts per point as stored, or divided by the dwell time when per_second (recorded)."""
    profiles = [p for p in ln.profiles if labels is None or p.label in labels]
    n = max(1, len(profiles))
    x = np.asarray(ln.distance_um, dtype=np.float64)
    unit = "counts / s" if per_second else "counts / point"
    rec = {"figure": "line view", "line": ln.h5path, "profiles": [p.label for p in profiles], "point": point,
           "unit": unit, "spectrum": sp.label,
           "processing": [f"counts divided by the dwell time {ln.dwell_s:g} s"] if per_second else []}
    with mpl.rc_context(style.rc):
        outer = fig.add_gridspec(2, 1, height_ratios=[1.6, max(1.0, 0.32 * n)])
        top = outer[0].subgridspec(1, 2, width_ratios=[1.0, 1.25])
        ax_img = fig.add_subplot(top[0])
        ax_sp = fig.add_subplot(top[1])
        bottom = outer[1].subgridspec(n, 1, hspace=0.08)
        axes = []
        for i in range(n):
            axes.append(fig.add_subplot(bottom[i], sharex=axes[0] if axes else None))
        sel = style.series(1)["color"]
        if image is not None:
            d = image.data
            lo, hi = dtype_range(d)
            ax_img.imshow(d, cmap=image_cmap("gray"), vmin=lo, vmax=hi, interpolation="nearest",
                          extent=(0, d.shape[1] * image.pixel_um_x, d.shape[0] * image.pixel_um_y, 0))
        else:
            ax_img.set_xlim(0, ln.field_width_um)
            ax_img.set_ylim(ln.field_height_um, 0)
            ax_img.set_aspect("equal")
        (x1, y1), (x2, y2) = ln.start_um, ln.end_um
        ax_img.plot([x1, x2], [y1, y2], "-", lw=1.4, color=style.series(0)["color"])
        ax_img.plot([x1], [y1], "o", ms=4, color=style.series(0)["color"])
        if point is not None:
            px, py = line_point_um(ln, point)
            ax_img.plot([px], [py], "+", ms=12, mew=1.6, color=sel)
        ax_img.set_title(f"line {ln.length_um:.3f} µm, {ln.n_points} points (dot = start)", fontsize="small", loc="left")
        ax_img.tick_params(labelsize="x-small")
        ax_img.set_xlabel("x (µm)", fontsize="x-small")
        windows = [(p.label, p.start_kev, p.end_kev) for p in profiles]
        _draw_spectrum(ax_sp, sp, windows, log_y, style)
        for i, (ax, p) in enumerate(zip(axes, profiles)):
            y = p.counts / ln.dwell_s if per_second else p.counts
            ax.plot(x, y, "-o", ms=2.2, lw=1.0, color=style.series(i + 1)["color"])
            ax.set_ylabel(p.label, rotation=0, ha="right", va="center", fontsize="small")
            ax.tick_params(labelsize="x-small")
            ax.margins(x=0.01)
            if point is not None:
                ax.axvline(x[point], color=sel, lw=1.0)
            if ax is not axes[-1]:
                ax.tick_params(labelbottom=False)
        if not profiles:
            axes[0].text(0.5, 0.5, "no profile selected", transform=axes[0].transAxes, ha="center", va="center")
        axes[-1].set_xlabel(f"distance along the line (µm); profiles in {unit}", fontsize="small")
    rec["axes"] = {"image": ax_img, "spectrum": ax_sp, "profiles": axes}
    return rec


# ------------------------------------------------------------------ profiles (line view and map line tool export)
PROFILE_SYMBOLS = ("o", "s", "^", "D", "P", "X", "*", "p", "h", "v", "<", ">")  # the on-screen order


def profile_symbol(i: int) -> tuple[str, bool]:
    """Symbol and dashed line of profile i. The colours repeat after 12 elements: the 13th profile and later get
    another symbol than the profile of the same colour, and a dashed line, so no two profiles look the same."""
    n = len(PROFILE_SYMBOLS)
    return PROFILE_SYMBOLS[(i + 5 * (i // n)) % n], i >= n


@dataclass
class ProfileSeries:
    label: str
    values: np.ndarray  # one value per point
    color: str = "black"
    note: str = ""  # what was summed: the record
    sigma: np.ndarray | None = None  # 1 sigma per point (drawn as a band), e.g. for ratios


@dataclass
class LineImage:
    """The image beside the profiles: a field image or a map layer, with the line drawn on it (micrometres)."""
    values: np.ndarray  # 2-D values, or (rows, cols, 3) RGB in 0..1
    width_um: float
    height_um: float
    line_um: tuple[float, float, float, float]  # x0, y0, x1, y1 (start = x0, y0)
    cmap: object = "gray"
    levels: tuple[float, float] | None = None
    title: str = ""
    line_color: str = "orange"
    point_um: tuple[float, float] | None = None  # the picked point
    zoom: bool = True  # around the line (as on screen), else the whole image
    scale_bar: bool = True
    source: str = ""


def _profile_axes(fig, area, n: int, stacked: bool):
    if not stacked or n <= 1:
        return [fig.add_subplot(area)]
    sub = area.subgridspec(n, 1, hspace=0.08)
    axes = []
    for i in range(n):
        axes.append(fig.add_subplot(sub[i], sharex=axes[0] if axes else None))
    return axes


def _draw_line_image(ax, im: LineImage, fs: float, record: dict):
    from matplotlib.colors import Normalize

    from .layers import _cmap
    ext = (0.0, im.width_um, im.height_um, 0.0)
    if im.values.ndim == 3:
        ax.imshow(np.clip(im.values, 0, 1), extent=ext, interpolation="none", origin="upper")
    else:
        lo, hi = im.levels or (float(np.nanmin(im.values)), float(np.nanmax(im.values)))
        ax.imshow(im.values, cmap=_cmap(im.cmap), norm=Normalize(lo, hi if hi > lo else lo + 1, clip=True),
                  extent=ext, interpolation="none", origin="upper")
    x0, y0, x1, y1 = im.line_um
    ax.plot([x0, x1], [y0, y1], "-", color=im.line_color, lw=1.4, solid_capstyle="butt", zorder=3)
    ax.plot([x0], [y0], "o", ms=3.5, color=im.line_color, zorder=3)
    if im.point_um is not None:
        ax.plot([im.point_um[0]], [im.point_um[1]], "+", ms=9, mew=1.4, color=im.line_color, zorder=4)
    if im.zoom:
        pad = max(abs(x1 - x0), abs(y1 - y0), 1e-6) * 0.6
        xa, xb = max(0.0, min(x0, x1) - pad), min(im.width_um, max(x0, x1) + pad)
        ya, yb = max(0.0, min(y0, y1) - pad), min(im.height_um, max(y0, y1) + pad)
    else:
        xa, xb, ya, yb = 0.0, im.width_um, 0.0, im.height_um
    ax.set_xlim(xa, xb)
    ax.set_ylim(yb, ya)
    ax.set_aspect("equal")
    ax.set_axis_off()
    if im.title:
        ax.set_title(im.title, fontsize=fs, loc="left")
    record["image"] = {"title": im.title, "source": im.source, "shown_um": [xa, xb, ya, yb],
                       "line_um": list(im.line_um), "start": "dot", "display_levels": im.levels}
    if im.scale_bar:
        from ..core.image import nice_scale_length_um, scale_label
        import matplotlib.patheffects as pe
        w = xb - xa
        length = nice_scale_length_um(w)
        if length < w:
            m = 0.05 * w
            bx, by = xb - m - length, yb - 0.05 * (yb - ya)
            stroke = [pe.withStroke(linewidth=2.2, foreground="black")]
            ax.plot([bx, bx + length], [by, by], color="white", lw=2.5, solid_capstyle="butt", zorder=5,
                    path_effects=stroke)
            ax.text(bx + length / 2, by - 0.02 * (yb - ya), scale_label(length), color="white", fontsize=fs - 1,
                    ha="center", va="bottom", zorder=5, path_effects=stroke)
            record["scale_bar"] = {"length_um": length, "label": scale_label(length)}


def draw_profiles(fig: Figure, distance_um: np.ndarray, series: list[ProfileSeries], ylabel: str, stacked: bool,
                  style: Style = DEFAULT, title: str = "", point: int | None = None, image: LineImage | None = None,
                  spectrum=None, legend: str = "outside right", symbols: bool = True) -> dict:
    """Profiles along a line (overlaid on one axis, or stacked one per row sharing the distance axis), optionally
    beside the image with the line drawn on it, and above a spectrum (spectrum = (spectra, SpectrumPlotOptions);
    drawn last: its labels freeze the layout)."""
    x = np.asarray(distance_um, dtype=np.float64)
    record = {"figure": "profiles", "x": "distance along the line (µm)", "y": ylabel, "stacked": stacked,
              "series": [{"label": s.label, "note": s.note, "color": s.color} for s in series],
              "style_files": style.files, "parts": ["profiles"] + (["image"] if image is not None else [])
              + (["spectrum"] if spectrum is not None else [])}
    with mpl.rc_context(style.rc):
        fs = float(mpl.rcParams["font.size"])
        rows = 2 if spectrum is not None else 1
        cols = 2 if image is not None else 1
        gs = fig.add_gridspec(rows, cols, width_ratios=[1.0, 2.2] if cols == 2 else None,
                              height_ratios=[2.0, 1.2] if rows == 2 else None)
        if image is not None:
            _draw_line_image(fig.add_subplot(gs[0, 0]), image, fs, record)
        n = len(series) if stacked else 1
        axes = _profile_axes(fig, gs[0, cols - 1], max(1, n), stacked)
        for i, s in enumerate(series):
            ax = axes[i] if stacked else axes[0]
            mk, dashed = profile_symbol(i) if symbols else ("o", False)
            # symbols on about 30 points of each profile (all of them on a short one): they name the profile,
            # the line carries the data; staggered so profiles do not put their symbols on the same points
            every = max(1, x.size // 30)
            ax.plot(x, s.values, "--" if dashed else "-", marker=mk, ms=2.6 if mk in "o.sD" else 3.2, lw=1.0,
                    color=s.color, label=s.label, markevery=(i % every, every))
            if s.sigma is not None:
                ax.fill_between(x, s.values - s.sigma, s.values + s.sigma, color=s.color, alpha=0.2, lw=0)
            if stacked:
                ax.set_ylabel(s.label, rotation=0, ha="right", va="center", color=s.color)
                if ax is not axes[-1]:
                    ax.tick_params(labelbottom=False)
            ax.margins(x=0.01)
            if point is not None and 0 <= point < x.size:
                ax.axvline(x[point], color="0.5", lw=0.6, ls=":")
        if not stacked:
            axes[0].set_ylabel(ylabel)
            if len(series) > 1 and legend != "none":
                if legend == "outside right":
                    axes[0].legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), borderaxespad=0)
                elif legend == "below":
                    axes[0].legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=min(len(series), 4),
                                   frameon=False)
                else:
                    axes[0].legend(loc=legend)
        else:
            axes[0].set_title(ylabel, fontsize=fs - 1, loc="left")
        axes[-1].set_xlabel("Distance along the line (µm)")
        if title:
            fig.suptitle(title)
        fig.set_layout_engine("constrained")
        if spectrum is not None:
            from .spectrum import draw_spectra
            sps, sopts = spectrum
            record["spectrum"] = draw_spectra(fig, sps, sopts, style, ax=fig.add_subplot(gs[1, :]))
    return record
