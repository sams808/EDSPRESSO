"""Micrograph figures. `draw_micrograph(fig, field, opts, style)` is used by both the GUI and the exporters.

The image is drawn in physical units (extent in µm from MicronsPerPixelX/Y), so non-square pixels
keep their true aspect (anisotropic display, no resampling of the data). The scale bar is drawn in the
same data coordinates, so its length is exact by construction.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field

import matplotlib as mpl
from matplotlib.colors import Normalize, PowerNorm
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle
from mpl_toolkits.axes_grid1 import make_axes_locatable
from mpl_toolkits.axes_grid1.axes_size import Fixed

from ..core.image import (DisplayLevels, Geometry, analysis_regions, apply_geometry, nice_scale_length_um,
                          raw_to_view_xy, scale_label)
from ..io.model import Field
from .style import DEFAULT, MM_PER_INCH, Style, image_cmap

INFO_ITEMS = ("detector", "hv", "wd", "hfw", "mag", "date")
INFO_DEFAULT = ("detector", "hv", "wd", "hfw", "date")
POSITIONS = ("lower right", "lower left", "upper right", "upper left")


@dataclass
class MicrographOptions:
    levels: DisplayLevels = field(default_factory=DisplayLevels)
    geometry: Geometry = field(default_factory=Geometry)
    cmap: str = "gray"
    # scale bar
    scale_bar: bool = True
    scale_length_um: float | None = None  # None: nice value <= 20 % of the displayed width
    scale_position: str = "lower right"
    scale_color: str = "white"
    scale_font_pt: float = 8.0
    scale_label: str | None = None  # None: from the length ("100 µm")
    scale_box: bool = False  # contrasting box behind bar and label
    scale_bar_pt: float = 3.0  # bar thickness
    # info bar
    info_bar: bool = True
    info_items: tuple[str, ...] = INFO_DEFAULT
    info_font_pt: float = 7.0
    # analysis outlines
    regions: bool = True
    regions_full_field: bool = False  # outline analyses that cover the whole field
    region_color: str = "#E69F00"
    title: str = ""
    width_mm: float = 85.0

    def to_dict(self) -> dict:
        d = asdict(self)
        d["info_items"] = list(self.info_items)
        return d


def _info_text(fld: Field, view, items) -> tuple[str, list[dict]]:
    img = fld.image
    ipr, host = fld.ipr or {}, fld.host or {}
    parts, src = [], []

    def add(key, text, source):
        parts.append(text)
        src.append({"item": key, "text": text, "source": source})

    for k in items:
        if k == "detector" and img.detector:
            add(k, img.detector, "FOVIMAGECOLLECTIONPARAMS.DetectorLabel")
        elif k == "hv" and "KVolt" in ipr:
            add(k, f"{ipr['KVolt'] / 10:g} kV", "FOVIPR.KVolt / 10")
        elif k == "wd" and "WD" in host:
            add(k, f"WD {host['WD']:.2f} mm", "HOSTPARAMS.WD (mm)")
        elif k == "hfw":
            add(k, f"HFW {view.width_um:.4g} µm", "displayed columns × pixel size (µm)")
        elif k == "mag" and "Magnification" in ipr:
            add(k, f"×{ipr['Magnification']:g}", "FOVIPR.Magnification (APEX display reference, FORMAT.md 4)")
        elif k == "date" and fld.timestamp is not None:
            add(k, f"{fld.timestamp:%Y-%m-%d}", "field TimeStamp (instrument clock)")
    return "   ".join(parts), src


def figure_height_mm(fld: Field, opts: MicrographOptions) -> float:
    view = apply_geometry(fld.image, opts.geometry)
    h = opts.width_mm * view.height_um / view.width_um
    if opts.info_bar:
        h += _info_bar_mm(opts)
    if opts.title:
        h += opts.info_font_pt * 2.0 / 72 * MM_PER_INCH
    return h


def _info_bar_mm(opts: MicrographOptions) -> float:
    return opts.info_font_pt * 2.0 / 72 * MM_PER_INCH


def new_micrograph_figure(fld: Field, opts: MicrographOptions) -> Figure:
    """Figure sized so the image fills the width exactly (no letterbox)."""
    fig = Figure(figsize=(opts.width_mm / MM_PER_INCH, figure_height_mm(fld, opts) / MM_PER_INCH))
    return fig


def draw_micrograph(fig: Figure, fld: Field, opts: MicrographOptions, style: Style = DEFAULT, analyses=None) -> dict:
    """Draw the field image with scale bar, info bar and analysis outlines. Returns the record."""
    img = fld.image
    if img is None:
        raise ValueError(f"{fld.name}: no FOVIMAGE")
    view = apply_geometry(img, opts.geometry)
    black, white = opts.levels.resolved(img.data)
    record = {"figure": "micrograph", "field": fld.name, "source": img.source,
              "raw": {"shape": list(img.data.shape), "dtype": str(img.data.dtype), "detector": img.detector,
                      "pixel_um_x": img.pixel_um_x, "pixel_um_y": img.pixel_um_y,
                      "pixel_size_source": "FOVIPR.MicronsPerPixelX/Y"},
              "displayed": {"shape": list(view.data.shape), "pixel_um_x": view.pixel_um_x, "pixel_um_y": view.pixel_um_y,
                            "width_um": view.width_um, "height_um": view.height_um,
                            "pixels": "anisotropic, drawn at their true aspect; data not resampled"},
              "processing": view.processing + [opts.levels.record(img.data)],
              "options": opts.to_dict(), "style_files": style.files, "notes": []}
    with mpl.rc_context(style.rc):
        top = 1.0 - (opts.info_font_pt * 2.0 / 72 / fig.get_figheight() if opts.title else 0.0)
        ax = fig.add_axes((0, 0, 1, top))
        norm = Normalize(black, white, clip=True) if opts.levels.gamma == 1.0 else PowerNorm(opts.levels.gamma, black, white, clip=True)
        extent = (0.0, view.width_um, view.height_um, 0.0)
        # interpolation "none": PDF/SVG embed the array at native resolution; raster output uses nearest
        ax.imshow(view.data, cmap=image_cmap(opts.cmap), norm=norm, extent=extent, interpolation="none", origin="upper")
        ax.set_xlim(0, view.width_um)
        ax.set_ylim(view.height_um, 0)
        ax.set_aspect("equal")
        ax.set_axis_off()
        record["notes"].append("PNG output: image rendered at the figure dpi (nearest neighbour); "
                               "PDF/SVG embed the displayed array at native resolution. Pixel data: use the raw TIFF.")
        if opts.regions:
            _draw_regions(ax, fld, view, opts, record, analyses)
        if opts.scale_bar:
            _draw_scale_bar(ax, view, opts, record)
        div = make_axes_locatable(ax)
        if opts.info_bar:
            text, src = _info_text(fld, view, opts.info_items)
            bar = div.append_axes("bottom", size=Fixed(_info_bar_mm(opts) / MM_PER_INCH), pad=0)
            bar.set_facecolor("black")
            bar.set_xticks([])
            bar.set_yticks([])
            for s in bar.spines.values():
                s.set_visible(False)
            bar.text(0.01, 0.5, text, color="white", fontsize=opts.info_font_pt, va="center", ha="left",
                     transform=bar.transAxes)
            record["info_bar"] = {"text": text, "items": src}
        if opts.title:
            ax.set_title(opts.title, fontsize=opts.info_font_pt + 1)
    return record


def _draw_scale_bar(ax, view, opts: MicrographOptions, record: dict):
    length = opts.scale_length_um or nice_scale_length_um(view.width_um)
    if length >= view.width_um:
        record["notes"].append(f"scale bar {length:g} µm not drawn: longer than the displayed width {view.width_um:.4g} µm")
        return
    label = opts.scale_label if opts.scale_label is not None else scale_label(length)
    margin = 0.04 * view.width_um
    right = "right" in opts.scale_position
    lower = "lower" in opts.scale_position
    x0 = view.width_um - margin - length if right else margin
    # Bar thickness and label spacing are set in points; only their placement uses this conversion.
    # The bar length itself is in data units (µm) with butt caps, so it is exact whatever the figure size.
    pt_to_um = view.width_um / _image_width_pt(ax.figure, view, opts)
    gap_um = opts.scale_font_pt * 0.4 * pt_to_um
    bar_um = opts.scale_bar_pt * pt_to_um
    y_bar = view.height_um - margin if lower else margin + opts.scale_font_pt * 1.3 * pt_to_um + bar_um
    if opts.scale_box:
        box_color = "black" if opts.scale_color == "white" else "white"
        pad = 0.4 * opts.scale_font_pt * pt_to_um
        top = y_bar - bar_um / 2 - gap_um - opts.scale_font_pt * 1.1 * pt_to_um
        ax.add_patch(Rectangle((x0 - pad, top - pad), length + 2 * pad, (y_bar + bar_um / 2) - top + 2 * pad,
                               facecolor=box_color, edgecolor="none", alpha=0.6, zorder=4))
    ax.plot([x0, x0 + length], [y_bar, y_bar], color=opts.scale_color, linewidth=opts.scale_bar_pt,
            solid_capstyle="butt", zorder=5, gid="scale_bar")
    ax.text(x0 + length / 2, y_bar - bar_um / 2 - gap_um, label, color=opts.scale_color, fontsize=opts.scale_font_pt,
            ha="center", va="bottom", zorder=5)
    record["scale_bar"] = {"length_um": length, "label": label, "x_um": [x0, x0 + length], "y_um": y_bar,
                           "direction": "horizontal (displayed x)", "pixel_um_along_bar": view.pixel_um_x,
                           "length_px": length / view.pixel_um_x,
                           "auto_length": opts.scale_length_um is None,
                           "source": "FOVIPR.MicronsPerPixelX/Y" + (" (swapped by the 90° rotation)" if view.geometry.rotation_deg % 180 else "")}


def _image_width_pt(fig, view, opts: MicrographOptions) -> float:
    w_pt = fig.get_figwidth() * 72
    h_pt = fig.get_figheight() * 72
    if opts.info_bar:
        h_pt -= _info_bar_mm(opts) / MM_PER_INCH * 72
    if opts.title:
        h_pt -= opts.info_font_pt * 2.0
    return max(1.0, min(w_pt, h_pt * view.width_um / view.height_um))


def _draw_regions(ax, fld: Field, view, opts: MicrographOptions, record: dict, analyses=None):
    shapes, notes = analysis_regions(fld.analyses if analyses is None else analyses, view.raw_shape)
    record["notes"] += notes
    drawn = []
    for s in shapes:
        if s.covers_field and not opts.regions_full_field:
            record["notes"].append(f"{s.analysis}: covers the whole field, not outlined")
            continue
        if s.kind in ("spot", "line"):
            xs, ys = [s.x, s.x + s.width], [s.y, s.y + s.height]
            xv, yv = raw_to_view_xy(xs, ys, view.raw_shape, view.geometry)
            x_um, y_um = xv * view.pixel_um_x, yv * view.pixel_um_y
            if s.kind == "spot":
                ax.plot([x_um[0]], [y_um[0]], marker="+", markersize=9, mew=1.4, color=opts.region_color, zorder=3,
                        clip_on=True)
            else:
                ax.plot(x_um, y_um, "-", color=opts.region_color, linewidth=1.2, zorder=3, clip_on=True)
                ax.plot([x_um[0]], [y_um[0]], "o", ms=3, color=opts.region_color, zorder=3, clip_on=True)
            ax.text(float(x_um[0]) + 0.01 * view.width_um, float(y_um[0]) - 0.01 * view.height_um, s.analysis,
                    color=opts.region_color, fontsize=opts.scale_font_pt, ha="left", va="bottom", zorder=3,
                    clip_on=True)
            drawn.append({**s.to_dict(), "displayed_um": [float(x_um[0]), float(y_um[0]), float(x_um[-1]),
                                                          float(y_um[-1])]})
            continue
        xs = [s.x, s.x + s.width, s.x + s.width, s.x]
        ys = [s.y, s.y, s.y + s.height, s.y + s.height]
        xv, yv = raw_to_view_xy(xs, ys, view.raw_shape, view.geometry)
        x_um, y_um = xv * view.pixel_um_x, yv * view.pixel_um_y
        x_min, y_min = float(x_um.min()), float(y_um.min())
        w_um, h_um = float(x_um.max()) - x_min, float(y_um.max()) - y_min
        ax.add_patch(Rectangle((x_min, y_min), w_um, h_um, fill=False, edgecolor=opts.region_color, linewidth=1.0,
                               linestyle="--", zorder=3, clip_on=True))
        ax.text(x_min + 0.01 * view.width_um, y_min + 0.01 * view.height_um, s.analysis, color=opts.region_color,
                fontsize=opts.scale_font_pt, ha="left", va="top", zorder=3, clip_on=True)
        drawn.append({**s.to_dict(), "displayed_um": [x_min, y_min, w_um, h_um]})
    record["regions"] = drawn
