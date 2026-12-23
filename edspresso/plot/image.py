"""Micrograph figures. `draw_micrograph(fig, field, opts, style)` is used by both the GUI and the exporters.

The image is drawn in physical units (extent in µm from MicronsPerPixelX/Y), so non-square pixels
keep their true aspect (anisotropic display, no resampling of the data). The scale bar is drawn in the
same data coordinates, so its length is exact by construction.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field

import re

import matplotlib as mpl
import numpy as np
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
REGION_LABELS = ("name", "short", "number", "none")  # "Selected Area 3" / "SA3" / "3" / no label
LABEL_PLACES = ("inside", "above", "below", "right")  # preferred place; another is used when it would overlap
REGION_COLOR_MODES = ("one colour", "by kind", "each its own")
LINESTYLES = {"dashed": "--", "solid": "-", "dotted": ":"}
# colours of the "by kind" and "each its own" modes (Okabe & Ito 2008, colour-blind safe; readable on grey images)
KIND_COLORS = {"area": "#E69F00", "spot": "#56B4E9", "line": "#F0E442", "map": "#CC79A7"}
EACH_COLORS = ("#E69F00", "#56B4E9", "#009E73", "#F0E442", "#D55E00", "#CC79A7", "#0072B2", "#FFFFFF")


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
    regions_include: list[str] | None = None  # analysis names to outline; None = every one
    region_label: str = "name"  # REGION_LABELS
    region_label_place: str = "inside"  # LABEL_PLACES (preferred)
    region_label_box: bool = False  # a dark backing box under each label
    region_label_color: str | None = None  # None = the outline colour
    region_font_pt: float | None = None  # None = scale_font_pt
    region_line_pt: float = 1.0
    region_linestyle: str = "dashed"  # LINESTYLES
    region_color_mode: str = "one colour"  # REGION_COLOR_MODES
    title: str = ""
    width_mm: float = 85.0
    detector: str | None = None  # which electron image (Field.images label, e.g. "SE1", "BSE"); None = the first

    def to_dict(self) -> dict:
        d = asdict(self)
        d["info_items"] = list(self.info_items)
        return d


def _info_text(fld: Field, view, items, img=None) -> tuple[str, list[dict]]:
    img = img if img is not None else fld.image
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
    view = apply_geometry(fld.image_for(opts.detector), opts.geometry)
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


def draw_micrograph(fig: Figure, fld: Field, opts: MicrographOptions, style: Style = DEFAULT, analyses=None,
                    annotations=None) -> dict:
    """Draw the field image with scale bar, info bar and analysis outlines. Returns the record. annotations
    (plot.annotations.Annotation, micrometres of the stored image) follow the crop and rotation."""
    img = fld.image_for(opts.detector)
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
        if annotations:
            from .annotations import draw_annotations

            def to_axes(x_um, y_um):
                xv, yv = raw_to_view_xy(x_um / img.pixel_um_x, y_um / img.pixel_um_y, img.data.shape, opts.geometry)
                return float(xv) * view.pixel_um_x, float(yv) * view.pixel_um_y

            draw_annotations(ax, annotations, opts.scale_font_pt, record, to_axes=to_axes,
                             bounds=(0.0, view.width_um, 0.0, view.height_um))
        div = make_axes_locatable(ax)
        if opts.info_bar:
            text, src = _info_text(fld, view, opts.info_items, img)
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


def short_name(name: str) -> str:
    """'Selected Area 3' -> 'SA3', 'Live Map 1' -> 'LM1', 'EDS Spot 2' -> 'S2', 'LineScan 1' -> 'L1'."""
    m = re.search(r"(\d+)\s*$", name)
    num = m.group(1) if m else ""
    words = [w for w in re.findall(r"[A-Za-z]+", name[:m.start()] if m else name) if w.upper() != "EDS"]
    return "".join(w[0].upper() for w in words) + num or name


def _label_text(name: str, mode: str) -> str:
    if mode == "none":
        return ""
    if mode == "short":
        return short_name(name)
    if mode == "number":
        m = re.search(r"(\d+)\s*$", name)
        return m.group(1) if m else short_name(name)
    return name


def _region_color(opts: MicrographOptions, kind: str, i: int, is_map: bool) -> str:
    if opts.region_color_mode == "by kind":
        return KIND_COLORS["map" if is_map else kind]
    if opts.region_color_mode == "each its own":
        return EACH_COLORS[i % len(EACH_COLORS)]
    return opts.region_color


def _draw_regions(ax, fld: Field, view, opts: MicrographOptions, record: dict, analyses=None):
    shapes, notes = analysis_regions(fld.analyses if analyses is None else analyses, view.raw_shape)
    record["notes"] += notes
    by_name = {a.name: a for a in (fld.analyses if analyses is None else analyses)}
    drawn, labels, outlines = [], [], []
    ls = LINESTYLES.get(opts.region_linestyle, "--")
    fs = opts.region_font_pt or opts.scale_font_pt
    i_col = 0
    for s in shapes:
        if s.covers_field and not opts.regions_full_field:
            record["notes"].append(f"{s.analysis}: covers the whole field, not outlined")
            continue
        if opts.regions_include is not None and s.analysis not in opts.regions_include:
            continue
        is_map = bool(getattr(by_name.get(s.analysis), "is_map", False))
        col = _region_color(opts, s.kind, i_col, is_map)
        i_col += 1
        text = _label_text(s.analysis, opts.region_label)
        if s.kind in ("spot", "line"):
            xs, ys = [s.x, s.x + s.width], [s.y, s.y + s.height]
            xv, yv = raw_to_view_xy(xs, ys, view.raw_shape, view.geometry)
            x_um, y_um = xv * view.pixel_um_x, yv * view.pixel_um_y
            if s.kind == "spot":
                ax.plot([x_um[0]], [y_um[0]], marker="+", markersize=9, mew=1.4, color=col, zorder=3, clip_on=True)
                anchor = (float(x_um[0]), float(y_um[0]), float(x_um[0]), float(y_um[0]))
                outlines.append(("spot", anchor))
            else:
                ax.plot(x_um, y_um, ls="-", color=col, linewidth=1.2 * opts.region_line_pt, zorder=3, clip_on=True)
                ax.plot([x_um[0]], [y_um[0]], "o", ms=3, color=col, zorder=3, clip_on=True)
                anchor = (float(x_um[0]), float(y_um[0]), float(x_um[-1]), float(y_um[-1]))  # start, end
                outlines.append(("line", anchor))
            drawn.append({**s.to_dict(), "displayed_um": [float(x_um[0]), float(y_um[0]), float(x_um[-1]),
                                                          float(y_um[-1])], "color": col, "label": text})
        else:
            xs = [s.x, s.x + s.width, s.x + s.width, s.x]
            ys = [s.y, s.y, s.y + s.height, s.y + s.height]
            xv, yv = raw_to_view_xy(xs, ys, view.raw_shape, view.geometry)
            x_um, y_um = xv * view.pixel_um_x, yv * view.pixel_um_y
            x_min, y_min = float(x_um.min()), float(y_um.min())
            w_um, h_um = float(x_um.max()) - x_min, float(y_um.max()) - y_min
            ax.add_patch(Rectangle((x_min, y_min), w_um, h_um, fill=False, edgecolor=col,
                                   linewidth=opts.region_line_pt, linestyle=ls, zorder=3, clip_on=True))
            anchor = (x_min, y_min, x_min + w_um, y_min + h_um)
            outlines.append(("area", anchor))
            drawn.append({**s.to_dict(), "displayed_um": [x_min, y_min, w_um, h_um], "color": col, "label": text})
        if text:
            labels.append((text, s.kind if s.kind in ("spot", "line") else "area", anchor,
                           opts.region_label_color or col, len(outlines) - 1))
    record["regions"] = drawn
    if labels:
        record["region_labels"] = _place_region_labels(ax, labels, outlines, opts, fs)


def _place_region_labels(ax, labels, outlines, opts: MicrographOptions, fs: float) -> list[dict]:
    """Labels next to their outlines. Every candidate place around the outline is scored: overlapping a label already
    placed or leaving the image costs most, crossing an outline (another one's, or straddling its own) costs less;
    the preferred place wins ties. labels: [(text, kind, geometry, colour, outline index)], outlines: [(kind, geometry)]
    with geometry (x0, y0, x1, y1) in µm (a spot: x0 == x1; a line: start (x0, y0), end (x1, y1))."""
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    fig = ax.figure
    if not hasattr(fig.canvas, "get_renderer"):
        FigureCanvasAgg(fig)
    ax.apply_aspect()
    renderer = fig.canvas.get_renderer()
    to_px = ax.transData.transform
    (ix0, iy0), (ix1, iy1) = to_px((ax.get_xlim()[0], ax.get_ylim()[0])), to_px((ax.get_xlim()[1], ax.get_ylim()[1]))
    img = (min(ix0, ix1), min(iy0, iy1), max(ix0, ix1), max(iy0, iy1))  # the displayed image, px
    pad = 0.3 * fs * fig.dpi / 72
    edge = max(1.5, 0.6 * fig.dpi / 72)  # half thickness of an outline, px
    box = ({"boxstyle": "square,pad=0.15", "facecolor": "black", "edgecolor": "none", "alpha": 0.55}
           if opts.region_label_box else None)

    def px_geom(kind, g):
        (xa, ya), (xb, yb) = to_px((g[0], g[1])), to_px((g[2], g[3]))
        return kind, (xa, ya, xb, yb)

    def strips(kind, g):
        """Thin rectangles covering what is drawn for an outline."""
        xa, ya, xb, yb = g
        if kind == "area":
            x0, x1, y0, y1 = min(xa, xb), max(xa, xb), min(ya, yb), max(ya, yb)
            return [(x0 - edge, y0 - edge, x1 + edge, y0 + edge), (x0 - edge, y1 - edge, x1 + edge, y1 + edge),
                    (x0 - edge, y0 - edge, x0 + edge, y1 + edge), (x1 - edge, y0 - edge, x1 + edge, y1 + edge)]
        if kind == "spot":
            r = 4.5 * fig.dpi / 72
            return [(xa - r, ya - r, xa + r, ya + r)]
        n = max(2, int(np.hypot(xb - xa, yb - ya) / (2 * edge)))  # a line: small squares along it
        return [(xa + (xb - xa) * k / n - 2 * edge, ya + (yb - ya) * k / n - 2 * edge,
                 xa + (xb - xa) * k / n + 2 * edge, ya + (yb - ya) * k / n + 2 * edge) for k in range(n + 1)]

    def area(a, b):
        return max(0.0, min(a[2], b[2]) - max(a[0], b[0])) * max(0.0, min(a[3], b[3]) - max(a[1], b[1]))

    outl = [px_geom(k, g) for k, g in outlines]
    obstacles = [strips(k, g) for k, g in outl]
    placed, out = [], []
    pref = {"inside": "inside", "above": "above", "below": "below", "right": "right", "left": "left"}
    for text, kind, _g, color, own in labels:
        t = ax.text(0, 0, text, fontsize=fs, color=color, zorder=4, clip_on=True, bbox=box)
        bb = t.get_window_extent(renderer)
        # +6 %: text measured at a low (preview) resolution is narrower than in the file (font hinting)
        w, h = 1.06 * bb.width + (2 * pad if box else 0), 1.06 * bb.height + (2 * pad if box else 0)
        k, (xa, ya, xb, yb) = outl[own]
        if kind == "area":
            x0, x1, y0, y1 = min(xa, xb), max(xa, xb), min(ya, yb), max(ya, yb)  # px, y up: y1 is the top
            cands = [("inside", (x0 + pad, y1 - pad - h)) if (w + 2 * pad <= x1 - x0 and h + 2 * pad <= y1 - y0)
                     else None,
                     ("above", (x0, y1 + pad)), ("above", (x1 - w, y1 + pad)),
                     ("below", (x0, y0 - pad - h)), ("below", (x1 - w, y0 - pad - h)),
                     ("right", (x1 + pad, y1 - h)), ("right", (x1 + pad, y0)),
                     ("left", (x0 - pad - w, y1 - h)), ("left", (x0 - pad - w, y0))]
        else:  # a spot or the start of a line
            cx, cy = xa, ya
            off = 2 * pad + (4.5 * fig.dpi / 72 if kind == "spot" else 0)
            cands = [("right", (cx + off, cy - h / 2)), ("above", (cx - w / 2, cy + off)),
                     ("left", (cx - off - w, cy - h / 2)), ("below", (cx - w / 2, cy - off - h)),
                     ("right", (cx + off, cy + off / 2)), ("left", (cx - off - w, cy + off / 2)),
                     ("right", (cx + off, cy - off / 2 - h)), ("left", (cx - off - w, cy - off / 2 - h))]
        cands = [c for c in cands if c is not None]
        first = pref.get(opts.region_label_place, "inside")
        if kind != "area" and first == "inside":
            first = "right"  # a spot or a line has no inside: just right of it
        cands.sort(key=lambda c: c[0] != first)  # the preferred place is tried first (stable for the others)
        best = None
        for rank, (place, (x, y)) in enumerate(cands):
            bx = (x, y, x + w, y + h)
            over = sum(area(bx, q) for q in placed)
            outside = w * h - area(bx, img)
            cross = sum(area(bx, s) for i, ob in enumerate(obstacles) for s in ob
                        if i != own or kind == "area")
            cost = 1000.0 * (over + outside) + 20.0 * cross + rank * 1e-3
            if best is None or cost < best[0]:
                best = (cost, place, (x, y), over, outside, cross)
            if cost < 1e-2:
                break
        _, place, (x, y), over, outside, cross = best
        xd, yd = ax.transData.inverted().transform((x + (pad if box else 0), y + (pad if box else 0)))
        t.set_position((xd, yd))
        t.set_ha("left")
        t.set_va("bottom")
        placed.append((x, y, x + w, y + h))
        out.append({"text": text, "place": place, "overlaps": bool(over > 0.5), "partly_outside": bool(outside > 0.5),
                    "crosses_outline": bool(cross > 0.5)})
    return out
