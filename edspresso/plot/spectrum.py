"""Spectrum figures. `draw_spectra(fig, spectra, opts, style)` is used by both the GUI and the exporters.

Line labels are placed after the layout is final, in display coordinates, so they overlap neither one another nor
the data nor an inside legend:
- "above": each label sits above its peak; neighbours that would touch move sideways (one row, spread around their
  lines) and a leader with an elbow joins each label to its line.
- "top": labels in a row (or a few staggered rows) along the top, spread the same way, with leaders down to the lines.
- "none": lines only (their colours name the elements when element colours are on).
The y axis is extended once, by the exact amount the labels need (display only, recorded).
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field

import matplotlib as mpl
import numpy as np
from matplotlib.figure import Figure

from ..core import lines as xlines
from ..core.spectrum import ROI, normalize
from ..io.elements import symbol
from ..io.model import Spectrum
from .style import DEFAULT, MM_PER_INCH, Style

_RANK_HEIGHT = {1: 0.92, 2: 0.62, 3: 0.42}  # full-height marker heights (axes fraction, "top" mode): display only
LABEL_MODES = ("above", "top", "none")
LABEL_TEXTS = ("line", "element")  # "Si Kα" on every line, or "Si" once at the element's strongest line
MARKER_STYLES = ("leader", "full", "none")  # leader from the peak, full-height line, no line
LEGEND_LOCS = ("auto", "upper right", "upper left", "outside right", "below")
# a white backing under each label: a line or a curve passing behind it never crosses the text
_LABEL_BOX = {"boxstyle": "square,pad=0.05", "facecolor": "white", "edgecolor": "none", "alpha": 0.85}


@dataclass
class SpectrumPlotOptions:
    yscale: str = "linear"  # linear | log | sqrt
    normalization: str = "none"
    norm_window_kev: tuple[float, float] | None = None
    stack_offset: float = 0.0  # added i*offset to series i (display only), in normalized y units
    emin_kev: float = 0.0
    emax_kev: float | None = None  # None: highest beam energy among the spectra
    elements: list[int] = field(default_factory=list)  # line markers
    show_markers: bool = True
    peak_areas: bool = False  # shade each element's fitted line family (core.fitnet.decompose)
    background: str = "snip"  # display continuum under the areas (core.background.MODES key)
    background_points_kev: tuple = ()  # the user's points (mode "manual")
    background_curve: bool = False  # draw the continuum as a dashed curve
    marker_lines: str = "alpha"  # "alpha": Kα/Lα/Mα only; "main": alpha + beta lines; "all": every tabulated line
    # escape and sum peaks labelled by the user: (energy keV, text, Z of the first parent line), drawn with the lines
    peak_labels: list[tuple] = field(default_factory=list)
    legend_loc: str = "auto"  # "auto": outside right when > 3 series; or a LEGEND_LOCS value / matplotlib loc
    show_legend: bool = True
    rois: list[ROI] = field(default_factory=list)
    labels: list[str] | None = None
    title: str = ""
    width_mm: float = 160.0
    height_mm: float = 90.0
    # appearance (all display only)
    colors: list[str] | None = None  # per series; None = the style's cycle
    linestyles: list | None = None  # per series; None = the style's cycle
    line_width_pt: float | None = None  # None = the style's
    element_colors: dict[int, str] | None = None  # marker colour per element; None = the style's marker grey
    label_mode: str = "above"
    label_text: str = "line"
    marker_style: str = "leader"
    label_orientation: str = "vertical"  # vertical | horizontal
    label_size_pt: float | None = None  # None = one point below the text size
    log_floor: float | None = None  # lower y limit on a log axis; None = automatic (from the data)

    def to_dict(self) -> dict:
        d = asdict(self)
        d["rois"] = [r.to_dict() for r in self.rois]
        if self.element_colors:
            d["element_colors"] = {symbol(z): c for z, c in self.element_colors.items()}
        return d


def _sqrt_scale(ax):
    # display only: negative values (none in raw counts) have no square root and are not drawn
    ax.set_yscale("function", functions=(lambda y: np.sqrt(np.clip(y, 0, None)), lambda y: np.square(y)))


def draw_spectra(fig: Figure, spectra: list[Spectrum], opts: SpectrumPlotOptions, style: Style = DEFAULT,
                 ax=None) -> dict:
    """Draw spectra on a new Axes of `fig` (or on `ax`, a panel of a larger figure: draw it last, the labels freeze
    the layout). Returns the record (processing per spectrum, sources)."""
    record = {"figure": "spectra", "options": opts.to_dict(), "style_files": style.files, "series": [],
              "display_notes": []}
    drawn: list[tuple[np.ndarray, np.ndarray]] = []  # (energy, displayed y) per series, for label placement
    with mpl.rc_context(style.rc):
        ax = ax if ax is not None else fig.add_subplot()
        ylabel = "Counts"
        for i, sp in enumerate(spectra):
            y, ylabel, proc = normalize(sp, opts.normalization, opts.norm_window_kev)
            off = i * opts.stack_offset
            label = (opts.labels[i] if opts.labels and i < len(opts.labels) else sp.label)
            if off:
                label += f" (+{off:g})"
            kw = style.series(i)
            if opts.colors and i < len(opts.colors) and opts.colors[i]:
                kw["color"] = opts.colors[i]
            if opts.linestyles and i < len(opts.linestyles) and opts.linestyles[i] is not None:
                kw["linestyle"] = opts.linestyles[i]
            if opts.line_width_pt:
                kw["linewidth"] = opts.line_width_pt
            ax.plot(sp.energy_kev, y + off, drawstyle="steps-mid", label=label, **kw)
            if opts.peak_areas and opts.elements:
                _draw_peak_areas(ax, sp, y, off, opts, record)
            if opts.background_curve:
                _draw_background(ax, sp, y, off, opts, record, kw.get("color"))
            drawn.append((np.asarray(sp.energy_kev, dtype=np.float64), np.asarray(y + off, dtype=np.float64)))
            record["series"].append({"label": label, "source": sp.source, "color": kw.get("color"),
                                     "processing": [proc] + ([{"step": "display_offset", "added": off}] if off else [])})
        emax = opts.emax_kev if opts.emax_kev is not None else max(sp.hv_kv for sp in spectra) if spectra else 1
        ax.set_xlim(opts.emin_kev, emax)
        ax.set_xlabel("Energy (keV)")
        ax.set_ylabel(ylabel)
        if opts.yscale == "log":
            ax.set_yscale("log")
            record["display_notes"].append("log scale: channels with 0 counts are not drawn")
        elif opts.yscale == "sqrt":
            _sqrt_scale(ax)
            record["display_notes"].append("square-root y scale")
        else:
            ax.set_ylim(bottom=0)
        if spectra:
            _autoscale_y(ax, drawn, opts, record)
        for r in opts.rois:
            ax.axvspan(r.lo_kev, r.hi_kev, color="0.85", zorder=0, lw=0)
            for w in (r.bg_left_kev, r.bg_right_kev):
                if w is not None:
                    ax.axvspan(*w, facecolor="none", edgecolor="0.6", hatch="////", lw=0, zorder=0)
        legend_loc = _legend(ax, opts, len(spectra)) if (opts.show_legend and spectra) else None
        if opts.title:
            ax.set_title(opts.title)
        if opts.show_markers and (opts.elements or opts.peak_labels) and spectra:
            beam = max(sp.hv_kv for sp in spectra)
            record["labels"] = _draw_markers(fig, ax, opts, beam, emax, drawn, style, record, legend_loc)
            record["line_source"] = xlines.SOURCE
    return record


def _channel_edges(e: np.ndarray) -> np.ndarray:
    """Edges of the channels drawn by steps-mid: midpoints, half a channel beyond each end."""
    mid = 0.5 * (e[1:] + e[:-1])
    return np.concatenate([[e[0] - (mid[0] - e[0])], mid, [e[-1] + (e[-1] - mid[-1])]])


def _draw_peak_areas(ax, sp: Spectrum, y: np.ndarray, off: float, opts: SpectrumPlotOptions, record: dict):
    """The fitted line families (core.fitnet.decompose / drawn_segments: the counts of the Net intensities table),
    each a band of its fitted counts on the display continuum and the overlapping families, in the series' displayed
    units (every normalization is a linear scale of the counts)."""
    from ..core.fitnet import decompose, drawn_segments
    tot = float(sp.counts.sum())
    if tot <= 0 or not np.isfinite(y).all() or sp.n_channels < 2:
        return
    k = float(np.sum(y)) / tot
    edges = _channel_edges(np.asarray(sp.energy_kev, dtype=np.float64))
    dec = decompose(sp, opts.elements, background=opts.background, points_kev=opts.background_points_kev)
    model = dec.model
    for c, i0, i1 in drawn_segments(dec):
        f = c.family
        xs = edges[i0:i1 + 2]
        top_c = model[i0:i1 + 1]
        base_c = top_c - c.profile[i0:i1 + 1]
        top = np.append(top_c, top_c[-1]) * k + off
        base = np.append(base_c, base_c[-1]) * k + off
        col = (opts.element_colors or {}).get(f.z, "0.5")
        ax.fill_between(xs, base, top, step="post", color=col, alpha=0.3, lw=0, zorder=1.5)
        ax.plot(xs[:-1] + 0.5 * np.diff(xs), base[:-1], color=col, lw=0.6, ls=(0, (3, 2)), zorder=1.6)
    rec = record.setdefault("peak_areas", [])
    for comp in dec.components:
        f = comp.family
        rec.append({"spectrum": sp.label, "family": f.name, "lines": [lab for lab, _, _ in f.lines],
                    "net_counts": f.net, "net_sigma": f.sigma, "drawn": bool(f.net > 0)})
    record.setdefault("peak_area_fits", []).append({"spectrum": sp.label, **dec.record()})


def _draw_background(ax, sp: Spectrum, y: np.ndarray, off: float, opts: SpectrumPlotOptions, record: dict, color):
    """The display continuum (core.background.continuum, the plot's mode) as a dashed curve in the series' units."""
    from ..core.background import continuum
    tot = float(sp.counts.sum())
    if tot <= 0 or not np.isfinite(y).all():
        return
    k = float(np.sum(y)) / tot
    cont = continuum(sp, opts.elements, opts.background, opts.background_points_kev)
    yb = np.where(cont.counts > 0, cont.counts * k + off, np.nan)
    ax.plot(sp.energy_kev, yb, drawstyle="steps-mid", color=color if color else "0.4", lw=0.6, ls=(0, (4, 2)),
            alpha=0.85, zorder=1.7)
    record.setdefault("backgrounds", []).append({"spectrum": sp.label, **cont.record()})


def _legend(ax, opts: SpectrumPlotOptions, n: int) -> str:
    """Draw the legend; returns where it went ('best' is not used: it would move after the labels are placed)."""
    loc = opts.legend_loc
    if loc == "auto":
        loc = "outside right" if n > 3 else "upper right"
    if loc in ("outside", "outside right"):
        ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), borderaxespad=0)
    elif loc == "below":
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.16), borderaxespad=0, ncol=min(n, 3), frameon=False)
    else:
        loc = loc if loc in ("upper right", "upper left") else "upper right"
        ax.legend(loc=loc)
    return loc


def _autoscale_y(ax, drawn, opts, record):
    """Y range from the data inside the x window (display only). Log axes start at `log_floor`, or automatically at
    half the 2nd percentile of the positive values shown, so a few single-count channels do not stretch the axis."""
    lo, hi = ax.get_xlim()
    tops, pos = [], []
    for e, y in drawn:
        m = (e >= lo) & (e <= hi) & np.isfinite(y)
        if m.any():
            tops.append(float(np.max(y[m])))
            pos.append(y[m][y[m] > 0])
    if not tops:
        return
    top = max(tops)
    if opts.yscale == "log":
        allpos = np.concatenate(pos) if pos else np.zeros(0)
        if opts.log_floor is not None and opts.log_floor > 0:
            floor = float(opts.log_floor)
        elif allpos.size:
            floor = 0.5 * float(np.percentile(allpos, 2))
        else:
            floor = None
        if floor is not None and floor < top:
            ax.set_ylim(floor, top * 3)
            record["display_notes"].append(f"log axis from {floor:.3g} ({'chosen' if opts.log_floor else 'automatic'})")
        else:
            ax.set_ylim(top=top * 3)
    elif top > 0:
        ax.set_ylim(top=top * 1.12)


# ------------------------------------------------------------------ line markers and labels
def _marker_list(opts: SpectrumPlotOptions, beam_kev: float, emin: float, emax: float):
    """[(energy, rank, text, z)] of the lines to draw. label_text 'element': one text per element (at its strongest
    line in range, the lowest rank first), the other lines unlabelled (text '')."""
    which = opts.marker_lines
    out = []
    for z in opts.elements:
        ls = [ln for ln in xlines.excited_lines(z, beam_kev, emin, emax)
              if which == "all" or ln.rank == 1 or (which == "main" and ln.rank <= 2)]
        if not ls:
            continue
        if opts.label_text == "element":
            main = xlines.main_line(z, beam_kev, emin)
            best = next((ln for ln in ls if main is not None and ln.name == main.name),
                        min(ls, key=lambda ln: (ln.rank, ln.energy_kev)))
            out += [(ln.energy_kev, ln.rank, symbol(z) if ln is best else "", z) for ln in ls]
        else:
            out += [(ln.energy_kev, ln.rank, ln.name, z) for ln in ls]
    out += [(float(e), 3, str(text), int(z)) for e, text, z in opts.peak_labels if emin <= e <= emax]
    return out


def _overlap(a, b, gap):
    return not (a[2] + gap <= b[0] or b[2] + gap <= a[0] or a[3] + gap <= b[1] or b[3] + gap <= a[1])


def _spread(centers, widths, lo, hi, gap):
    """1D label spreading: left edges as close as possible to their wanted centres, no two boxes closer than `gap`,
    all inside [lo, hi]. Returns (lefts in input order, fits)."""
    order = sorted(range(len(centers)), key=lambda i: centers[i])
    clusters = []  # [members (in x order), left]

    def width(members):
        return sum(widths[i] for i in members) + gap * (len(members) - 1)

    def best_left(members):
        off, acc = 0.0, 0.0
        for i in members:
            acc += centers[i] - widths[i] / 2 - off
            off += widths[i] + gap
        left = acc / len(members)
        return min(max(left, lo), max(lo, hi - width(members)))

    for i in order:
        clusters.append([[i], best_left([i])])
        while len(clusters) > 1 and clusters[-2][1] + width(clusters[-2][0]) + gap > clusters[-1][1]:
            members = clusters[-2][0] + clusters[-1][0]
            clusters[-2:] = [[members, best_left(members)]]
    lefts = [0.0] * len(centers)
    for members, left in clusters:
        x = left
        for i in members:
            lefts[i] = x
            x += widths[i] + gap
    total = sum(widths) + gap * max(0, len(widths) - 1)
    return lefts, total <= hi - lo + 1e-6


def _draw_markers(fig, ax, opts: SpectrumPlotOptions, beam_kev, emax, drawn, style: Style, record,
                  legend_loc: str | None = None) -> list[dict]:
    """Lines and labels of the marked elements, placed in display coordinates once the layout is final.

    Labels never overlap one another, the data, or an inside legend: crowded labels move sideways and a leader with
    an elbow joins each one to its line; the y axis is extended once, by the exact amount needed (display only,
    recorded)."""
    lo_kev, hi_kev = ax.get_xlim()
    markers = [m for m in _marker_list(opts, beam_kev, lo_kev, min(hi_kev, emax)) if lo_kev <= m[0] <= hi_kev]
    if not markers:
        return []
    colors = opts.element_colors or {}
    color_of = lambda z: colors.get(z, style.marker_color)  # noqa: E731
    fs = opts.label_size_pt or max(5.0, float(mpl.rcParams["font.size"]) - 1)
    vertical = opts.label_orientation != "horizontal"
    mode = opts.label_mode if opts.label_mode in LABEL_MODES else "above"

    from matplotlib.backends.backend_agg import FigureCanvasAgg
    if not hasattr(fig.canvas, "get_renderer"):
        FigureCanvasAgg(fig)
    fig.draw_without_rendering()  # the layout engine runs: axes positions are final
    if fig.get_layout_engine() is not None:
        fig.set_layout_engine("none")  # freeze them: labels added now must not move the axes
    renderer = fig.canvas.get_renderer()
    px_per_pt = fig.dpi / 72.0
    pad = 2.0 * px_per_pt
    elbow = 7.0 * px_per_pt  # height of the slanted part of a leader to a label moved sideways
    ab = ax.get_window_extent(renderer)
    H = max(ab.height, 1.0)

    def text_size(s):
        t = ax.text(0, 0, s, fontsize=fs, transform=None, bbox=_LABEL_BOX)
        bb = t.get_window_extent(renderer)
        t.remove()
        w, h = 1.06 * bb.width, 1.06 * bb.height  # +6 %: a low-resolution preview measures text narrower (hinting)
        return (h, w) if vertical else (w, h)  # (box width, box height) in px

    def data_top(e0, e1):
        """Highest displayed value between two energies (None when nothing is drawn there)."""
        best = None
        for e, y in drawn:
            m = (e >= min(e0, e1) - 1e-9) & (e <= max(e0, e1) + 1e-9) & np.isfinite(y)
            if opts.yscale == "log":
                m &= y > 0
            if m.any():
                v = float(np.max(y[m]))
                best = v if best is None else max(best, v)
        return best

    to_x = lambda e: float(ax.transData.transform((e, 0))[0])  # noqa: E731  (x does not depend on the y range)
    to_e = lambda x: float(ax.transData.inverted().transform((x, 0))[0])  # noqa: E731
    px_e = abs(to_e(ab.x0 + 1) - to_e(ab.x0))  # keV per pixel

    items = []
    for e, rank, text, z in sorted(markers, key=lambda m: m[0]):
        w, h = text_size(text) if text else (0.0, 0.0)
        items.append({"e": e, "rank": rank, "text": text, "z": z, "w": w, "h": h, "x": to_x(e)})
    lab = [it for it in items if it["text"]] if mode != "none" else []

    # ---- horizontal placement (independent of the y range)
    def anchor_of(it, left):  # where the leader meets the label: the middle of its box, centred on the line
        return left + it["w"] / 2

    def want_center(it):
        return it["x"]

    def layout_rows():
        rows, ok = [lab], True
        for n_rows in range(1, 5 if mode == "top" else 2):
            rows = [lab[r::n_rows] for r in range(n_rows)]
            ok = True
            for row in rows:
                lefts, fits = _spread([want_center(it) for it in row], [it["w"] for it in row], ab.x0, ab.x1, pad)
                for it, left in zip(row, lefts):
                    it["left"] = left
                ok &= fits
            if ok:
                break
        return rows, ok

    rows = [lab]
    if lab:
        rows, ok = layout_rows()
        if not vertical and (len(rows) > 1 or not ok):
            # horizontal labels need more than one row: the leaders of one row would cross the text of the other
            vertical = True
            for it in lab:
                it["w"], it["h"] = text_size(it["text"])
            rows, ok = layout_rows()
            record["display_notes"].append("line labels turned vertical: horizontal ones do not fit in one row")
        if len(rows) > 1:
            record["display_notes"].append(f"line labels in {len(rows)} staggered rows: element symbols or a wider "
                                           "figure keep them in one")
        for it in lab:
            it["anchor"] = anchor_of(it, it["left"])
            it["shifted"] = abs(it["anchor"] - it["x"]) > 1.0

    # ---- the legend inside the axes is an obstacle
    leg = ax.get_legend()
    if leg is not None and mode != "none":  # above the marker lines, on a white backing
        leg.set_zorder(7)
        leg.set_frame_on(True)
        leg.get_frame().set_facecolor("white")
        leg.get_frame().set_edgecolor("none")
        leg.get_frame().set_alpha(0.9)
    leg_box = None
    if leg is not None and legend_loc in ("upper right", "upper left"):
        lb = leg.get_window_extent(renderer)
        leg_box = (lb.x0 - pad, lb.width + 2 * pad, lb.height + pad)  # x0, width, height

    def leg_x_overlap(x0, x1):
        return leg_box is not None and not (x1 < leg_box[0] or x0 > leg_box[0] + leg_box[1])

    # ---- vertical room: one closed-form extension of the y axis
    tr = ax.yaxis.get_transform()
    y0, y1 = ax.get_ylim()
    a, b = (float(v) for v in tr.transform([y0, y1]))
    needs = []  # (transformed data value, pixels needed above it)
    clusters = []
    if mode == "top" and lab:
        heights = [max(it["h"] for it in row) for row in rows]
        band = sum(heights) + pad * (len(rows) + 1) + elbow
        top = ab.y1 - pad
        for row, hh in zip(rows, heights):
            for it in row:
                it["bottom"] = top - hh
            top -= hh + pad
        record_band = band + (leg_box[2] if leg_box is not None else 0.0)
        vals = data_top(lo_kev, hi_kev)
        if vals is not None:
            needs.append((vals, band))
        if leg_box is not None:
            v = data_top(to_e(leg_box[0]), to_e(leg_box[0] + leg_box[1]))
            if v is not None:
                needs.append((v, record_band))
    elif mode == "above" and lab:
        # neighbours closer than `pad` form a cluster: one baseline, above the data under the whole cluster
        cur = []
        for it in sorted(lab, key=lambda i: i["left"]):
            if cur and it["left"] > cur[-1]["left"] + cur[-1]["w"] + 1.5 * pad:
                clusters.append(cur)
                cur = []
            cur.append(it)
        if cur:
            clusters.append(cur)
        for cl in clusters:
            x0 = min(min(it["left"], it["x"]) for it in cl)
            x1 = max(max(it["left"] + it["w"], it["x"]) for it in cl)
            v = data_top(to_e(x0) - px_e, to_e(x1) + px_e)
            lift = elbow if any(it["shifted"] for it in cl) else 0.0
            room = 3 * pad + lift + max(it["h"] for it in cl) + pad + (leg_box[2] if leg_x_overlap(x0, x1) else 0.0)
            cl_rec = {"items": cl, "x0": x0, "x1": x1, "v": v, "lift": lift}
            clusters[clusters.index(cl)] = cl_rec
            if v is not None:
                needs.append((v, room))
        if leg_box is not None:
            v = data_top(to_e(leg_box[0]), to_e(leg_box[0] + leg_box[1]))
            if v is not None:
                needs.append((v, leg_box[2] + pad))
    elif leg_box is not None:
        v = data_top(to_e(leg_box[0]), to_e(leg_box[0] + leg_box[1]))
        if v is not None:
            needs.append((v, leg_box[2] + pad))

    squeezed = False
    b_new = b
    for v, room in needs:
        t = float(tr.transform([max(v, y0) if opts.yscale != "log" else max(v, y0 * 1.0000001)])[0])
        frac_free = (H - room) / H
        if frac_free < 0.35:  # the labels would leave less than a third of the height to the data
            frac_free, squeezed = 0.35, True
        b_new = max(b_new, a + (t - a) / frac_free)
    if b_new > b + 1e-12:
        ax.set_ylim(y0, float(tr.inverted().transform([b_new])[0]))
        record["display_notes"].append("y axis extended above the data to make room for the line labels")
    if squeezed:
        record["display_notes"].append("the line labels are long for this figure height: use a taller figure, "
                                       "element symbols, or horizontal labels")
    if mode == "top" and leg_box is not None and lab:  # the legend goes under the label band
        leg.set_bbox_to_anchor((0, 0, 1, 1 - (band - elbow * 0.5) / H), transform=ax.transAxes)

    # ---- final vertical positions (the y range is final now)
    def y_px(v):
        return float(ax.transData.transform((lo_kev, v))[1])

    for cl in clusters:
        base = (y_px(cl["v"]) if cl["v"] is not None else ab.y0) + 3 * pad + cl["lift"]
        for it in cl["items"]:
            it["bottom"] = base
    inv = ax.transData.inverted()
    to_data = lambda x, y: inv.transform((x, y))  # noqa: E731

    def peak_px(it):
        v = data_top(it["e"] - px_e, it["e"] + px_e)
        return y_px(v) if v is not None else ab.y0

    band_bottom = (ab.y1 - band) if (mode == "top" and lab) else None
    out = []
    for it in items:
        col = color_of(it["z"])
        lw = 0.6 if it["rank"] <= 2 else 0.45
        ls = (0, (2, 1)) if it["rank"] > 1 else "-"
        line = dict(color=col, lw=lw, solid_capstyle="butt", zorder=2, clip_on=False)
        has_label = "bottom" in it
        start = ab.y0 if opts.marker_style == "full" else peak_px(it) + pad
        if has_label:
            # vertical part along the energy, then the slanted part to the label (when it moved sideways)
            if mode == "top":
                knee = band_bottom
                pts = [(it["x"], start), (it["x"], knee), (it["anchor"], knee + elbow), (it["anchor"], it["bottom"])]
            else:
                knee = it["bottom"] - (elbow if it["shifted"] else 0.0) - pad / 2
                pts = [(it["x"], start), (it["x"], knee), (it["anchor"], it["bottom"] - pad / 2)]
            if opts.marker_style == "none":
                pts = pts[1:] if it["shifted"] else []
            if not it["shifted"]:
                pts = [p for k, p in enumerate(pts) if k < 2] if pts else []
                if pts:
                    pts[-1] = (it["x"], it["bottom"] - pad / 2 if mode == "above" else it["bottom"])
            if len(pts) >= 2 and pts[-1][1] > pts[0][1] - 0.5:
                xs, ys = zip(*(to_data(*p) for p in pts))
                ax.plot(xs, ys, ls=ls if not it["shifted"] else "-", **line)
        elif opts.marker_style != "none":
            # an unlabelled line (a beta line, or another line of an element labelled once): a short tick
            top = start + 8 * pad if opts.marker_style == "leader" else (
                band_bottom if band_bottom is not None else ab.y0 + _RANK_HEIGHT.get(it["rank"], 0.4) * H)
            (xa, ya), (_, yb) = to_data(it["x"], start), to_data(it["x"], top)
            ax.plot([xa, xa], [ya, yb], ls=ls, **line)
        rec = {"text": it["text"], "energy_kev": it["e"], "element": symbol(it["z"]), "color": col}
        if has_label:
            left, bottom = it["left"], it["bottom"]
            if vertical:
                xt, yt = to_data(left, bottom)
                t = ax.text(xt, yt, it["text"], rotation=90, rotation_mode="anchor", ha="left", va="top", fontsize=fs,
                            color=col, zorder=6, clip_on=False, bbox=_LABEL_BOX)
            else:
                xt, yt = to_data(left + it["w"] / 2, bottom)
                t = ax.text(xt, yt, it["text"], ha="center", va="bottom", fontsize=fs, color=col, zorder=6,
                            clip_on=False, bbox=_LABEL_BOX)
            rec.update(placed=mode, shifted_pt=round(float(it["anchor"] - it["x"]) / px_per_pt, 2))
            it["artist"] = t
        out.append(rec)

    # ---- independent check on the drawn text: overlaps and labels outside the axes are reported
    arts = [(rec, it["artist"].get_window_extent(renderer)) for rec, it in zip(out, items) if "artist" in it]
    for i, (ri, bi) in enumerate(arts):
        for rj, bj in arts[i + 1:]:
            if bi.overlaps(bj) and min(bi.x1, bj.x1) - max(bi.x0, bj.x0) > 0.5 and min(bi.y1, bj.y1) - max(bi.y0, bj.y0) > 0.5:
                ri["overlaps"] = rj["overlaps"] = True
        if bi.y1 > ab.y1 + 1.0:
            ri["outside_axes"] = True
    n_over = sum(1 for r in out if r.get("overlaps"))
    if n_over:
        record["display_notes"].append(f"{n_over} line label(s) overlap: use element symbols, fewer lines, or a "
                                       "wider figure")
    return out


def new_figure(width_mm: float, height_mm: float, style: Style = DEFAULT) -> Figure:
    with mpl.rc_context(style.rc):
        return Figure(figsize=(width_mm / MM_PER_INCH, height_mm / MM_PER_INCH), layout="constrained")
