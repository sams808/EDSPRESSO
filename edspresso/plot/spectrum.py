"""Spectrum figures. `draw_spectra(fig, spectra, opts, style)` is used by both the GUI and the exporters."""

from __future__ import annotations

from dataclasses import asdict, dataclass, field

import matplotlib as mpl
import numpy as np
from matplotlib.figure import Figure
from matplotlib.transforms import blended_transform_factory

from ..core import lines as xlines
from ..core.spectrum import ROI, normalize
from ..io.model import Spectrum
from .style import DEFAULT, MM_PER_INCH, Style

_RANK_HEIGHT = {1: 0.92, 2: 0.62, 3: 0.42}  # marker heights in axes fraction: display convention only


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
    marker_lines: str = "alpha"  # "alpha": Kα/Lα/Mα only; "main": alpha + beta lines; "all": every tabulated line
    legend_loc: str = "auto"  # "auto": outside right when > 3 series; or any matplotlib loc, or "outside"
    show_legend: bool = True
    rois: list[ROI] = field(default_factory=list)
    labels: list[str] | None = None
    title: str = ""
    width_mm: float = 160.0
    height_mm: float = 90.0

    def to_dict(self) -> dict:
        d = asdict(self)
        d["rois"] = [r.to_dict() for r in self.rois]
        return d


def _sqrt_scale(ax):
    # display only: negative values (none in raw counts) have no square root and are not drawn
    ax.set_yscale("function", functions=(lambda y: np.sqrt(np.clip(y, 0, None)), lambda y: np.square(y)))


def draw_spectra(fig: Figure, spectra: list[Spectrum], opts: SpectrumPlotOptions, style: Style = DEFAULT) -> dict:
    """Draw spectra on a new Axes of `fig`. Returns the record (processing per spectrum, sources)."""
    record = {"figure": "spectra", "options": opts.to_dict(), "style_files": style.files, "series": [],
              "display_notes": []}
    with mpl.rc_context(style.rc):
        ax = fig.add_subplot()
        ylabel = "Counts"
        for i, sp in enumerate(spectra):
            y, ylabel, proc = normalize(sp, opts.normalization, opts.norm_window_kev)
            off = i * opts.stack_offset
            label = (opts.labels[i] if opts.labels and i < len(opts.labels) else sp.label)
            if off:
                label += f" (+{off:g})"
            ax.plot(sp.energy_kev, y + off, drawstyle="steps-mid", label=label, **style.series(i))
            record["series"].append({"label": label, "source": sp.source, "processing": [proc] +
                                     ([{"step": "display_offset", "added": off}] if off else [])})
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
            _autoscale_y(ax, spectra, opts)
        for r in opts.rois:
            ax.axvspan(r.lo_kev, r.hi_kev, color="0.85", zorder=0, lw=0)
            for w in (r.bg_left_kev, r.bg_right_kev):
                if w is not None:
                    ax.axvspan(*w, facecolor="none", edgecolor="0.6", hatch="////", lw=0, zorder=0)
        if opts.show_markers and opts.elements and spectra:
            beam = max(sp.hv_kv for sp in spectra)
            _draw_markers(ax, opts.elements, beam, opts.emin_kev, emax, style, opts.marker_lines)
            record["line_source"] = xlines.SOURCE
        if opts.show_legend and spectra:
            loc = opts.legend_loc
            if loc == "auto":
                loc = "outside" if len(spectra) > 3 else "upper right"
            if loc == "outside":
                ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), borderaxespad=0)
            else:
                ax.legend(loc=loc)
        if opts.title:
            ax.set_title(opts.title)
    return record


def _autoscale_y(ax, spectra, opts):
    """Y range from the data inside the x window (display only)."""
    lo, hi = ax.get_xlim()
    tops = []
    for i, sp in enumerate(spectra):
        y, _, _ = normalize(sp, opts.normalization, opts.norm_window_kev)
        m = (sp.energy_kev >= lo) & (sp.energy_kev <= hi)
        if m.any():
            tops.append(float(np.max(y[m])) + i * opts.stack_offset)
    if not tops:
        return
    top = max(tops)
    if opts.yscale == "log":
        ax.set_ylim(top=top * 3)
    elif top > 0:
        ax.set_ylim(top=top * 1.12)


def _draw_markers(ax, elements, beam_kev, emin, emax, style, which="alpha"):
    """Every drawn marker is labelled, so no line is anonymous. Close labels are staggered downwards."""
    trans = blended_transform_factory(ax.transData, ax.transAxes)
    placed: list[float] = []
    todo = [ln for z in elements for ln in xlines.excited_lines(z, beam_kev, emin, emax)
            if which == "all" or ln.rank == 1 or (which == "main" and ln.rank <= 2)]
    for ln in sorted(todo, key=lambda l: (l.rank, l.energy_kev)):
        h = _RANK_HEIGHT.get(ln.rank, 0.4)
        ax.plot([ln.energy_kev, ln.energy_kev], [0, h], transform=trans, color=style.marker_color,
                lw=0.5, ls=(0, (2, 1)), zorder=1)
        n_close = sum(abs(ln.energy_kev - p) < 0.025 * (emax - emin) for p in placed)
        ax.text(ln.energy_kev, h + 0.01 - 0.12 * n_close, ln.name, transform=trans, rotation=90,
                ha="center", va="bottom", fontsize="x-small", color=style.marker_color, clip_on=True)
        placed.append(ln.energy_kev)


def new_figure(width_mm: float, height_mm: float, style: Style = DEFAULT) -> Figure:
    with mpl.rc_context(style.rc):
        return Figure(figsize=(width_mm / MM_PER_INCH, height_mm / MM_PER_INCH), layout="constrained")
