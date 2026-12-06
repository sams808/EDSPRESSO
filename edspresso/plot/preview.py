"""Figure functions used by the GUI viewer (P1 previews; extended in P2/P3).

Each function draws on a given Axes from (data, style), so the GUI preview and an exported
file come from the same code.
"""

from __future__ import annotations

import numpy as np
from matplotlib.axes import Axes

from ..io.model import FovImage, Spectrum
from .style import DEFAULT, Style, image_cmap


def draw_fov_image(ax: Axes, img: FovImage, style: Style = DEFAULT, title: str | None = None):
    """Image in physical units: x/y extents from MicronsPerPixelX/Y, so non-square pixels keep the true aspect.

    Display range = the full range of the stored dtype (no contrast stretch); the array is not modified.
    """
    rows, cols = img.data.shape[:2]
    extent = (0.0, cols * img.pixel_um_x, rows * img.pixel_um_y, 0.0)
    vmin, vmax = (np.iinfo(img.data.dtype).min, np.iinfo(img.data.dtype).max) \
        if np.issubdtype(img.data.dtype, np.integer) else (float(np.nanmin(img.data)), float(np.nanmax(img.data)))
    h = ax.imshow(img.data, cmap=image_cmap(style.image_cmap), vmin=vmin, vmax=vmax, extent=extent,
                  interpolation="nearest", origin="upper")
    ax.set_aspect("equal")
    ax.set_xlabel("x (µm)")
    ax.set_ylabel("y (µm)")
    if title:
        ax.set_title(title)
    return h


def draw_spectrum(ax: Axes, spec: Spectrum, style: Style = DEFAULT, yscale: str = "linear",
                  emax_kev: float | None = None, label: str | None = None, color_index: int = 0):
    """Counts vs energy, step line through channel energies. Default x range 0..beam energy."""
    color = style.colors[color_index % len(style.colors)]
    (line,) = ax.plot(spec.energy_kev, spec.counts, drawstyle="steps-mid", color=color,
                      linestyle=style.linestyles[color_index // len(style.colors) % len(style.linestyles)],
                      label=label or spec.label)
    ax.set_xlabel("Energy (keV)")
    ax.set_ylabel("Counts")
    ax.set_yscale(yscale)
    ax.set_xlim(spec.energy_kev[0], emax_kev if emax_kev is not None else spec.hv_kv)
    if yscale == "linear":
        ax.set_ylim(bottom=0)
    return line
