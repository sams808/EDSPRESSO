"""Plot style. Defaults: edspresso/data/edspresso.mplstyle. User overrides: <config dir>/user.mplstyle."""

from __future__ import annotations

from dataclasses import dataclass, field

import matplotlib as mpl
import numpy as np
from matplotlib.colors import Colormap, ListedColormap

from ..config import package_data, user_dir

# Okabe & Ito (2008), "Color Universal Design" (colorblind-safe), black first. Their yellow
# (#F0E442) is left out of the line cycle: too little contrast for thin lines on white.
OKABE_ITO = ["#000000", "#E69F00", "#56B4E9", "#009E73", "#D55E00", "#0072B2", "#CC79A7"]
LINESTYLES = ["-", "--", "-.", ":", (0, (5, 1, 1, 1, 1, 1))]
MARKER_COLOR = "#555555"
MM_PER_INCH = 25.4


def image_cmap(name: str) -> Colormap:
    """'gray' is an exact 256-level grey table (entry i = i/255): uint8 data at the full display range are
    drawn with their stored values. matplotlib's own 'gray' rounds 24 of the 256 levels one step down."""
    if name == "gray":
        v = np.arange(256) / 255
        return ListedColormap(np.stack([v, v, v], 1), name="gray_exact")
    if name == "gray_r":
        v = np.arange(255, -1, -1) / 255
        return ListedColormap(np.stack([v, v, v], 1), name="gray_r_exact")
    return mpl.colormaps[name]


def load_rc() -> tuple[dict, list[str]]:
    files = [package_data("edspresso.mplstyle")]
    user = user_dir() / "user.mplstyle"
    if user.is_file():
        files.append(user)
    rc: dict = {}
    for f in files:
        rc.update(mpl.rc_params_from_file(str(f), fail_on_error=True, use_default_template=False))
    return rc, [str(f) for f in files]


@dataclass
class Style:
    rc: dict = field(default_factory=lambda: load_rc()[0])
    files: list[str] = field(default_factory=lambda: load_rc()[1])
    colors: list[str] = field(default_factory=lambda: list(OKABE_ITO))
    linestyles: list = field(default_factory=lambda: list(LINESTYLES))
    marker_color: str = MARKER_COLOR
    image_cmap: str = "gray"

    def series(self, i: int) -> dict:
        """Colour and line style of series i: both vary, so series never differ by colour alone."""
        return {"color": self.colors[i % len(self.colors)], "linestyle": self.linestyles[i % len(self.linestyles)]}


DEFAULT = Style()
