"""Plot style. Defaults: edsapp/data/edsapp.mplstyle. User overrides: <config dir>/user.mplstyle."""

from __future__ import annotations

from dataclasses import dataclass, field

import matplotlib as mpl

from ..config import package_data, user_dir

# Okabe & Ito (2008), "Color Universal Design" (colorblind-safe), black first. Their yellow
# (#F0E442) is left out of the line cycle: too little contrast for thin lines on white.
OKABE_ITO = ["#000000", "#E69F00", "#56B4E9", "#009E73", "#D55E00", "#0072B2", "#CC79A7"]
LINESTYLES = ["-", "--", "-.", ":", (0, (5, 1, 1, 1, 1, 1))]
MARKER_COLOR = "#555555"
MM_PER_INCH = 25.4


def load_rc() -> tuple[dict, list[str]]:
    files = [package_data("edsapp.mplstyle")]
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
