"""Figure files: PDF + SVG (text kept as text) + PNG / TIFF at the style's savefig.dpi (600), plus a JSON sidecar."""

from __future__ import annotations

import json
import logging
from pathlib import Path

import matplotlib as mpl
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure

from ..core.metadata import jsonable, provenance
from ..plot.style import DEFAULT, Style

log = logging.getLogger("edspresso.export")


def save_figure(fig: Figure, base: Path, record: dict, style: Style = DEFAULT,
                formats: tuple[str, ...] = ("pdf", "svg", "png")) -> list[Path]:
    base = Path(base)
    base.parent.mkdir(parents=True, exist_ok=True)
    FigureCanvasAgg(fig)
    out = []
    with mpl.rc_context(style.rc):
        for ext in formats:
            p = base.with_suffix(f".{ext}")
            raster = ext in ("png", "tif", "tiff")
            kw = {"pil_kwargs": {"compression": "tiff_lzw"}} if ext in ("tif", "tiff") else {}
            fig.savefig(p, dpi=style.rc.get("savefig.dpi", 600) if raster else None, facecolor="white", **kw)
            out.append(p)
    side = base.with_suffix(".json")
    side.write_text(json.dumps(jsonable({**provenance(), **record,
                                         "size_mm": [fig.get_figwidth() * 25.4, fig.get_figheight() * 25.4]}),
                               indent=2, ensure_ascii=False), encoding="utf-8")
    out.append(side)
    for p in out:
        log.info("wrote %s", p)
    return out
