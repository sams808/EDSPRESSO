"""Image exports: raw TIFF (untouched array + physical pixel size) and annotated figures."""

from __future__ import annotations

import json
import logging
from pathlib import Path

import tifffile

from .. import APP_NAME, __version__
from ..core.metadata import jsonable, provenance
from ..io.model import Field, FovImage
from ..plot.image import MicrographOptions, draw_micrograph, new_micrograph_figure
from ..plot.style import DEFAULT, Style
from .figures import save_figure

log = logging.getLogger("edspresso.export")

UM_PER_CM = 1e4


def write_raw_tiff(img: FovImage, path: Path, extra: dict | None = None) -> list[Path]:
    """The stored array, unchanged (dtype, shape, orientation), as a TIFF.

    Pixel size goes in the standard tags: XResolution / YResolution in pixels per centimetre
    (ResolutionUnit = 3, centimetre), from MicronsPerPixelX/Y. ImageDescription holds the same
    metadata as JSON; a .json sidecar repeats it.
    """
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    meta = jsonable({**provenance(), "source": img.source, "detector": img.detector, "shape": list(img.data.shape),
                     "dtype": str(img.data.dtype), "pixel_um_x": img.pixel_um_x, "pixel_um_y": img.pixel_um_y,
                     "pixel_size_source": "FOVIPR.MicronsPerPixelX/Y",
                     "resolution_tags": "XResolution/YResolution = pixels per cm (ResolutionUnit 3)",
                     "processing": [], "note": "raw array as stored in the .edaxh5 file; no display settings applied",
                     **(extra or {})})
    tifffile.imwrite(path, img.data, resolution=(UM_PER_CM / img.pixel_um_x, UM_PER_CM / img.pixel_um_y),
                     resolutionunit="CENTIMETER", description=json.dumps(meta, ensure_ascii=True),
                     software=f"{APP_NAME} {__version__}", photometric="minisblack", metadata=None)
    side = path.with_suffix(".json")
    side.write_text(json.dumps(meta, indent=2, ensure_ascii=False), encoding="utf-8")
    log.info("wrote %s (%s %s, %.7g x %.7g um/px) and %s", path, img.data.shape, img.data.dtype,
             img.pixel_um_x, img.pixel_um_y, side.name)
    return [path, side]


def read_tiff_pixel_um(path: Path) -> tuple[float, float]:
    """Pixel size back from the TIFF resolution tags (µm). For tests and checks."""
    with tifffile.TiffFile(path) as t:
        pg = t.pages[0]
        if pg.tags["ResolutionUnit"].value != 3:
            raise ValueError(f"{path}: ResolutionUnit is not centimetre")
        xn, xd = pg.tags["XResolution"].value
        yn, yd = pg.tags["YResolution"].value
    return UM_PER_CM * xd / xn, UM_PER_CM * yd / yn


def export_micrograph(fld: Field, base: Path, opts: MicrographOptions | None = None, style: Style = DEFAULT,
                      formats: tuple[str, ...] = ("pdf", "svg", "png")) -> list[Path]:
    opts = opts or MicrographOptions()
    fig = new_micrograph_figure(fld, opts)
    rec = draw_micrograph(fig, fld, opts, style)
    return save_figure(fig, Path(base), rec, style, formats)
