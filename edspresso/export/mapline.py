"""Map and line-scan exports.

Maps: every stored element map, the total counts and the electron image as raw TIFF (array as stored, pixel size in
the resolution tags, JSON in ImageDescription + a sidecar), a CSV of the per-element totals, and the figure.
Optionally the whole spectrum cube as a .npy (uint8, (lines, points, channels), as stored) for other software.
Lines: one CSV with distance + every profile, one CSV of all point spectra (points x channels), and the figure.
"""

from __future__ import annotations

import csv
import json
import logging
from pathlib import Path

import numpy as np
import tifffile

from .. import APP_NAME, __version__
from ..core.metadata import jsonable, provenance
from ..io.mapline import LineData, MapData
from ..plot.mapline import (LineFigureOptions, MapFigureOptions, draw_line_figure, draw_map_figure,
                            new_line_figure, new_map_figure)
from ..plot.style import DEFAULT, Style
from .figures import save_figure
from .paths import safe_name

log = logging.getLogger("edspresso.export")
UM_PER_CM = 1e4


def write_array_tiff(data: np.ndarray, path: Path, pixel_um_x: float, pixel_um_y: float, meta: dict) -> list[Path]:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    full = jsonable({**provenance(), "shape": list(data.shape), "dtype": str(data.dtype), "pixel_um_x": pixel_um_x,
                     "pixel_um_y": pixel_um_y, "resolution_tags": "XResolution/YResolution = pixels per cm",
                     "processing": [], "note": "array as stored in the .edaxh5 file", **meta})
    tifffile.imwrite(path, data, resolution=(UM_PER_CM / pixel_um_x, UM_PER_CM / pixel_um_y),
                     resolutionunit="CENTIMETER", description=json.dumps(full, ensure_ascii=True),
                     software=f"{APP_NAME} {__version__}", photometric="minisblack", metadata=None)
    side = path.with_suffix(".json")
    side.write_text(json.dumps(full, indent=2, ensure_ascii=False), encoding="utf-8")
    log.info("wrote %s (%s %s) and %s", path, data.shape, data.dtype, side.name)
    return [path, side]


def export_map(m: MapData, out_dir: Path, stem: str, opts: MapFigureOptions | None = None, style: Style = DEFAULT,
               cube_npy: bool = False) -> list[Path]:
    out_dir = Path(out_dir)
    written = []
    px, py = m.pixel_um_x, m.pixel_um_y
    for e in m.element_maps:
        written += write_array_tiff(e.counts, out_dir / f"{stem}_{safe_name(e.label)}.tif", px, py, {
            "source": e.source, "quantity": "counts per pixel in an energy window",
            "channels_inclusive": [e.start_channel, e.end_channel], "kev": [e.start_kev, e.end_kev],
            "origin": e.origin})
    if m.total_counts is not None:
        written += write_array_tiff(m.total_counts, out_dir / f"{stem}_all_channels.tif", px, py, {
            "source": f"{m.source.rsplit('::', 1)[0]}::{m.h5path}/CPS",
            "quantity": "total counts per pixel (dataset named CPS; FORMAT.md 8)"})
    if m.electron_image is not None:
        written += write_array_tiff(m.electron_image, out_dir / f"{stem}_electron_image.tif", px, py, {
            "source": f"{m.source.rsplit('::', 1)[0]}::{m.h5path}/MAPIMAGE", "quantity": "grey level"})
    table = out_dir / f"{stem}_element_totals.csv"
    table.parent.mkdir(parents=True, exist_ok=True)
    with table.open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["# source", m.source])
        w.writerow(["# map", f"{m.n_points} x {m.n_lines} pixels", f"{px} x {py} um/px", f"{m.n_frames} frames",
                    f"dwell {m.dwell_us} us"])
        w.writerow(["label", "start_channel", "end_channel", "start_kev", "end_kev", "total_counts",
                    "mean_counts_per_pixel", "max_counts_per_pixel"])
        for e in m.element_maps:
            w.writerow([e.label, e.start_channel, e.end_channel, f"{e.start_kev:.3f}", f"{e.end_kev:.3f}",
                        int(e.counts.sum()), f"{float(e.counts.mean()):.6g}", int(e.counts.max())])
    written.append(table)
    log.info("wrote %s", table)
    if cube_npy:
        npy = out_dir / f"{stem}_cube_uint8_lines_points_channels.npy"
        arr = np.lib.format.open_memmap(npy, mode="w+", dtype=np.uint8, shape=(m.n_lines, m.n_points, m.n_channels))
        for a, b in m.row_blocks():
            arr[a:b] = m.read_block(a, b)
        arr.flush()
        del arr
        written.append(npy)
        log.info("wrote %s (%d x %d x %d uint8)", npy, m.n_lines, m.n_points, m.n_channels)
    opts = opts or MapFigureOptions()
    fig = new_map_figure(m, opts)
    rec = draw_map_figure(fig, m, opts, style)
    written += save_figure(fig, out_dir / f"{stem}_maps", rec, style)
    return written


def export_line(ln: LineData, out_dir: Path, stem: str, opts: LineFigureOptions | None = None,
                style: Style = DEFAULT) -> list[Path]:
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    written = []
    prof = out_dir / f"{stem}_profiles.csv"
    with prof.open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["# source", ln.source])
        w.writerow(["# line", f"from ({ln.start_um[0]:.4f}, {ln.start_um[1]:.4f}) um to ({ln.end_um[0]:.4f}, "
                    f"{ln.end_um[1]:.4f}) um of the field", f"{ln.n_points} points", f"step {ln.step_um} um",
                    f"dwell {ln.dwell_s} s per point"])
        w.writerow(["# windows (inclusive channels)"] + [f"{p.label}: {p.start_channel}-{p.end_channel} "
                                                        f"({p.start_kev:.2f}-{p.end_kev:.2f} keV)" for p in ln.profiles])
        w.writerow(["point", "distance_um"] + [f"{p.label} (counts)" for p in ln.profiles])
        for i in range(ln.n_points):
            w.writerow([i + 1, f"{float(ln.distance_um[i]):.6g}"] + [int(p.counts[i]) for p in ln.profiles])
    written.append(prof)
    spec = out_dir / f"{stem}_point_spectra.csv"
    with spec.open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["# source", ln.source, "rows = points along the line, columns = channels (counts)"])
        w.writerow(["distance_um \\ energy_kev"] + [f"{e:.3f}" for e in ln.energy_kev])
        for i in range(ln.n_points):
            w.writerow([f"{float(ln.distance_um[i]):.6g}"] + ln.spectra[i].tolist())
    written.append(spec)
    for p in written:
        log.info("wrote %s", p)
    opts = opts or LineFigureOptions()
    fig = new_line_figure(ln, opts)
    rec = draw_line_figure(fig, ln, opts, style)
    written += save_figure(fig, out_dir / f"{stem}_profiles", rec, style)
    return written
