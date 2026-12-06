"""Readers for spectrum maps (SamplingRegionType 5) and line scans (SamplingRegionType 2).

Every size (lines, points, channels, frames) comes from the file: maps of 128 x 100, 256 x 200, 512 x 400 and
1024 x 800 pixels occur in one project (docs/FORMAT.md 8). The spectrum cube `SPD` is never read whole by
default: a 1024 x 800 x 1500 cube is 1.2 GB. Window maps, region sums and pixel spectra stream it in row blocks.

Verified facts used here (docs/FORMAT.md 8-9, `tools/survey_maps_lines.py` on MapsSample.edaxh5):
- SPD: (lines, points) of uint8[channels]; channel i of every pixel has the energy of channel i of the map's SPC
  (the cube summed over pixels equals SPC.SpectrumCounts[:channels] exactly, in all 11 maps).
- ROIs/<label>.dat = sum of SPD over channels RoiStartChan..RoiEndChan INCLUSIVE, exactly, in all 11 maps.
- LSD: (1, points) of int32[channels]; summed it equals SPC.SpectrumCounts[:channels]; ROIs/<label> profiles are the
  inclusive window sums; CSV.ElementCounts columns equal those profiles.
- Line REGION X1, Y1, X2, Y2 are fractions of the field width / height: the length they give equals the last
  CSV.Distance (12.2000 um) and (NPoints - 1) x Step.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field
from functools import cached_property
from pathlib import Path
from typing import Iterator

import h5py
import numpy as np

from . import units
from .h5util import read_attrs, read_record

log = logging.getLogger("edspresso.io")

# Block of map rows streamed at a time: at most ~64 MB of uint8 cube per block for any map width / channel count.
_BLOCK_BYTES = 64 * 1024 * 1024
# PHASEOVERLAYDAT colour of pixels that belong to no listed phase in the verified maps (FORMAT.md 8.4)
UNALLOCATED_ARGB = 0xFFFFFFFF


def _a0(obj, key, default=None):
    v = obj.attrs.get(key)
    if v is None:
        return default
    v = np.asarray(v).reshape(-1)
    if v.size != 1:
        return v
    x = v[0]
    if isinstance(x, bytes):
        return x.decode("latin-1")
    return x.item() if isinstance(x, np.generic) else x


def _src(f: h5py.File, path: str) -> str:
    return f"{Path(f.filename).resolve()}::{path}"


def argb(value: int) -> int:
    """Signed int32 colour as stored (e.g. -16744448) -> unsigned 0xAARRGGBB."""
    return int(value) & 0xFFFFFFFF


def argb_to_rgb(value: int) -> tuple[float, float, float]:
    v = argb(value)
    return ((v >> 16) & 255) / 255.0, ((v >> 8) & 255) / 255.0, (v & 255) / 255.0


@dataclass
class ChannelWindowMap:
    """Counts per pixel in an inclusive channel window, as stored by APEX (ROIs/<label>.dat) or recomputed."""

    label: str  # as stored, e.g. 'NaK', 'O K'
    counts: np.ndarray  # int (lines, points), counts per pixel, untouched
    start_channel: int  # inclusive
    end_channel: int  # inclusive
    start_kev: float
    end_kev: float
    origin: str  # 'stored' (APEX ROI map) or 'recomputed from SPD'
    source: str
    color_argb: int | None = None  # APEX ManualRoiColor, display hint only

    @property
    def element(self) -> str:
        """'NaK' -> 'Na', 'O K' -> 'O', 'Au M' -> 'Au' (label minus its trailing line family letter)."""
        s = self.label.replace(" ", "")
        return s[:-1] if len(s) > 1 and s[-1] in "KLMN" else s

    @property
    def family(self) -> str:
        s = self.label.replace(" ", "")
        return s[-1] if len(s) > 1 and s[-1] in "KLMN" else ""


@dataclass
class Phase:
    name: str  # dataset stem, e.g. 'SiK_NaK_O K'
    label: str  # @Label, e.g. 'SiK/NaK/O K'
    color_argb: int
    n_pixels_stored: int  # @NumberOfPoints
    counts: np.ndarray  # phase sum spectrum (SPC.SpectrumCounts of <name>.spc), int32
    live_time_s: float
    ratios: list[tuple[str, int, int, float]]  # (element label, start ch, end ch, Percantage) as stored
    source: str


@dataclass
class MapData:
    """One spectrum map. The cube stays in the file; methods stream it."""

    h5path: str
    n_lines: int  # rows (y)
    n_points: int  # columns (x)
    n_channels: int  # channels per pixel spectrum in SPD (1500 here; the SPC sum spectrum has 4096)
    ev_per_channel: float
    offset_ev: float
    pixel_um_x: float  # MAPIMAGEIPR.MicronsPerPixelX
    pixel_um_y: float
    field_width_um: float
    field_height_um: float
    dwell_us: float  # SPD @PresetDwell per pixel per frame (FORMAT.md 8: unit us, H strong)
    n_frames: int  # SPD @NumberOfFrames
    nominal_live_time_s: float  # SPC.LiveTime = pixels x dwell x frames (not a measured live time, FORMAT.md 8)
    scan_completed: bool  # @IsScanSuccessful == 1
    spd_attrs: dict
    _file: h5py.File = field(repr=False)
    source: str = ""

    # ---- the cube
    @property
    def spd(self) -> h5py.Dataset:
        return self._file[f"{self.h5path}/SPD"]

    @cached_property
    def energy_kev(self) -> np.ndarray:
        return units.energy_axis_kev(self.n_channels, self.ev_per_channel, self.offset_ev)

    def channel_of_kev(self, e_kev: float) -> int:
        return int(round((e_kev * 1000.0 - self.offset_ev) / self.ev_per_channel))

    def row_blocks(self, r0: int = 0, r1: int | None = None) -> Iterator[tuple[int, int]]:
        r1 = self.n_lines if r1 is None else r1
        rows = max(1, _BLOCK_BYTES // max(1, self.n_points * self.n_channels))
        for a in range(r0, r1, rows):
            yield a, min(r1, a + rows)

    def read_block(self, r0: int, r1: int, c0: int = 0, c1: int | None = None) -> np.ndarray:
        """uint8 (r1-r0, c1-c0, n_channels) slice of the cube, as stored."""
        c1 = self.n_points if c1 is None else c1
        return self.spd[r0:r1, c0:c1]

    def pixel_spectrum(self, row: int, col: int) -> np.ndarray:
        """Counts of one pixel, int64 (n_channels,)."""
        if not (0 <= row < self.n_lines and 0 <= col < self.n_points):
            raise IndexError(f"pixel ({row}, {col}) outside the {self.n_lines} x {self.n_points} map")
        return np.asarray(self.spd[row, col], dtype=np.int64)

    def region_spectrum(self, r0: int, r1: int, c0: int, c1: int, mask: np.ndarray | None = None) -> np.ndarray:
        """Summed counts over rows r0..r1-1, cols c0..c1-1 (and optionally a boolean mask of the full map), int64."""
        if not (0 <= r0 < r1 <= self.n_lines and 0 <= c0 < c1 <= self.n_points):
            raise IndexError(f"region rows {r0}:{r1} cols {c0}:{c1} outside the {self.n_lines} x {self.n_points} map")
        total = np.zeros(self.n_channels, dtype=np.int64)
        for a, b in self.row_blocks(r0, r1):
            block = self.read_block(a, b, c0, c1)
            if mask is not None:
                m = mask[a:b, c0:c1]
                total += block[m].sum(axis=0, dtype=np.int64)
            else:
                total += block.sum(axis=(0, 1), dtype=np.int64)
        return total

    def window_map(self, start_channel: int, end_channel: int) -> np.ndarray:
        """Counts per pixel in channels start..end INCLUSIVE (the APEX ROI convention, verified), int64."""
        if not (0 <= start_channel <= end_channel < self.n_channels):
            raise ValueError(f"channel window {start_channel}..{end_channel} outside 0..{self.n_channels - 1}")
        # h5py cannot select inside an array dtype: read whole pixel spectra per row block, then slice channels
        return self.window_maps([(start_channel, end_channel)])[0]

    def window_maps(self, windows: list[tuple[int, int]]) -> list[np.ndarray]:
        """Several inclusive windows in one pass over the cube (one read of each row block)."""
        for s, e in windows:
            if not (0 <= s <= e < self.n_channels):
                raise ValueError(f"channel window {s}..{e} outside 0..{self.n_channels - 1}")
        outs = [np.empty((self.n_lines, self.n_points), dtype=np.int64) for _ in windows]
        for a, b in self.row_blocks():
            block = self.read_block(a, b)
            for out, (s, e) in zip(outs, windows):
                out[a:b] = block[:, :, s:e + 1].sum(axis=2, dtype=np.int64)
        return outs

    def sum_spectrum_from_cube(self) -> np.ndarray:
        return self.region_spectrum(0, self.n_lines, 0, self.n_points)

    def pixel_totals_from_cube(self) -> np.ndarray:
        out = np.empty((self.n_lines, self.n_points), dtype=np.int64)
        for a, b in self.row_blocks():
            out[a:b] = self.read_block(a, b).sum(axis=2, dtype=np.int64)
        return out

    # ---- stored products
    @cached_property
    def element_maps(self) -> list[ChannelWindowMap]:
        """APEX ROI maps (ROIs/<label>.dat), in the order of ROIs@RoiNames."""
        path = f"{self.h5path}/ROIs"
        if path not in self._file:
            return []
        g = self._file[path]
        names = _a0(g, "RoiNames")
        names = [str(n) for n in (names if isinstance(names, np.ndarray) else [names])] if names is not None else []
        keys = [f"{n}.dat" for n in names if f"{n}.dat" in g]
        keys += [k for k in g if k.endswith(".dat") and k not in keys]
        out = []
        for k in keys:
            ds = g[k]
            s, e = int(_a0(ds, "RoiStartChan")), int(_a0(ds, "RoiEndChan"))
            col = _a0(ds, "ManualRoiColor")
            out.append(ChannelWindowMap(
                label=str(_a0(ds, "DataLabel", k[:-4])), counts=ds[()], start_channel=s, end_channel=e,
                start_kev=(self.offset_ev + s * self.ev_per_channel) / 1000.0,
                end_kev=(self.offset_ev + e * self.ev_per_channel) / 1000.0, origin="stored",
                source=_src(self._file, ds.name),
                color_argb=int(str(col), 16) if col not in (None, "") else None))
            log.info("element map %s: %s %s, channels %d..%d", ds.name, ds.shape, ds.dtype, s, e)
        return out

    @cached_property
    def total_counts(self) -> np.ndarray | None:
        """CPS dataset: total counts per pixel (despite its name; FORMAT.md 8.2), float64 as stored."""
        path = f"{self.h5path}/CPS"
        if path not in self._file:
            return None
        data = self._file[path][()]
        log.info("total counts %s: %s %s", path, data.shape, data.dtype)
        return data

    @cached_property
    def electron_image(self) -> np.ndarray | None:
        """MAPIMAGE: the electron image recorded at map resolution, uint8 as stored."""
        path = f"{self.h5path}/MAPIMAGE"
        if path not in self._file:
            return None
        data = self._file[path][()]
        log.info("map image %s: %s %s", path, data.shape, data.dtype)
        return data

    @cached_property
    def phases(self) -> list[Phase]:
        path = f"{self.h5path}/PHASES"
        if path not in self._file:
            return []
        g = self._file[path]
        names = _a0(g, "PhaseNames")
        names = [str(n) for n in (names if isinstance(names, np.ndarray) else [names])] if names is not None else []
        out = []
        for n in names:
            if f"{n}.Ratios" not in g:
                continue
            rds = g[f"{n}.Ratios"]
            rr = rds[()]
            ratios = [(bytes(r["ElementName"]).decode("latin-1").strip(), int(r["StartChannel"]),
                       int(r["EndChannel"]), float(r["Percantage"])) for r in rr]
            spc = read_record(g[f"{n}.spc"]) if f"{n}.spc" in g else {}
            out.append(Phase(
                name=n, label=str(_a0(rds, "Label", n)), color_argb=argb(int(_a0(rds, "Color", 0))),
                n_pixels_stored=int(_a0(rds, "NumberOfPoints", 0)),
                counts=np.asarray(spc.get("SpectrumCounts", np.zeros(0, np.int32))),
                live_time_s=float(spc.get("LiveTime", np.nan)), ratios=ratios, source=_src(self._file, rds.name)))
        log.info("phases %s: %s", path, [p.name for p in out])
        return out

    @cached_property
    def phase_colors(self) -> np.ndarray | None:
        """PHASEOVERLAYDAT as unsigned 0xAARRGGBB per pixel (uint32), or None."""
        path = f"{self.h5path}/PHASEOVERLAYDAT"
        if path not in self._file:
            return None
        data = self._file[path][()]
        log.info("phase overlay %s: %s %s", path, data.shape, data.dtype)
        return data.astype(np.int64).astype(np.uint32)

    def phase_index_map(self) -> tuple[np.ndarray, list[str], list[str]]:
        """Pixel -> index into `phases` by colour; -1 = unallocated (white), -2 = colour of no listed phase.

        Returns (index map int16, notes, unmatched colour strings). Never guesses: a colour is assigned to a phase
        only when exactly one listed phase has it.
        """
        cols = self.phase_colors
        if cols is None:
            return np.full((self.n_lines, self.n_points), -2, np.int16), ["no phase overlay stored"], []
        idx = np.full(cols.shape, -2, dtype=np.int16)
        notes, unmatched = [], []
        by_color: dict[int, list[int]] = {}
        for i, p in enumerate(self.phases):
            by_color.setdefault(p.color_argb, []).append(i)
        for value in np.unique(cols):
            v = int(value)
            hits = by_color.get(v, [])
            if len(hits) == 1:
                idx[cols == value] = hits[0]
            elif v == UNALLOCATED_ARGB:
                idx[cols == value] = -1
            else:
                unmatched.append(f"0x{v:08X} ({int((cols == value).sum())} px)")
        for i, p in enumerate(self.phases):
            n = int((idx == i).sum())
            if p.name != "Unallocated" and n != p.n_pixels_stored:
                notes.append(f"phase {p.label!r}: {n} pixels have its colour, the file says {p.n_pixels_stored}")
        return idx, notes, unmatched


@dataclass
class LineData:
    h5path: str
    spectra: np.ndarray  # int32 (n_points, n_channels), as stored (LSD first axis of length 1 dropped, recorded)
    distance_um: np.ndarray  # CSV.Distance, float32 values as stored
    n_channels: int
    ev_per_channel: float
    offset_ev: float
    x1: float  # REGION, fractions of the field width / height
    y1: float
    x2: float
    y2: float
    field_width_um: float
    field_height_um: float
    step_um: float
    dwell_s: float  # REGION.PresetDwell per point (FORMAT.md 9: s, H strong: LiveTime = points x dwell)
    line_width: float | None  # REGION.LineWidth when HasLineWidth (unit not known)
    profiles: list[ChannelWindowMap]  # 1-D 'maps': counts (n_points,)
    scan_completed: bool
    region: dict
    source: str = ""

    @property
    def n_points(self) -> int:
        return int(self.spectra.shape[0])

    @cached_property
    def energy_kev(self) -> np.ndarray:
        return units.energy_axis_kev(self.n_channels, self.ev_per_channel, self.offset_ev)

    @property
    def start_um(self) -> tuple[float, float]:
        return self.x1 * self.field_width_um, self.y1 * self.field_height_um

    @property
    def end_um(self) -> tuple[float, float]:
        return self.x2 * self.field_width_um, self.y2 * self.field_height_um

    @property
    def length_um(self) -> float:
        (a, b), (c, d) = self.start_um, self.end_um
        return float(np.hypot(c - a, d - b))

    def window_profile(self, start_channel: int, end_channel: int) -> np.ndarray:
        if not (0 <= start_channel <= end_channel < self.n_channels):
            raise ValueError(f"channel window {start_channel}..{end_channel} outside 0..{self.n_channels - 1}")
        return self.spectra[:, start_channel:end_channel + 1].sum(axis=1, dtype=np.int64)


def _field_size_um(field_group: h5py.Group) -> tuple[float, float]:
    p = field_group.get("FOVIMAGECOLLECTIONPARAMS")
    if p is None:
        return float("nan"), float("nan")
    r = read_record(p)
    return float(r["mmFieldWidth"]) * 1000.0, float(r["mmFieldHeight"]) * 1000.0


def read_map(f: h5py.File, h5path: str) -> MapData:
    g = f[h5path]
    spd = g["SPD"]
    n_lines, n_points = (int(x) for x in spd.shape)
    n_channels = int(spd.dtype.shape[0]) if spd.dtype.shape else int(_a0(spd, "NumberofChannels"))
    attrs = {k: v for k, v in read_attrs(spd).items() if k != "Filler"}
    for key, val in (("NumberOfLines", n_lines), ("NumberOfPoints", n_points), ("NumberofChannels", n_channels)):
        if key in attrs and int(attrs[key]) != val:
            log.warning("%s/SPD: @%s = %s but the dataset says %d; using the dataset", h5path, key, attrs[key], val)
    spc = read_record(g["SPC"])
    ipr = read_record(g["MAPIMAGEIPR"]) if "MAPIMAGEIPR" in g else {}
    fw, fh = _field_size_um(g.parent)
    m = MapData(
        h5path=h5path, n_lines=n_lines, n_points=n_points, n_channels=n_channels,
        ev_per_channel=float(spc["evPch"]), offset_ev=float(spc["eVOffset"]),
        pixel_um_x=float(ipr.get("MicronsPerPixelX", np.nan)), pixel_um_y=float(ipr.get("MicronsPerPixelY", np.nan)),
        field_width_um=fw, field_height_um=fh,
        dwell_us=float(attrs.get("PresetDwell", np.nan)), n_frames=int(attrs.get("NumberOfFrames", 0)),
        nominal_live_time_s=float(spc["LiveTime"]), scan_completed=int(_a0(g, "IsScanSuccessful", 0)) == 1,
        spd_attrs=attrs, _file=f, source=_src(f, spd.name))
    log.info("map %s: SPD %d x %d pixels x %d channels (%s per channel, chunks %s), %d frames, dwell %s, "
             "%.6f x %.6f um/px", h5path, n_lines, n_points, n_channels, spd.dtype.base, spd.chunks, m.n_frames,
             m.dwell_us, m.pixel_um_x, m.pixel_um_y)
    return m


def read_line(f: h5py.File, h5path: str) -> LineData:
    g = f[h5path]
    lsd = g["LSD"]
    raw = lsd[()]
    if raw.ndim != 3 or raw.shape[0] != 1:
        raise ValueError(f"{h5path}/LSD: expected (1, points, channels) after expanding, got {raw.shape}")
    spectra = raw[0]  # the leading axis of length 1 (NumberOfLines = 1) is dropped: a view, no data change
    spc = read_record(g["SPC"])
    reg = read_record(g["REGION"])
    csv = g["CSV"][()] if "CSV" in g else None
    distance = np.asarray(csv["Distance"]) if csv is not None else \
        np.arange(spectra.shape[0], dtype=np.float64) * float(reg["Step"])
    fw, fh = _field_size_um(g.parent)
    profiles = []
    if "ROIs" in g:
        rg = g["ROIs"]
        names = _a0(rg, "RoiNames")
        names = [str(n) for n in (names if isinstance(names, np.ndarray) else [names])] if names is not None else []
        for n in names + [k for k in rg if k not in names]:
            if n not in rg:
                continue
            ds = rg[n]
            s, e = int(_a0(ds, "RoiStartChannel")), int(_a0(ds, "RoiEndChannel"))
            col = _a0(ds, "ManualRoiColor")
            ev, off = float(spc["evPch"]), float(spc["eVOffset"])
            profiles.append(ChannelWindowMap(
                label=str(_a0(ds, "DataLabel", n)), counts=ds[()], start_channel=s, end_channel=e,
                start_kev=(off + s * ev) / 1000.0, end_kev=(off + e * ev) / 1000.0, origin="stored",
                source=_src(f, ds.name), color_argb=int(str(col), 16) if col not in (None, "") else None))
    line = LineData(
        h5path=h5path, spectra=spectra, distance_um=distance, n_channels=int(spectra.shape[1]),
        ev_per_channel=float(spc["evPch"]), offset_ev=float(spc["eVOffset"]),
        x1=float(reg["X1"]), y1=float(reg["Y1"]), x2=float(reg["X2"]), y2=float(reg["Y2"]),
        field_width_um=fw, field_height_um=fh, step_um=float(reg["Step"]), dwell_s=float(reg["PresetDwell"]),
        line_width=float(reg["LineWidth"]) if int(reg.get("HasLineWidth", 0)) else None,
        profiles=profiles, scan_completed=int(_a0(g, "IsScanSuccessful", 0)) == 1, region=reg,
        source=_src(f, lsd.name))
    log.info("line %s: LSD %s -> spectra %s %s, %d profiles, %.4f um from (%.4f, %.4f) to (%.4f, %.4f) um",
             h5path, raw.shape, spectra.shape, spectra.dtype, len(profiles), line.length_um, *line.start_um,
             *line.end_um)
    return line
