"""Dataclass tree for an .edaxh5 project: Project -> Specimen -> Field -> Analysis.

Datasets are read lazily on first access and cached. Every group keeps the HDF5 paths of
children the reader does not know ("extras"), so nothing in the file is hidden.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field
from datetime import datetime
from functools import cached_property
from pathlib import Path
from typing import Any

import h5py
import numpy as np

from . import units
from .elements import symbol
from .h5util import RawNode, describe, read_record, read_records

log = logging.getLogger("edspresso.io")

# SamplingRegionType codes verified so far (FORMAT.md 5, 7). Others are shown as "type <n>".
# 4 covers both Full Area and Selected Area: the REGION rectangle tells them apart (`Analysis.kind`).
SAMPLING_REGION_TYPES = {1: "Spot", 2: "Line scan", 4: "Area", 5: "Map"}
FULL_REGION = (0.0, 0.0, 1.0, 1.0)
# A quant record whose weight values sum to 100 within this is in percent (FORMAT.md 5); fractions sum to 1.
PERCENT_SUM_TOLERANCE = 1e-3
# Group attribute written by a rename (io/rename.py): the name the item had before. A fixed name of the files
# written so far (docs/FORMAT.md 2): never derive it from the application name.
ORIGINAL_NAME_ATTR = "EDSPRESSO_OriginalName"


def name_text(value: Any) -> str:
    """A name attribute as text (a fixed-length string attribute is read as bytes)."""
    if isinstance(value, bytes):
        try:
            return value.decode("utf-8")
        except UnicodeDecodeError:
            return value.decode("latin-1")
    return str(value)


def _ts(attrs: dict[str, Any], key: str = "TimeStamp") -> datetime | None:
    v = attrs.get(key)
    return units.ticks_to_datetime(v) if isinstance(v, int) and v > 0 else None


@dataclass(eq=False)
class Node:
    name: str
    h5path: str
    attrs: dict[str, Any]
    _file: h5py.File = field(repr=False)
    extras: list[str] = field(default_factory=list)

    @property
    def stored_name(self) -> str:
        """The name now in the file (attribute Name, else the group's own name). `name` is the same, unless the
        file could not be written when the user renamed the item (Project panel > Rename): that name is kept in
        the app only (gui/names.py)."""
        return name_text(self.attrs.get("Name", self.h5path.rsplit("/", 1)[-1]))

    @property
    def original_name(self) -> str | None:
        """The name the item had before it was first renamed in the file (attribute EDSPRESSO_OriginalName, written
        by io/rename.py); None when the file never was renamed."""
        v = self.attrs.get(ORIGINAL_NAME_ATTR)
        return None if v is None else name_text(v)

    @property
    def group_type(self) -> int | None:
        return self.attrs.get("GroupType")

    @property
    def timestamp(self) -> datetime | None:
        return _ts(self.attrs)

    def raw(self, child: str | None = None) -> RawNode:
        return describe(self._file, self.h5path if child is None else f"{self.h5path}/{child}")

    def _record(self, name: str) -> dict[str, Any] | None:
        path = f"{self.h5path}/{name}"
        return read_record(self._file[path]) if path in self._file else None


@dataclass
class FovImage:
    data: np.ndarray  # raw array as stored, (rows, cols), untouched
    detector: str
    pixel_um_x: float
    pixel_um_y: float
    field_width_mm: float
    field_height_mm: float
    source: str

    @property
    def shape(self) -> tuple[int, ...]:
        return tuple(self.data.shape)


@dataclass
class Spectrum:
    counts: np.ndarray  # int32 (n,), as stored
    energy_kev: np.ndarray  # float64 (n,)
    ev_per_channel: float
    offset_ev: float
    live_time_s: float
    preset_value_s: float  # real-time preset (FORMAT.md 5: hypothesis, strong)
    count_rate_kcps: float
    dead_time_recorded: float | None  # None: SPC.DeadTime == 0 means not recorded
    hv_kv: float
    wd_mm: float
    takeoff_deg: float
    elevation_deg: float
    resolution_ev: float
    collect_time: datetime | None
    z_identified: list[int]
    peak_ids: list[tuple[int, str, float]]  # (Z, line family, energy keV) from EDAX auto peak-ID
    header: dict[str, Any]  # every SPC field except SpectrumCounts
    source: str
    label: str = ""

    @property
    def n_channels(self) -> int:
        return int(self.counts.shape[0])

    @property
    def elements(self) -> list[str]:
        return [symbol(z) for z in self.z_identified]


@dataclass
class QuantResult:
    z: np.ndarray
    shell: list[str]
    net_cps: np.ndarray  # NetIntensities (counts per live second, FORMAT.md 5: H strong)
    net_rel_err: np.ndarray  # IntensityErrors, relative 1 sigma
    wt_frac: np.ndarray  # WeightFractions
    wt_rel_unc: np.ndarray  # Uncertainities (sic), relative
    bg_windows_kev: list[tuple[float, float]]
    raw: dict[str, Any]
    source: str
    processing: list[str] = field(default_factory=list)  # conversions applied to the stored values (shown in GUI)
    # compounds typed as not measured (Composition tab): {Z of their element: (formula, wt fraction of the sample)}
    entered: dict[int, tuple[str, float]] = field(default_factory=dict)

    @property
    def symbols(self) -> list[str]:
        return [symbol(z) for z in self.z]


@dataclass(eq=False)
class Analysis(Node):
    KNOWN = ("HOSTPARAMS", "REGION", "SPC", "SPCXML",
             # maps (FORMAT.md 8)
             "SPD", "CPS", "ROIs", "PHASES", "MAPIMAGE", "MAPIMAGECOLLECTIONPARAMS", "MAPIMAGEIPR",
             "ELEMENTOVRLAYIMGCOLLECTIONPARAMS", "PHASEOVERLAYDAT", "PHASEOVERLAYIMG", "PHASEOVERLAYIPR",
             "PHASEOVRLAYIMGCOLLECTIONPARAMS",
             # line scans (FORMAT.md 9)
             "LSD", "CSV", "IPR", "LINEIMAGE", "LINEMAPIMAGECOLLECTIONPARAMS")
    field_name: str | None = None  # the field's name when it is not its group's key (renamed); None = the key

    @property
    def sampling_region_type(self) -> int | None:
        return self.attrs.get("SamplingRegionType")

    @property
    def is_map(self) -> bool:
        return f"{self.h5path}/SPD" in self._file

    @property
    def is_line(self) -> bool:
        return f"{self.h5path}/LSD" in self._file

    @property
    def kind(self) -> str:
        t = self.sampling_region_type
        if t == 4:
            r = self.region or {}
            rect = tuple(float(r.get(k, -1)) for k in ("X", "Y", "Width", "Height"))
            return "Full Area" if rect == FULL_REGION else "Selected Area"
        return SAMPLING_REGION_TYPES.get(t, f"type {t}")

    @property
    def region_um(self) -> dict[str, float] | None:
        """REGION in micrometres of the field (fractions x field size; FORMAT.md 7: H strong for areas and spots,
        V for line scans). Keys: x, y (spot); x, y, width, height (area); x1, y1, x2, y2 (line)."""
        r = self.region
        parent = self._file[self.h5path].parent
        if not r or "FOVIMAGECOLLECTIONPARAMS" not in parent:
            return None
        p = read_record(parent["FOVIMAGECOLLECTIONPARAMS"])
        fw, fh = float(p["mmFieldWidth"]) * 1000.0, float(p["mmFieldHeight"]) * 1000.0
        if "X1" in r:
            return {"x1": r["X1"] * fw, "y1": r["Y1"] * fh, "x2": r["X2"] * fw, "y2": r["Y2"] * fh}
        out = {"x": r["X"] * fw, "y": r["Y"] * fh}
        if "Width" in r:
            out.update(width=r["Width"] * fw, height=r["Height"] * fh)
        return out

    @cached_property
    def map_data(self):
        """MapData for a spectrum map (lazy cube), else None."""
        if not self.is_map:
            return None
        from .mapline import read_map
        return read_map(self._file, self.h5path)

    @cached_property
    def line_data(self):
        """LineData for a line scan, else None."""
        if not self.is_line:
            return None
        from .mapline import read_line
        return read_line(self._file, self.h5path)

    @property
    def scan_end(self) -> datetime | None:
        return _ts(self.attrs, "ScanEndTime")

    @cached_property
    def host(self) -> dict[str, Any] | None:
        return self._record("HOSTPARAMS")

    @cached_property
    def region(self) -> dict[str, Any] | None:
        return self._record("REGION")

    @cached_property
    def spc_header(self) -> dict[str, Any] | None:
        rec = self._record("SPC")
        if rec is not None:
            rec = {k: v for k, v in rec.items() if k != "SpectrumCounts"}
        return rec

    @cached_property
    def spectrum(self) -> Spectrum | None:
        path = f"{self.h5path}/SPC"
        if path not in self._file:
            return None
        rec = read_record(self._file[path])
        n = int(rec["NumberOfPoints"])
        counts = np.asarray(rec["SpectrumCounts"])
        if counts.shape[0] != n:
            log.warning("%s: NumberOfPoints=%d but SpectrumCounts has %d channels; using the array length",
                        path, n, counts.shape[0])
        ev = float(rec["evPch"])
        off = float(rec["eVOffset"])
        energy = units.energy_axis_kev(counts.shape[0], ev, off)
        nid = int(rec["NumOfPeakIdElements"])
        peak_ids = [(int(z), units.peakid_line_name(l), float(e)) for z, l, e in
                    zip(rec["AtomicNumberOfPeakIds"][:nid], rec["LineNumberOfPeakIds"][:nid], rec["EnergyOfPeakIds"][:nid])]
        nz = int(rec["NumberofZElements"])
        dt = float(rec["DeadTime"])
        header = {k: v for k, v in rec.items() if k != "SpectrumCounts"}
        spec = Spectrum(
            counts=counts, energy_kev=energy, ev_per_channel=ev, offset_ev=off,
            live_time_s=float(rec["LiveTime"]), preset_value_s=float(rec["PresetValue"]),
            count_rate_kcps=float(rec["CountRate"]), dead_time_recorded=None if dt == 0 else dt,
            hv_kv=float(rec["KV"]), wd_mm=units.wd_raw_to_mm(rec["WorkingDistance"]),
            takeoff_deg=float(rec["TakeOffAngle"]), elevation_deg=float(rec["ElevationAngle"]),
            resolution_ev=float(rec["DetectorResoultion"]),
            collect_time=units.ticks_to_datetime(rec["CollectDateTime"]) if rec["CollectDateTime"] > 0 else None,
            z_identified=[int(z) for z in rec["ZAtoms"][:nz]], peak_ids=peak_ids, header=header,
            source=f"{Path(self._file.filename).resolve()}::{path}", label=self.label,
        )
        log.info("spectrum %s: counts %s %s, %.3f..%.3f keV, live time %.3f s",
                 path, counts.shape, counts.dtype, energy[0], energy[-1], spec.live_time_s)
        return spec

    @cached_property
    def quant(self) -> QuantResult | None:
        path = f"{self.h5path}/SPCXML"
        if path not in self._file:
            return None
        rec = read_record(self._file[path])
        n = int(rec["NumberofPeakStrips"])
        nb = int(rec["NumberOfBackGroundRegions"])
        wt = np.asarray(rec["WeightFractions"][:n], dtype=np.float64)
        net = np.asarray(rec["NetIntensities"][:n], dtype=np.float64)
        processing = []
        # Some map quant records store weight PERCENT (sum exactly 100) and net intensities in counts; verified on
        # a real project against an APEX report of the same map (FORMAT.md 5, "Two quant conventions").
        if n and abs(float(wt.sum()) - 100.0) < PERCENT_SUM_TOLERANCE:
            wt = wt / 100.0
            processing.append(f"WeightFractions stored as percent (sum {float(rec['WeightFractions'][:n].sum()):.4f}):"
                              " divided by 100")
            lt = float(self.spc_header.get("LiveTime", 0.0)) if self.spc_header else 0.0
            if lt > 0:
                net = net / lt
                processing.append(f"NetIntensities stored as counts in this convention: divided by the live time "
                                  f"{lt:g} s to give counts per second (FORMAT.md 5: hypothesis, strong)")
        q = QuantResult(
            z=np.asarray(rec["Atoms"][:n], dtype=int),
            shell=[units.shell_name(s) for s in rec["Shells"][:n]],
            net_cps=net,
            net_rel_err=np.asarray(rec["IntensityErrors"][:n], dtype=np.float64),
            wt_frac=wt,
            wt_rel_unc=np.asarray(rec["Uncertainities"][:n], dtype=np.float64),
            bg_windows_kev=[(float(a), float(b)) for a, b in zip(rec["StartEnergy"][:nb], rec["EndEnergy"][:nb])],
            raw=rec, source=f"{Path(self._file.filename).resolve()}::{path}", processing=processing,
        )
        log.info("quant %s: %d elements, %d background windows%s", path, n, nb,
                 f"; {'; '.join(processing)}" if processing else "")
        return q

    @property
    def parent_name(self) -> str:
        """Name of the analysis's field: the one it was renamed to (in the file or in the app), else the key of
        the field group (the same as its Name in every file seen that was not renamed, docs/FORMAT.md 2)."""
        return self.field_name or self.h5path.rsplit("/", 2)[-2]

    @property
    def label(self) -> str:
        """Display label: '<field> / <analysis>' from group Name attributes (SPC strings are truncated)."""
        return f"{self.parent_name} / {self.name}"


@dataclass(eq=False)
class Field(Node):
    analyses: list[Analysis] = field(default_factory=list)
    KNOWN = ("FOVIMAGE", "FOVIMAGECOLLECTIONPARAMS", "FOVIPR", "HOSTPARAMS")

    @cached_property
    def image_params(self) -> dict[str, Any] | None:
        return self._record("FOVIMAGECOLLECTIONPARAMS")

    @cached_property
    def ipr(self) -> dict[str, Any] | None:
        return self._record("FOVIPR")

    @cached_property
    def host(self) -> dict[str, Any] | None:
        return self._record("HOSTPARAMS")

    @property
    def image_shape(self) -> tuple[int, ...] | None:
        path = f"{self.h5path}/FOVIMAGE"
        return tuple(self._file[path].shape) if path in self._file else None

    @cached_property
    def image(self) -> FovImage | None:
        """The field's first electron image (FOVIMAGE): see images for every detector."""
        return self.images[0] if self.images else None

    def image_for(self, detector: str | None) -> FovImage | None:
        """The image of one detector (its label as in images), else the first image."""
        if detector:
            for im in self.images:
                if im.detector == detector:
                    return im
        return self.image

    @cached_property
    def images(self) -> list[FovImage]:
        """Every electron image of the field, one per detector (SE, BSE, ...), FOVIMAGE first.

        Found by name: every integer dataset of the field group whose name contains IMAGE (not its PARAMS/IPR records),
        2-D, or 3-D with one plane per record of its collection parameters. Detector label = DetectorLabel of the
        matching <name with IMAGE -> IMAGECOLLECTIONPARAMS> record (else the dataset name). Only FOVIMAGE (SE1) is
        verified on real files (docs/FORMAT.md); the other layouts are read the same way, unverified.
        """
        if self.h5path not in self._file:
            return []
        g = self._file[self.h5path]
        names = [k for k, d in g.items() if isinstance(d, h5py.Dataset) and "IMAGE" in k
                 and "PARAMS" not in k and "IPR" not in k and d.dtype.kind in "ui" and d.ndim in (2, 3)]
        names.sort(key=lambda k: (k != "FOVIMAGE", k))
        ipr = self.ipr or {}
        main_cols = None
        out: list[FovImage] = []
        root = Path(self._file.filename).resolve()
        for name in names:
            ds = g[name]
            pname = name.replace("IMAGE", "IMAGECOLLECTIONPARAMS", 1)
            if pname in g and g[pname].dtype.names is not None:
                records = read_records(g[pname])
            elif name == "FOVIMAGE" and self.image_params is not None:
                records = [self.image_params]
            else:
                records = [{}]
            data = ds[()]
            if data.ndim == 3:
                n = len(records)
                if data.shape[0] == n or (n == 1 and data.shape[0] <= 8 and data.shape[-1] > 8):
                    planes = [(data[i], f"[{i}]") for i in range(data.shape[0])]
                elif data.shape[-1] == n:
                    planes = [(data[..., i], f"[..., {i}]") for i in range(data.shape[-1])]
                else:
                    log.info("image %s/%s: 3-D %s with %d parameter records, not read", self.h5path, name,
                             data.shape, n)
                    continue
            else:
                planes = [(data, "")]
            for i, (plane, sel) in enumerate(planes):
                params = records[i] if i < len(records) else records[-1]
                det = params.get("DetectorLabel", b"") or ds.attrs.get("DetectorLabel", b"")
                det = det.decode("latin-1") if isinstance(det, bytes) else str(det)
                det = det.split("\x00")[0].strip() or (name if not sel else f"{name}{sel}")
                taken = {im.detector for im in out}
                label, k = det, 2
                while label in taken:
                    label, k = f"{det} ({k})", k + 1
                px, py = float(ipr.get("MicronsPerPixelX", np.nan)), float(ipr.get("MicronsPerPixelY", np.nan))
                if main_cols is None:
                    main_cols, main_rows = plane.shape[1], plane.shape[0]
                elif plane.shape != (main_rows, main_cols):  # same field, another raster: scale the pixel size
                    px, py = px * main_cols / plane.shape[1], py * main_rows / plane.shape[0]
                img = FovImage(
                    data=plane, detector=label, pixel_um_x=px, pixel_um_y=py,
                    field_width_mm=float(params.get("mmFieldWidth", np.nan)),
                    field_height_mm=float(params.get("mmFieldHeight", np.nan)),
                    source=f"{root}::{self.h5path}/{name}{sel}")
                log.info("image %s/%s%s: %s %s, detector %s, %.6f x %.6f um/px", self.h5path, name, sel,
                         plane.shape, plane.dtype, img.detector, img.pixel_um_x, img.pixel_um_y)
                out.append(img)
        return out


@dataclass(eq=False)
class Specimen(Node):
    fields: list[Field] = field(default_factory=list)


@dataclass(eq=False)
class Project(Node):
    path: Path = Path()
    specimens: list[Specimen] = field(default_factory=list)
    root_extras: list[str] = field(default_factory=list)

    @property
    def product_version(self) -> str | None:
        return self.attrs.get("PRODUCT_VERSION")

    def iter_fields(self):
        for s in self.specimens:
            for f in s.fields:
                yield s, f

    def iter_analyses(self):
        for s in self.specimens:
            for f in s.fields:
                for a in f.analyses:
                    yield s, f, a

    def find(self, h5path: str) -> Node | None:
        if self.h5path == h5path:
            return self
        for s in self.specimens:
            if s.h5path == h5path:
                return s
            for f in s.fields:
                if f.h5path == h5path:
                    return f
                for a in f.analyses:
                    if a.h5path == h5path:
                        return a
        return None

    def close(self) -> None:
        if self._file.id.valid:
            self._file.close()
            log.info("closed %s", self.path)

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()
