"""Image geometry and display settings. GUI-independent.

Two kinds of settings, kept apart:
- Display levels (black, white, gamma): change only how values map to grey on screen / in a
  figure. The array is never changed, and the raw TIFF export never sees them.
- Geometry (crop, then 90-degree rotation): returns a numpy view of the raw array (values and dtype
  unchanged, only the selection and orientation), and is recorded in every output that uses it.

Coordinates: pixel-edge coordinates in raw pixels, x = column (0 = left edge), y = row (0 = top
edge; FORMAT.md 4: row 0 = top, H). A pixel (r, c) covers x in [c, c+1), y in [r, r+1).
"""

from __future__ import annotations

import math
from dataclasses import asdict, dataclass

import numpy as np

from ..io.model import Analysis, FovImage

ROTATIONS = (0, 90, 180, 270)  # counter-clockwise, numpy.rot90 convention


@dataclass
class DisplayLevels:
    """Display mapping: shown = ((x - black) / (white - black)) ** gamma, limited to [0, 1] for display.

    gamma > 1 darkens mid-tones, gamma < 1 brightens them. None = the stored dtype's full range.
    """

    black: float | None = None
    white: float | None = None
    gamma: float = 1.0

    def resolved(self, data: np.ndarray) -> tuple[float, float]:
        lo, hi = dtype_range(data)
        black = lo if self.black is None else float(self.black)
        white = hi if self.white is None else float(self.white)
        if not white > black:
            raise ValueError(f"white level ({white:g}) must be above black level ({black:g})")
        if not self.gamma > 0:
            raise ValueError(f"gamma must be > 0, got {self.gamma:g}")
        return black, white

    def record(self, data: np.ndarray) -> dict:
        black, white = self.resolved(data)
        lo, hi = dtype_range(data)
        n_below = int(np.count_nonzero(data < black))
        n_above = int(np.count_nonzero(data > white))
        return {"step": "display_levels", "display_only": True, "black": black, "white": white, "gamma": self.gamma,
                "identity": black == lo and white == hi and self.gamma == 1.0,
                "pixels_shown_black_below_level": n_below, "pixels_shown_white_above_level": n_above,
                "note": "shown = ((x - black)/(white - black))**gamma, limited to 0..1 on screen only; data unchanged"}


def dtype_range(data: np.ndarray) -> tuple[float, float]:
    if np.issubdtype(data.dtype, np.integer):
        info = np.iinfo(data.dtype)
        return float(info.min), float(info.max)
    return float(np.nanmin(data)), float(np.nanmax(data))


def auto_levels(data: np.ndarray, lo_pct: float = 0.1, hi_pct: float = 99.9) -> DisplayLevels:
    """Display levels at the given percentiles of the stored values (display only)."""
    lo, hi = np.percentile(data, [lo_pct, hi_pct])
    if hi <= lo:
        lo, hi = dtype_range(data)
    return DisplayLevels(float(lo), float(hi), 1.0)


def saturation(data: np.ndarray) -> dict:
    """Pixels at the dtype limits (possible clipping at acquisition). Integer images only."""
    if not np.issubdtype(data.dtype, np.integer):
        return {}
    lo, hi = dtype_range(data)
    return {"dtype_min": lo, "dtype_max": hi, "n_at_min": int(np.count_nonzero(data == lo)),
            "n_at_max": int(np.count_nonzero(data == hi)), "n_pixels": int(data.size)}


@dataclass
class Geometry:
    """Crop (raw pixel indices, half-open: rows r0:r1, cols c0:c1), then rotate (degrees counter-clockwise)."""

    crop: tuple[int, int, int, int] | None = None  # (r0, r1, c0, c1)
    rotation_deg: int = 0

    def __post_init__(self):
        if self.rotation_deg % 360 not in ROTATIONS:
            raise ValueError(f"rotation must be a multiple of 90 degrees, got {self.rotation_deg}")
        self.rotation_deg %= 360
        if self.crop is not None:
            self.crop = tuple(int(v) for v in self.crop)

    def rotated(self, quarter_turns_ccw: int) -> "Geometry":
        return Geometry(self.crop, (self.rotation_deg + 90 * quarter_turns_ccw) % 360)

    def crop_bounds(self, shape: tuple[int, ...]) -> tuple[int, int, int, int]:
        rows, cols = shape[:2]
        if self.crop is None:
            return 0, rows, 0, cols
        r0, r1, c0, c1 = self.crop
        if not (0 <= r0 < r1 <= rows and 0 <= c0 < c1 <= cols):
            raise ValueError(f"crop rows {r0}:{r1}, cols {c0}:{c1} outside the image ({rows} x {cols})")
        return r0, r1, c0, c1

    def records(self, shape: tuple[int, ...]) -> list[dict]:
        out = []
        r0, r1, c0, c1 = self.crop_bounds(shape)
        if (r0, r1, c0, c1) != (0, shape[0], 0, shape[1]):
            out.append({"step": "crop", "rows": [r0, r1], "cols": [c0, c1],
                        "units": "raw pixel indices, half-open (r0:r1, c0:c1)", "values_changed": False})
        if self.rotation_deg:
            out.append({"step": "rotate", "degrees_ccw": self.rotation_deg, "method": "numpy.rot90 (exact, no interpolation)",
                        "values_changed": False})
        return out


@dataclass
class ImageView:
    """What is drawn: a view of the raw array (no copy, no value change) and the matching pixel sizes."""

    data: np.ndarray
    pixel_um_x: float  # along displayed columns
    pixel_um_y: float  # along displayed rows
    geometry: Geometry
    raw_shape: tuple[int, ...]
    processing: list[dict]

    @property
    def width_um(self) -> float:
        return self.data.shape[1] * self.pixel_um_x

    @property
    def height_um(self) -> float:
        return self.data.shape[0] * self.pixel_um_y


def apply_geometry(img: FovImage, geom: Geometry | None = None) -> ImageView:
    geom = geom or Geometry()
    r0, r1, c0, c1 = geom.crop_bounds(img.data.shape)
    k = geom.rotation_deg // 90
    view = np.rot90(img.data[r0:r1, c0:c1], k)
    px_x, px_y = (img.pixel_um_y, img.pixel_um_x) if k % 2 else (img.pixel_um_x, img.pixel_um_y)
    return ImageView(view, px_x, px_y, geom, tuple(img.data.shape), geom.records(img.data.shape))


def raw_to_view_xy(x, y, raw_shape: tuple[int, ...], geom: Geometry):
    """Raw pixel-edge coordinates -> displayed pixel-edge coordinates (crop, then rotation)."""
    r0, r1, c0, c1 = geom.crop_bounds(raw_shape)
    x = np.asarray(x, dtype=float) - c0
    y = np.asarray(y, dtype=float) - r0
    w, h = c1 - c0, r1 - r0
    k = geom.rotation_deg // 90
    if k == 0:
        return x, y
    if k == 1:  # numpy.rot90 counter-clockwise: new[i, j] = old[j, w-1-i]
        return y, w - x
    if k == 2:
        return w - x, h - y
    return h - y, x


def view_to_raw_xy(xv, yv, raw_shape: tuple[int, ...], geom: Geometry):
    """Inverse of raw_to_view_xy."""
    r0, r1, c0, c1 = geom.crop_bounds(raw_shape)
    xv = np.asarray(xv, dtype=float)
    yv = np.asarray(yv, dtype=float)
    w, h = c1 - c0, r1 - r0
    k = geom.rotation_deg // 90
    if k == 0:
        x, y = xv, yv
    elif k == 1:
        x, y = w - yv, xv
    elif k == 2:
        x, y = w - xv, h - yv
    else:
        x, y = yv, h - xv
    return x + c0, y + r0


def crop_from_view_rect(x_um: tuple[float, float], y_um: tuple[float, float], view: ImageView) -> Geometry:
    """New geometry whose crop is the displayed rectangle (µm, displayed axes), rotation kept.

    The rectangle is mapped back to raw pixels and expanded to whole pixels (no sub-pixel crop).
    """
    xs = np.array(sorted(x_um)) / view.pixel_um_x
    ys = np.array(sorted(y_um)) / view.pixel_um_y
    cx, cy = np.meshgrid(xs, ys)
    rx, ry = view_to_raw_xy(cx.ravel(), cy.ravel(), view.raw_shape, view.geometry)
    rows, cols = view.raw_shape[:2]
    c0, c1 = max(0, int(math.floor(rx.min() + 1e-9))), min(cols, int(math.ceil(rx.max() - 1e-9)))
    r0, r1 = max(0, int(math.floor(ry.min() + 1e-9))), min(rows, int(math.ceil(ry.max() - 1e-9)))
    if c1 <= c0 or r1 <= r0:
        raise ValueError("the selected rectangle does not contain a whole pixel")
    return Geometry((r0, r1, c0, c1), view.geometry.rotation_deg)


def nice_scale_length_um(field_um: float, fraction: float = 0.2) -> float:
    """Largest value 1, 2 or 5 x 10^n (µm) not longer than `fraction` of the field width."""
    if not (field_um > 0 and math.isfinite(field_um)):
        raise ValueError(f"field width must be positive, got {field_um}")
    target = field_um * fraction
    e = math.floor(math.log10(target))
    best = None
    for n in (e - 1, e):
        for m in (1, 2, 5):
            v = m * 10.0 ** n
            if v <= target * (1 + 1e-12):
                best = v if best is None or v > best else best
    return float(f"{best:.6g}")


def scale_label(length_um: float) -> str:
    """'100 µm', '2 mm', '500 nm'. Number printed with up to 6 significant digits."""
    if length_um >= 1000:
        return f"{length_um / 1000:g} mm"
    if length_um < 1:
        return f"{length_um * 1000:g} nm"
    return f"{length_um:g} µm"


@dataclass
class RegionShape:
    """An analysis position in raw pixel-edge coordinates."""

    analysis: str
    kind: str  # "area" | "spot" (width = height = 0) | "line" (from (x, y) to (x + width, y + height))
    x: float
    y: float
    width: float
    height: float
    covers_field: bool
    source: str

    def to_dict(self) -> dict:
        return asdict(self)


def analysis_regions(analyses: list[Analysis], raw_shape: tuple[int, ...]) -> tuple[list[RegionShape], list[str]]:
    """REGION -> shapes for the analyses that can be drawn; notes for those that cannot.

    REGION is read as fractions of the field (FORMAT.md 7): verified for line scans (their length equals the stored
    distance), hypothesis (strong) for areas and spots. Maps carry no REGION; their SPD says whether they cover the
    whole field (FORMAT.md 8).
    """
    rows, cols = raw_shape[:2]
    shapes, notes = [], []
    for a in analyses:
        reg = a.region
        if getattr(a, "is_map", False):
            attrs = a._file[f"{a.h5path}/SPD"].attrs
            rel = tuple(float(np.asarray(attrs.get(k, [np.nan])).reshape(-1)[0])
                        for k in ("StartPointX", "StartPointY", "RelativeWidth", "RelativeHeight"))
            if rel == (0.0, 0.0, 1.0, 1.0):
                shapes.append(RegionShape(a.name, "area", 0.0, 0.0, float(cols), float(rows), covers_field=True,
                                          source=f"{a.h5path}/SPD @StartPoint/@Relative* (whole field)"))
            else:
                notes.append(f"{a.name}: map placement {rel} (StartPointX/Y, RelativeWidth/Height) not verified "
                             "on a sample, not drawn")
            continue
        if reg is None:
            notes.append(f"{a.name}: no REGION dataset, not drawn")
            continue
        src = f"{a.h5path}/REGION (field fractions: FORMAT.md 7)"
        if a.sampling_region_type == 4 and "Width" in reg:
            x, y, w, h = (float(reg[k]) for k in ("X", "Y", "Width", "Height"))
            shapes.append(RegionShape(a.name, "area", x * cols, y * rows, w * cols, h * rows,
                                      covers_field=(x, y, w, h) == (0.0, 0.0, 1.0, 1.0), source=src))
        elif a.sampling_region_type == 1 and "X" in reg:
            shapes.append(RegionShape(a.name, "spot", float(reg["X"]) * cols, float(reg["Y"]) * rows, 0.0, 0.0,
                                      covers_field=False, source=src))
        elif a.sampling_region_type == 2 and "X1" in reg:
            x1, y1, x2, y2 = (float(reg[k]) for k in ("X1", "Y1", "X2", "Y2"))
            shapes.append(RegionShape(a.name, "line", x1 * cols, y1 * rows, (x2 - x1) * cols, (y2 - y1) * rows,
                                      covers_field=False, source=src))
        else:
            notes.append(f"{a.name}: SamplingRegionType {a.sampling_region_type} with REGION fields "
                         f"{sorted(reg)} not documented, not drawn")
    return shapes, notes
