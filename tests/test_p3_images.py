"""P3 image checks against independent references: numpy.rot90 for geometry, the TIFF tags read back by
tifffile, the pixels embedded in the SVG, and exact data-unit lengths of the drawn scale bar."""

import base64
import io
import json
import os
import re
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
import tifffile

from edspresso.core.image import (DisplayLevels, Geometry, analysis_regions, apply_geometry, auto_levels,
                               crop_from_view_rect, nice_scale_length_um, raw_to_view_xy, saturation, scale_label,
                               view_to_raw_xy)
from edspresso.export.image import export_micrograph, read_tiff_pixel_um, write_raw_tiff
from edspresso.io import open_project
from edspresso.io.model import FovImage
from edspresso.plot.image import MicrographOptions, draw_micrograph, new_micrograph_figure

FIXTURE = Path(__file__).parent / "data" / "synthetic.edaxh5"


@pytest.fixture(scope="module")
def synth():
    p = open_project(FIXTURE)
    yield p
    p.close()


def _img(rows=5, cols=7, px=(0.5, 0.75)):
    return FovImage(np.zeros((rows, cols), np.uint8), "SE1", px[0], px[1], cols * px[0] / 1000, rows * px[1] / 1000, "test")


@pytest.mark.parametrize("rot", [0, 90, 180, 270])
@pytest.mark.parametrize("crop", [None, (1, 4, 2, 6)])
def test_geometry_matches_numpy_rot90(rot, crop):
    img = _img()
    r, c = 2, 4
    img.data[r, c] = 1
    geom = Geometry(crop, rot)
    view = apply_geometry(img, geom)
    ref = np.rot90(img.data[crop[0]:crop[1], crop[2]:crop[3]] if crop else img.data, rot // 90)
    assert np.array_equal(view.data, ref)
    assert np.shares_memory(view.data, img.data)  # a view: no copy, values untouched
    rr, cc = np.argwhere(view.data == 1)[0]
    xv, yv = raw_to_view_xy(c + 0.5, r + 0.5, img.data.shape, geom)
    assert (float(xv), float(yv)) == (cc + 0.5, rr + 0.5)
    xr, yr = view_to_raw_xy(xv, yv, img.data.shape, geom)
    assert (float(xr), float(yr)) == (c + 0.5, r + 0.5)
    # rotation by an odd number of quarter turns swaps the pixel sizes
    assert (view.pixel_um_x, view.pixel_um_y) == ((0.75, 0.5) if rot % 180 else (0.5, 0.75))
    assert view.width_um == view.data.shape[1] * view.pixel_um_x


def test_crop_from_view_rect_roundtrip():
    img = _img(40, 60)
    geom = Geometry(None, 90)
    view = apply_geometry(img, geom)  # 60 rows x 40 cols shown, px x 0.75, y 0.5
    g2 = crop_from_view_rect((3 * 0.75, 13 * 0.75), (10 * 0.5, 30 * 0.5), view)
    v2 = apply_geometry(img, g2)
    assert g2.rotation_deg == 90 and v2.data.shape == (20, 10)
    # same pixels as slicing the displayed view directly
    assert np.array_equal(v2.data, view.data[10:30, 3:13])
    with pytest.raises(ValueError):
        Geometry((5, 5, 0, 3)).crop_bounds((10, 10))
    with pytest.raises(ValueError):
        Geometry(None, 45)


def test_nice_scale_length_and_label():
    assert nice_scale_length_um(505.32) == 100  # 20 % = 101 µm
    assert nice_scale_length_um(198.46) == 20  # 39.7 µm
    assert nice_scale_length_um(4.9) == 0.5
    assert nice_scale_length_um(5000) == 1000
    assert nice_scale_length_um(250) == 50
    assert scale_label(100) == "100 µm" and scale_label(2000) == "2 mm" and scale_label(0.5) == "500 nm"


def test_display_levels_and_saturation():
    a = np.array([[0, 10], [250, 255]], np.uint8)
    rec = DisplayLevels().record(a)
    assert rec["identity"] and rec["black"] == 0 and rec["white"] == 255
    rec = DisplayLevels(10, 250, 2.0).record(a)
    assert not rec["identity"] and rec["pixels_shown_black_below_level"] == 1 and rec["pixels_shown_white_above_level"] == 1
    with pytest.raises(ValueError):
        DisplayLevels(100, 50).resolved(a)
    with pytest.raises(ValueError):
        DisplayLevels(gamma=0).resolved(a)
    s = saturation(a)
    assert s["n_at_max"] == 1 and s["n_at_min"] == 1
    lv = auto_levels(np.arange(1000).reshape(10, 100).astype(np.uint16))
    assert lv.black == pytest.approx(0.999) and lv.white == pytest.approx(998.001)


def test_raw_tiff_roundtrip(synth, tmp_path):
    fld = synth.specimens[0].fields[0]
    files = write_raw_tiff(fld.image, tmp_path / "a_raw.tif")
    back = tifffile.imread(files[0])
    assert back.dtype == fld.image.data.dtype and np.array_equal(back, fld.image.data)
    px, py = read_tiff_pixel_um(files[0])
    assert px == pytest.approx(fld.image.pixel_um_x, rel=1e-12) and py == pytest.approx(fld.image.pixel_um_y, rel=1e-12)
    with tifffile.TiffFile(files[0]) as t:
        desc = json.loads(t.pages[0].description)
    assert desc["processing"] == [] and desc["pixel_um_x"] == fld.image.pixel_um_x


def test_micrograph_scale_bar_and_record(synth):
    fld = synth.specimens[0].fields[0]
    before = fld.image.data.copy()
    opts = MicrographOptions(geometry=Geometry((100, 500, 200, 800), 90))
    fig = new_micrograph_figure(fld, opts)
    rec = draw_micrograph(fig, fld, opts)
    bar = [ln for ln in fig.axes[0].lines if ln.get_gid() == "scale_bar"][0]
    x = bar.get_xdata()
    assert x[1] - x[0] == rec["scale_bar"]["length_um"] == 20  # exact in data units (µm)
    assert bar.get_solid_capstyle() == "butt"  # no cap overhang beyond the stated length
    assert rec["displayed"]["shape"] == [600, 400]
    assert rec["displayed"]["width_um"] == pytest.approx(400 * fld.image.pixel_um_y)
    assert [p["step"] for p in rec["processing"]] == ["crop", "rotate", "display_levels"]
    assert "HFW" in rec["info_bar"]["text"]
    assert np.array_equal(before, fld.image.data)
    # the image fills the figure width: height = width * shown aspect + info bar
    assert fig.get_figheight() > fig.get_figwidth()


def test_svg_embeds_raw_pixels(synth, tmp_path):
    PIL = pytest.importorskip("PIL.Image")
    fld = synth.specimens[0].fields[0]
    files = export_micrograph(fld, tmp_path / "m", MicrographOptions())
    svg = (tmp_path / "m.svg").read_text(encoding="utf-8")
    b64 = re.findall(r'xlink:href="data:image/png;base64,([^"]+)"', svg)
    assert len(b64) == 1
    im = np.asarray(PIL.open(io.BytesIO(base64.b64decode(b64[0]))))
    assert im.shape[:2] == fld.image.data.shape
    for ch in range(3):  # exact grey table: stored uint8 values, unchanged
        assert np.array_equal(im[..., ch], fld.image.data)
    assert {f.suffix for f in files} == {".pdf", ".svg", ".png", ".json"}


def _fake_analysis(name, region, kind=4):
    return SimpleNamespace(name=name, region=region, sampling_region_type=kind, h5path=f"/x/{name}")


def test_region_outlines(synth):
    fld = synth.specimens[0].fields[0]
    raw_shape = fld.image.data.shape  # (800, 1024)
    area = _fake_analysis("Area 2", {"X": 0.25, "Y": 0.5, "Width": 0.125, "Height": 0.25})
    spot = _fake_analysis("Spot 3", {"X": 0.1, "Y": 0.1, "Width": 0.0, "Height": 0.0}, kind=99)
    shapes, notes = analysis_regions([area, spot], raw_shape)
    assert len(shapes) == 1 and (shapes[0].x, shapes[0].y, shapes[0].width, shapes[0].height) == (256, 400, 128, 200)
    assert "SamplingRegionType 99" in notes[0]
    for rot, expect_px in ((0, (256, 400, 128, 200)), (90, (400, 1024 - 384, 200, 128))):
        opts = MicrographOptions(geometry=Geometry(None, rot))
        fig = new_micrograph_figure(fld, opts)
        rec = draw_micrograph(fig, fld, opts, analyses=[area, spot])
        v = apply_geometry(fld.image, opts.geometry)
        got = rec["regions"][0]["displayed_um"]
        want = [expect_px[0] * v.pixel_um_x, expect_px[1] * v.pixel_um_y, expect_px[2] * v.pixel_um_x, expect_px[3] * v.pixel_um_y]
        assert got == pytest.approx(want)
    # whole-field Full Area: not outlined unless asked
    rec = draw_micrograph(new_micrograph_figure(fld, MicrographOptions()), fld, MicrographOptions())
    assert rec["regions"] == [] and any("covers the whole field" in n for n in rec["notes"])


def test_batch_and_cli_images(synth, tmp_path):
    from edspresso import batch
    from edspresso.cli import main as cli_main
    files = batch.export_images(synth, tmp_path / "b")
    names = {f.name for f in files}
    assert "FieldA_SE1_raw.tif" in names and "FieldB_SE1.pdf" in names
    assert cli_main(["export", str(FIXTURE), "--images", "--out", str(tmp_path / "c")]) == 0
    assert (tmp_path / "c" / "FieldA" / "FieldA_SE1_raw.tif").is_file()


def test_gui_image_panel(synth):
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    pytest.importorskip("PySide6")
    from PySide6.QtWidgets import QApplication

    from edspresso.gui.main_window import MainWindow

    app = QApplication.instance() or QApplication([])
    win = MainWindow()
    win.open_file(FIXTURE)
    field_item = win.tree.topLevelItem(0).child(0).child(0)
    win.tree.setCurrentItem(field_item)
    app.processEvents()
    assert win._field is not None and win.tabs.currentWidget() in (win.table, win.image_scroll)
    ip = win.image_panel
    ip._rotate(1)
    app.processEvents()
    assert win._view.data.shape == (1024, 800)
    ax = win.figure.axes[0]
    ax.set_xlim(10 * win._view.pixel_um_x, 110 * win._view.pixel_um_x)
    ax.set_ylim(250 * win._view.pixel_um_y, 50 * win._view.pixel_um_y)
    win._crop_to_view()
    app.processEvents()
    assert win._view.data.shape == (200, 100) and ip.geometry().rotation_deg == 90
    ip.black.setValue(200)
    ip.white.setValue(100)  # impossible: reported, not drawn
    app.processEvents()
    assert win.viewer_note.text().startswith("Not drawn")
    win.close()
