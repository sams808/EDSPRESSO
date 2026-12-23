"""Annotations (text notes, numbered markers) on maps and electron images: drawn on every tile, kept per dataset,
shown or hidden, exported or not. Where an export draws one after a crop or a rotation is checked by locating the
annotated pixel with numpy.rot90 itself (no code in common with the export's coordinate transform)."""

import json

import matplotlib
import numpy as np
import pytest

matplotlib.use("Agg")
from matplotlib.figure import Figure  # noqa: E402

from edspresso.core.image import Geometry  # noqa: E402
from edspresso.io import open_project  # noqa: E402
from edspresso.plot.annotations import Annotation, draw_annotations  # noqa: E402
from edspresso.plot.image import MicrographOptions, draw_micrograph  # noqa: E402
from tests.test_gui_exports import _build  # noqa: E402
from tests.test_gui_views import SPECTRA, _map_view, app, settle, win  # noqa: E402,F401  (fixtures)


def test_map_annotations_on_every_tile_kept_hidden_and_exported(app, win):
    mv, an = _map_view(win, app)
    A = mv.annotations
    A.clear()
    x, y = 4.5 * mv.px, 3.5 * mv.py
    A.add("text", x, y, "glass")
    A.add_marker(2.5 * mv.px, 7.5 * mv.py)
    A.add_marker(8.5 * mv.px, 1.5 * mv.py)
    assert [a.text for a in A.items] == ["glass", "1", "2"]  # markers numbered in turn
    # drawn on every tile; found again under the point
    for tile in mv.canvas.tiles.values():
        assert sum(1 for it in tile.overlays if getattr(it, "_annot_index", None) == 0) == 1
    key = next(iter(mv.canvas.tiles))
    assert mv.canvas.annotation_at(key, 2.5 * mv.px, 7.5 * mv.py) == 1
    # still there after a rebuild (another mode) and in a new view of the same map
    mv.set_mode("single")
    settle(app)
    tile = next(iter(mv.canvas.tiles.values()))
    assert sum(1 for it in tile.overlays if getattr(it, "_annot", False)) >= 3
    from edspresso.gui.annotate import Annotations
    again = Annotations(mv, mv.canvas, mv.m.source)
    assert [a.to_dict() for a in again.items] == [a.to_dict() for a in A.items]
    # hidden: nothing drawn, still kept, export option off by default
    A.set_shown(False)
    assert not any(getattr(it, "_annot", False) for t in mv.canvas.tiles.values() for it in t.overlays)
    assert len(A.items) == 3 and A.export_option().default is False
    A.set_shown(True)
    # exported with: every one recorded at its micrometre position; without: none
    req = mv.figure_request()
    fig, rec = _build(win, app, req, annotations=True)
    assert [(r["text"], r["drawn_at"]) for r in rec["annotations"]] == [(a.text, [a.x_um, a.y_um]) for a in A.items]
    texts = {t.get_text(): t for ax in fig.axes for t in ax.texts}
    assert "glass" in texts and texts["glass"].get_position() == pytest.approx((x, y))
    _, rec = _build(win, app, mv.figure_request(), annotations=False)
    assert "annotations" not in rec
    # edits: delete one, clear all (nothing left in the settings)
    A.delete(0)
    assert [a.text for a in A.items] == ["1", "2"]
    A.clear()
    assert Annotations(mv, mv.canvas, mv.m.source).items == []


@pytest.mark.parametrize("rotation", [0, 90, 180, 270])
def test_micrograph_export_puts_an_annotation_on_its_pixel_after_crop_and_rotation(rotation):
    p = open_project(SPECTRA)
    fld = next(f for _, f in p.iter_fields() if f.image is not None)
    img = fld.image
    rows, cols = img.data.shape[:2]
    r, c = rows // 3, cols // 4  # the annotated raw pixel
    crop = (r - 20, r + 40, c - 30, c + 50)
    ann = Annotation("marker", (c + 0.5) * img.pixel_um_x, (r + 0.5) * img.pixel_um_y, "1")
    opts = MicrographOptions(geometry=Geometry(crop, rotation), info_bar=False, regions=False, scale_bar=False)
    fig = Figure(figsize=(4, 4))
    rec = draw_micrograph(fig, fld, opts, annotations=[ann])
    # where that pixel is in the displayed (cropped, rotated) image, by numpy itself
    idx = np.arange(rows * cols).reshape(rows, cols)[crop[0]:crop[1], crop[2]:crop[3]]
    view = np.rot90(idx, rotation // 90)
    rr, cc = (int(v[0]) for v in np.nonzero(view == r * cols + c))
    pxv, pyv = (img.pixel_um_y, img.pixel_um_x) if rotation % 180 else (img.pixel_um_x, img.pixel_um_y)
    (a,) = rec["annotations"]
    assert a["drawn"] and a["drawn_at"] == pytest.approx([(cc + 0.5) * pxv, (rr + 0.5) * pyv])
    p.close()


def test_annotations_outside_the_crop_are_listed_not_drawn():
    fig = Figure()
    ax = fig.add_subplot()
    rec = {}
    draw_annotations(ax, [Annotation("text", 5, 5, "in"), Annotation("text", 50, 5, "out")], 8, rec,
                     bounds=(0, 10, 0, 10))
    assert [r["drawn"] for r in rec["annotations"]] == [True, False]
    assert [t.get_text() for t in ax.texts] == ["in"]
    json.dumps(rec)  # recorded in the JSON sidecar


def test_field_view_annotations_and_export(app, win):
    win.open_file(SPECTRA)
    settle(app)
    fv = win.current_view()
    A = fv.annotations
    A.clear()
    A.add("text", 20 * fv.px, 30 * fv.py, "pore")
    tile = next(iter(fv.canvas.tiles.values()))
    assert any(getattr(it, "_annot", False) for it in tile.overlays)
    _, rec = _build(win, app, fv.figure_request(), annotations=True)
    assert [r["text"] for r in rec["annotations"] if r["drawn"]] == ["pore"]
    A.clear()
