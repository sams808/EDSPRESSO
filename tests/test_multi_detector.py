"""Fields with more than one electron image (SE + BSE acquired together).

APEX's layout for a second detector is not verified on a real file yet (docs/FORMAT.md); these tests build the two
plausible layouts on a copy of the synthetic fixture: a second dataset FOVIMAGE<suffix> with its own
FOVIMAGECOLLECTIONPARAMS<suffix>, and one 3-D FOVIMAGE with one parameter record per plane.
"""
import os
import shutil
import sys
from pathlib import Path

import h5py
import numpy as np
import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
DATA = Path(__file__).parent / "data"


def _with_bse(tmp_path: Path, layout: str) -> tuple[Path, str]:
    dst = tmp_path / f"two_detectors_{layout}.edaxh5"
    shutil.copy(DATA / "synthetic.edaxh5", dst)
    with h5py.File(dst, "r+") as f:
        holder = []
        f.visititems(lambda n, o: holder.append(o.parent.name) if n.endswith("/FOVIMAGE") and not holder else None)
        g = f[holder[0]]
        se = g["FOVIMAGE"][()]
        bse = (np.iinfo(se.dtype).max - se).astype(se.dtype)
        rec = g["FOVIMAGECOLLECTIONPARAMS"][()].copy()
        rec2 = rec.copy()
        rec2["DetectorLabel"] = b"BSE"
        if layout == "second dataset":
            g.create_dataset("FOVIMAGE2", data=bse)
            g.create_dataset("FOVIMAGECOLLECTIONPARAMS2", data=rec2)
        else:  # one 3-D dataset, one parameter record per plane
            del g["FOVIMAGE"], g["FOVIMAGECOLLECTIONPARAMS"]
            g.create_dataset("FOVIMAGE", data=np.stack([se, bse]))
            g.create_dataset("FOVIMAGECOLLECTIONPARAMS", data=np.concatenate([rec, rec2]))
    return dst, holder[0]


@pytest.mark.parametrize("layout", ["second dataset", "3-D"])
def test_every_detector_image_is_read(tmp_path, layout):
    from edspresso.io.reader import open_project
    path, h5 = _with_bse(tmp_path, layout)
    with open_project(path) as proj:
        fld = next(f for _, f in proj.iter_fields() if f.h5path == h5)
        dets = [i.detector for i in fld.images]
        assert dets == ["SE1", "BSE"], dets
        se, bse = fld.images
        assert se.data.shape == bse.data.shape and se.data.ndim == 2
        assert np.array_equal(bse.data.astype(int), np.iinfo(se.data.dtype).max - se.data.astype(int))
        assert fld.image is se and fld.image_for("BSE") is bse and fld.image_for("nope") is se
        assert se.pixel_um_x == bse.pixel_um_x
        assert bse.source != se.source
        other = [f for _, f in proj.iter_fields() if f.h5path != h5]
        assert all([i.detector for i in f.images] == ["SE1"] for f in other)


def test_batch_export_writes_every_image(tmp_path):
    from edspresso.batch import export_images
    from edspresso.io.reader import open_project
    path, _ = _with_bse(tmp_path, "second dataset")
    with open_project(path) as proj:
        files = export_images(proj, tmp_path / "out")
    names = {p.name for p in files}
    assert any(n.endswith("_BSE_raw.tif") for n in names) and any(n.endswith("_SE1_raw.tif") for n in names)
    assert any(n.endswith("_BSE.png") for n in names)


@pytest.fixture(scope="module")
def app():
    from PySide6.QtWidgets import QApplication
    return QApplication.instance() or QApplication([])


def _settle(app):
    from PySide6.QtCore import QCoreApplication, QEvent
    for _ in range(4):
        app.processEvents()
        QCoreApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)


def test_field_view_switches_between_images(app, tmp_path, monkeypatch):
    from edspresso.gui.main_window import MainWindow
    errors = []
    monkeypatch.setattr(sys, "excepthook", lambda *exc: errors.append(exc))
    path, h5 = _with_bse(tmp_path, "second dataset")
    win = MainWindow()
    win.resize(1400, 900)
    win.show()
    win.open_file(path)
    _settle(app)
    p = win.projects[-1]
    fld = next(f for _, f in p.iter_fields() if f.h5path == h5)
    fv = win.open_node(p, fld, pin=True)
    _settle(app)
    assert fv.img.detector == "SE1" and hasattr(fv, "image_button")
    se = fv.canvas.tiles["image"].spec.values
    fv.set_image("BSE")
    _settle(app)
    assert fv.img.detector == "BSE"
    assert np.array_equal(fv.canvas.tiles["image"].spec.values, fld.image_for("BSE").data)
    assert not np.array_equal(fv.canvas.tiles["image"].spec.values, se)
    # the export uses the image on screen, and says which one
    from edspresso.gui.export_dialog import ExportDialog
    dlg = ExportDialog(fv.figure_request(), win)
    _settle(app)
    fig, rec = dlg.build()
    assert rec["raw"]["detector"] == "BSE" and rec["source"].endswith("FOVIMAGE2")
    dlg.deleteLater()
    # side by side: one tile per image, the outlines on each
    fv.set_image(None)
    _settle(app)
    assert sorted(fv.canvas.tiles) == ["BSE", "SE1"]
    # the choice is remembered for the next field opened
    fv2 = type(fv)(win, p, fld)
    assert fv2.img.detector == "BSE"
    fv2.deleteLater()
    fv.set_image("SE1")
    win.close()
    win.deleteLater()
    _settle(app)
    assert not errors, errors
