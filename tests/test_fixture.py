"""Tests on tests/data/synthetic.edaxh5 (real APEX layout, synthetic values; built by tools/make_fixture.py).
These run everywhere, including CI, where the real reference file is not available."""

import csv
import json
import os
from pathlib import Path

import numpy as np
import pytest

from edsapp.cli import main as cli_main
from edsapp.core.checks import check_analysis, check_field
from edsapp.core.metadata import methods_text, raw_metadata
from edsapp.export.metadata import export_metadata
from edsapp.io import open_project

FIXTURE = Path(__file__).parent / "data" / "synthetic.edaxh5"


@pytest.fixture(scope="module")
def synth():
    p = open_project(FIXTURE)
    yield p
    p.close()


def test_tree_and_extras(synth):
    assert synth.name == "Synth"
    assert [f.name for _, f in synth.iter_fields()] == ["FieldA", "FieldB"]
    fa = synth.specimens[0].fields[0]
    assert fa.extras == ["/Synth/spec/FieldA/UNKNOWN_THING"]
    raw = raw_metadata(fa)["unrecognised_children"]["/Synth/spec/FieldA/UNKNOWN_THING"]
    assert raw["shape"] == (5,) and raw["dtype"] == "int16" and raw["attrs"]["Note"] == "synthetic unknown dataset"


def test_both_spcxml_orders_read_by_name(synth):
    orders = {a.h5path: a._file[a.h5path + "/SPCXML"].dtype.names[0] for _, _, a in synth.iter_analyses()}
    assert set(orders.values()) == {"SpectrumLabel", "Atoms"}  # the two layouts seen in real files
    for _, _, a in synth.iter_analyses():
        q = a.quant
        assert q.symbols == ["O", "Na", "Si", "Se"]
        assert q.shell == ["K", "K", "K", "L"]
        assert q.wt_frac.sum() == pytest.approx(1.0)
        assert q.net_cps.tolist() == [9000.0, 3000.0, 8000.0, 500.0]


def test_spectrum(synth):
    lts = []
    for _, _, a in synth.iter_analyses():
        sp = a.spectrum
        assert sp.counts.shape == (4096,) and sp.counts.dtype == np.int32
        assert sp.energy_kev[-1] == pytest.approx(40.95)
        assert int(np.argmax(sp.counts)) in (52, 53)  # synthetic O peak at 0.525 keV
        lts.append(sp.live_time_s)
        assert sp.elements == ["O", "Na", "Si", "Se"]
    assert lts == [90.0, 91.0]


def test_flags_clean(synth):
    for _, f, a in synth.iter_analyses():
        assert not [fl for fl in check_field(f) + check_analysis(a) if fl.level == "error"]


def test_exports_and_methods(synth, tmp_path):
    written = export_metadata(synth, tmp_path)
    assert len(written) == 3
    rows = list(csv.DictReader((tmp_path / "Synth_summary.csv").open(encoding="utf-8")))
    assert [r["field"] for r in rows] == ["FieldA", "FieldB"]
    d = json.loads((tmp_path / "FieldB" / "FieldB__Full_Area_1.metadata.json").read_text(encoding="utf-8"))
    assert d["raw"]["analysis"]["SPC"]["LiveTime"] == 91.0
    t = methods_text(synth)
    assert "15.0 kV" in t and "[not in file]" in t


def test_cli_info(capsys):
    assert cli_main(["info", str(FIXTURE)]) == 0
    out = capsys.readouterr().out
    assert "FieldA" in out and "LT 90.000 s" in out


def test_gui_smoke(synth):
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    pytest.importorskip("PySide6")
    from PySide6.QtWidgets import QApplication

    from edsapp.gui.main_window import MainWindow

    app = QApplication.instance() or QApplication([])
    win = MainWindow()
    win.open_file(FIXTURE)
    it = win.tree.topLevelItem(0)
    field_item = it.child(0).child(0)
    win.tree.setCurrentItem(field_item)
    app.processEvents()
    assert win.table.rowCount() > 10
    win.tree.setCurrentItem(field_item.child(0))
    app.processEvents()
    assert any(win.table.item(r, 1).text() == "Live time" for r in range(win.table.rowCount()))
    win.close()
