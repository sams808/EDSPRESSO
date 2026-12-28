"""Tests on tests/data/synthetic.edaxh5 (real APEX layout, synthetic values; built by tools/make_fixture.py).
These run everywhere, including CI, where the real reference file is not available."""

import csv
import json
import os
from pathlib import Path

import numpy as np
import pytest

from edspresso.cli import main as cli_main
from edspresso.core.checks import check_analysis, check_field
from edspresso.core.metadata import methods_text, raw_metadata
from edspresso.export.metadata import export_metadata
from edspresso.io import open_project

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


def test_cli_info_on_a_legacy_code_page_console():
    # a Windows console or pipe in cp1252 cannot encode "Kα" (in the EDAX-list flags): escaped, never a crash
    import subprocess
    import sys
    env = {**os.environ, "PYTHONIOENCODING": "cp1252", "PYTHONUTF8": "0"}
    r = subprocess.run([sys.executable, "-m", "edspresso", "info", str(FIXTURE)], capture_output=True, env=env,
                       timeout=300)
    out = r.stdout.decode("cp1252")
    assert r.returncode == 0, r.stderr.decode("cp1252", "replace")[-2000:]
    assert "FieldA" in out


def test_gui_smoke(synth):
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    pytest.importorskip("PySide6")
    from PySide6.QtWidgets import QApplication

    from edspresso.gui.main_window import MainWindow

    app = QApplication.instance() or QApplication([])
    win = MainWindow()
    win.open_file(FIXTURE)
    app.processEvents()
    p = win.projects[0]
    fld = next(f for _, f in p.iter_fields())
    win.open_node(p, fld)
    app.processEvents()
    assert win.details.table.rowCount() > 10  # the Details dock follows the active tab
    win.open_node(p, fld.analyses[0])
    app.processEvents()
    t = win.details.table
    assert any(t.item(r, 1).text() == "Live time" for r in range(t.rowCount()))
    win.close()


def test_batch_exports(synth, tmp_path):
    from edspresso import batch
    files = batch.export_spectra(synth, tmp_path) + batch.export_quant(synth, tmp_path)
    names = {f.name for f in files}
    assert "FieldA__Full_Area_1.msa" in names and "overlay_all_cps.svg" in names and "Synth_quant.xlsx" in names
    roi_files = batch.export_rois(synth, tmp_path, ["Si", "O"], [("Si", "O")], {"FieldA": 1.0, "FieldB": 2.0})
    rows = (tmp_path / "Synth_ratio_Si_Ka_over_O_Ka.csv").read_text(encoding="utf-8").splitlines()
    assert rows[0].startswith("spectrum,nominal_x,ratio") and len(rows) == 3
    assert any(f.suffix == ".pdf" for f in roi_files)
    # identical windows for every spectrum of the series
    import csv
    roi_rows = list(csv.DictReader(l for l in (tmp_path / "Synth_roi.csv").open(encoding="utf-8") if not l.startswith("#")))
    si = [(r["lo_kev"], r["hi_kev"], r["bg_left_kev"], r["bg_right_kev"]) for r in roi_rows if r["roi"] == "Si Kα"]
    assert len(si) == 2 and si[0] == si[1]
    assert all(float(r["net_counts"]) > 0 for r in roi_rows)


def test_gui_spectra_net_and_quant(synth):
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6.QtWidgets import QApplication

    from edspresso.gui.main_window import MainWindow

    app = QApplication.instance() or QApplication([])
    win = MainWindow()
    win.open_file(FIXTURE)
    p = win.projects[0]
    ans = [a for _, _, a in p.iter_analyses() if a.spectrum is not None]
    v = win.open_node(p, ans, pin=True)
    app.processEvents()
    assert len(v.entries) == 2
    assert v.edax_zs() == [8, 11, 14, 34]  # EDAX-identified, offered as the "EDAX set"
    win._mark_edax()
    app.processEvents()
    assert win.elements.zs == [8, 11, 14, 34]
    assert v.net.rowCount() == 2 + 1 and v.net.columnCount() == 5  # two spectra and the "Largest difference" row
    assert v.net.item(2, 0).text() == "Largest difference"
    assert win.details.quant.table.rowCount() == 8
    v.set_norm("live_time")
    app.processEvents()
    assert v.plot.plot.getAxis("left").labelText == "Counts s⁻¹"
    win.close()
