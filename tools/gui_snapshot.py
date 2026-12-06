"""GUI check: open files, drive every view, save window grabs (app window only, never the desktop).

Usage: py tools/gui_snapshot.py OUT_DIR light|dark|system FILE.edaxh5 [FILE.edaxh5 ...]

Shots: start page, field, spectra overlay with elements marked and a peak identified, map grid / single with a box
selection / RGB / net, line scan with a point picked, export dialog, main menus. Nothing is written next to the files.
Offscreen by default. For a review of colours, run on the real display (QT_QPA_PLATFORM=windows): offscreen grabs
do not show palette problems.
"""

from __future__ import annotations

import os
import sys
import tempfile
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ.setdefault("QT_QPA_FONTDIR", str(Path(os.environ.get("WINDIR", r"C:\Windows")) / "Fonts"))
# never touch the user's window settings from a screenshot run
os.environ["EDSPRESSO_CONFIG_DIR"] = tempfile.mkdtemp(prefix="edspresso_snap_cfg_")
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np  # noqa: E402
from PySide6.QtCore import QCoreApplication, QEvent  # noqa: E402
from PySide6.QtWidgets import QApplication  # noqa: E402

from edspresso.gui import theme  # noqa: E402
from edspresso.gui.main_window import MainWindow  # noqa: E402


def settle(app, n=4):
    for _ in range(n):
        app.processEvents()
        QCoreApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)


def main(out: Path, scheme: str, files: list[Path], size=(1600, 960)) -> int:
    out.mkdir(parents=True, exist_ok=True)
    app = QApplication.instance() or QApplication(sys.argv)
    theme.apply(app, scheme)
    win = MainWindow()
    win.resize(*size)
    win.show()
    win._reset_layout()
    settle(app)

    def shot(name, widget=None):
        settle(app)
        win.jobs.wait(120)
        settle(app)
        f = out / f"{name}.png"
        (widget or win).grab().save(str(f))
        print(f"saved {f}")

    shot("p0_start")
    for f in files:
        win.open_file(f)
        settle(app)
    projects = list(win.projects)

    # field with its analyses outlined
    for p in projects:
        fld = next((f for _, f in p.iter_fields() if f.image_shape is not None), None)
        if fld is not None:
            win.open_node(p, fld, pin=True)
            shot("p1_field")
            break

    # spectra overlay: up to three single spectra, the EDAX set marked, the strongest peak above 1 keV identified
    for p in projects:
        ans = [a for _, _, a in p.iter_analyses() if a.spectrum is not None and not (a.is_map or a.is_line)][:3]
        if ans:
            v = win.open_node(p, ans, pin=True)
            win._mark_edax()
            sp = ans[0].spectrum
            sel = sp.energy_kev > 1.0
            e = float(sp.energy_kev[sel][np.argmax(sp.counts[sel])])
            v.peak_clicked.emit(e)
            v.tables.setCurrentIndex(1)
            shot("p2_spectra")
            break

    # map: grid, single + box, RGB, net
    for p in projects:
        man = next((a for _, _, a in p.iter_analyses() if a.is_map and a.map_data is not None), None)
        if man is None:
            continue
        mv = win.open_node(p, man, pin=True)
        win._mark_edax()
        shot("p3_map_grid")
        m = man.map_data
        r, c = m.n_lines // 2, m.n_points // 2
        mv.set_mode("single")
        mv.select_box(max(0, r - m.n_lines // 8), r + m.n_lines // 8, max(0, c - m.n_points // 8),
                      c + m.n_points // 8, wait=True)
        shot("p3_map_single_box")
        mv.set_mode("rgb")
        shot("p3_map_rgb")
        mv.set_mode("grid")
        mv._setter("net", True)()
        shot("p3_map_grid_net")
        from edspresso.gui.export_dialog import ExportDialog
        dlg = ExportDialog(mv.figure_request(), win)
        dlg.show()
        settle(app)
        dlg.render_preview()
        shot("p5_export_dialog", dlg)
        dlg.close()
        break

    # line scan: a point picked in the middle
    for p in projects:
        lan = next((a for _, _, a in p.iter_analyses() if a.is_line and a.line_data is not None), None)
        if lan is None:
            continue
        lv = win.open_node(p, lan, pin=True)
        lv.set_point(len(lan.line_data.distance_um) // 2)
        shot("p4_line")
        break

    # menus (rendered as widgets: no screen capture)
    for title in ("File", "View", "Tools"):
        m = next(a.menu() for a in win.menuBar().actions() if a.text().replace("&", "") == title)
        m.adjustSize()
        m.ensurePolished()
        m.grab().save(str(out / f"menu_{title.lower()}.png"))
    print("log lines:", win.details.log_view.blockCount())
    win.close()
    return 0


if __name__ == "__main__":
    if len(sys.argv) < 4:
        print(__doc__)
        sys.exit(2)
    sys.exit(main(Path(sys.argv[1]), sys.argv[2], [Path(a) for a in sys.argv[3:]]))
