"""Headless GUI check: open a file, select tree items, save window grabs (app window only).

Usage: py -3.11 tools/gui_snapshot.py FILE.edaxh5 OUT_DIR
"""

from __future__ import annotations

import os
import sys
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ.setdefault("QT_QPA_FONTDIR", str(Path(os.environ.get("WINDIR", r"C:\Windows")) / "Fonts"))  # offscreen has no font DB
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # repo root, until the editable install exists

from PySide6.QtWidgets import QApplication  # noqa: E402

from edsapp.gui.main_window import MainWindow  # noqa: E402


def main(path: Path, out: Path) -> int:
    out.mkdir(parents=True, exist_ok=True)
    app = QApplication.instance() or QApplication(sys.argv)
    win = MainWindow()
    win.resize(1600, 950)
    win.show()
    win.open_file(path)
    app.processEvents()

    def find(name, parent_name=None):
        for it in win.tree.findItems(name, __import__("PySide6.QtCore", fromlist=["Qt"]).Qt.MatchFlag.MatchRecursive):
            if parent_name is None or (it.parent() and it.parent().text(0) == parent_name):
                return it
        raise KeyError(name)

    shots = [("p1_project", find(win.project.name), 2), ("p1_field_Field7", find("Field7"), 0),
             ("p1_analysis_Field7", find("Full Area 1", "Field7"), 0), ("p1_analysis_Field7_raw", find("Full Area 1", "Field7"), 1)]
    for name, item, tab in shots:
        win.tree.setCurrentItem(item)
        win.tabs.setCurrentIndex(tab)
        app.processEvents()
        win.canvas.draw()
        app.processEvents()
        f = out / f"{name}.png"
        win.grab().save(str(f))
        print(f"saved {f}  (table rows {win.table.rowCount()}, flags {win.flags.count()}, "
              f"raw top-level {win.raw_tree.topLevelItemCount()})")
    print("log lines:", win.log_view.blockCount())
    print("last log:", win.log_view.toPlainText().splitlines()[-1])
    win.close()
    return 0


if __name__ == "__main__":
    sys.exit(main(Path(sys.argv[1]), Path(sys.argv[2])))
