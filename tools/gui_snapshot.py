"""Headless GUI check: open a file, drive the main views, save window grabs (app window only).

Usage: py tools/gui_snapshot.py FILE.edaxh5 OUT_DIR
"""

from __future__ import annotations

import os
import sys
from pathlib import Path
from types import SimpleNamespace

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ.setdefault("QT_QPA_FONTDIR", str(Path(os.environ.get("WINDIR", r"C:\Windows")) / "Fonts"))  # offscreen has no font DB
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication  # noqa: E402

from edspresso.gui.main_window import MainWindow  # noqa: E402


def main(path: Path, out: Path) -> int:
    out.mkdir(parents=True, exist_ok=True)
    app = QApplication.instance() or QApplication(sys.argv)
    win = MainWindow()
    win.resize(1700, 1000)
    win.show()
    win.open_file(path)
    app.processEvents()

    def find(name, parent_name=None):
        for it in win.tree.findItems(name, Qt.MatchFlag.MatchRecursive):
            if parent_name is None or (it.parent() and it.parent().text(0) == parent_name):
                return it
        raise KeyError(name)

    def shot(name, tab):
        win.tabs.setCurrentWidget(tab)
        app.processEvents()
        win.canvas.draw()
        app.processEvents()
        f = out / f"{name}.png"
        win.grab().save(str(f))
        print(f"saved {f}")

    # P1 views
    win.tree.setCurrentItem(find("Field7"))
    shot("p1_field_Field7", win.table)
    # P3: image panel on Field7: auto levels, rotate, crop to a zoom, contrast box scale bar
    shot("p3_image_default", win.image_scroll)
    ip = win.image_panel
    ip._auto()
    ip._rotate(-1)
    ax = win.figure.axes[0]
    v = win._view
    ax.set_xlim(100 * v.pixel_um_x, 600 * v.pixel_um_x)
    ax.set_ylim(900 * v.pixel_um_y, 200 * v.pixel_um_y)
    win._crop_to_view()
    ip.sb_box.setChecked(True)
    ip.sb_pos.setCurrentText("lower left")
    app.processEvents()
    print("image note:", win.viewer_note.text())
    shot("p3_image_auto_rot_crop", win.image_scroll)
    # P2: three LAW spectra overlaid, ROIs, integration, cursor readout
    win.tree.clearSelection()
    for f in ("Field6", "Field7", "Field8"):
        find("Full Area 1", f).setSelected(True)
    app.processEvents()
    print("spectra drawn:", len(win._spectra), "elements:", win.spec_panel.elements)
    win.spec_panel.yscale.setCurrentText("log")
    win._make_rois()
    win._integrate()
    print("ROI rows:", win.spec_panel.roi_table.rowCount(), "results:", win.spec_panel.results.rowCount())
    ax = win.figure.axes[0]
    x, y = ax.transData.transform((1.379, 1000))
    win._on_motion(SimpleNamespace(inaxes=ax, xdata=1.379, ydata=1000, x=x, y=y))
    print("cursor:", win.cursor_label.text())
    shot("p2_spectrum_LAW", win.spec_scroll)
    shot("p2_quant_LAW", win.quant_panel)
    print("log lines:", win.log_view.blockCount())
    win.close()
    return 0


if __name__ == "__main__":
    sys.exit(main(Path(sys.argv[1]), Path(sys.argv[2])))
