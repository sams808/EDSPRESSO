"""GUI check: open a file, drive the main views, save window grabs (app window only, never the desktop).

Usage: py tools/gui_snapshot.py FILE.edaxh5 OUT_DIR [light|dark|system]

Offscreen by default. For a review of colours, run on the real display (QT_QPA_PLATFORM=windows):
offscreen grabs do not show palette problems.
"""

from __future__ import annotations

import os
import sys
import tempfile
from pathlib import Path
from types import SimpleNamespace

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ.setdefault("QT_QPA_FONTDIR", str(Path(os.environ.get("WINDIR", r"C:\Windows")) / "Fonts"))  # offscreen has no font DB
# never touch the user's window settings from a screenshot run
os.environ["EDSPRESSO_CONFIG_DIR"] = tempfile.mkdtemp(prefix="edspresso_snap_cfg_")
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from PySide6.QtCore import QCoreApplication, QEvent, Qt  # noqa: E402
from PySide6.QtWidgets import QApplication  # noqa: E402

from edspresso.gui import theme  # noqa: E402
from edspresso.gui.main_window import MainWindow  # noqa: E402


def settle(app):
    for _ in range(3):
        app.processEvents()
        QCoreApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)


def main(path: Path, out: Path, scheme: str = "light") -> int:
    out.mkdir(parents=True, exist_ok=True)
    app = QApplication.instance() or QApplication(sys.argv)
    theme.apply(app, scheme)
    app._edspresso_themed = True
    win = MainWindow()
    win.resize(1500, 940)
    win.show()
    settle(app)

    def shot(name, tab=None):
        if tab is not None:
            win.tabs.setCurrentWidget(tab)
        settle(app)
        win.canvas.draw()
        settle(app)
        f = out / f"{name}.png"
        win.grab().save(str(f))
        print(f"saved {f}")

    shot("p0_empty")
    win.open_file(path)
    settle(app)

    def find(name, parent_name=None):
        for it in win.tree.findItems(name, Qt.MatchFlag.MatchRecursive):
            if parent_name is None or (it.parent() and it.parent().text(0) == parent_name):
                return it
        raise KeyError(name)

    # P1 views
    win.tree.setCurrentItem(find("Field7"))
    shot("p1_field_Field7", win.table)
    shot("p1_flags_Field7", win.flags)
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
    settle(app)
    print("image note:", win.viewer_note.text())
    shot("p3_image_auto_rot_crop", win.image_scroll)
    # P2: three LAW spectra overlaid, ROIs, integration, cursor readout
    win.tree.clearSelection()
    for f in ("Field6", "Field7", "Field8"):
        find("Full Area 1", f).setSelected(True)
    settle(app)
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
    # menus (rendered as widgets: no screen capture)
    for title in ("File", "View", "Tools"):
        m = next(a.menu() for a in win.menuBar().actions() if a.text().replace("&", "") == title)
        m.adjustSize()
        m.ensurePolished()
        f = out / f"menu_{title.lower()}.png"
        m.grab().save(str(f))
        print(f"saved {f}")
    tm = win.tree_menu(find("Field7"))
    tm.adjustSize()
    tm.grab().save(str(out / "menu_tree_right_click.png"))
    print("log lines:", win.log_view.blockCount())
    win.close()
    return 0


if __name__ == "__main__":
    sys.exit(main(Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3] if len(sys.argv) > 3 else "light"))
