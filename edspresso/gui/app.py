"""GUI entry point: the application object (macOS file-open events), its creation and its orderly shutdown."""

from __future__ import annotations

import gc
import logging
import os
import sys
from pathlib import Path

from PySide6.QtCore import QEvent
from PySide6.QtWidgets import QApplication

from .. import APP_NAME, __version__

log = logging.getLogger("edspresso.gui")
EXTENSION = ".edaxh5"


class EdspressoApplication(QApplication):
    """On macOS a file double-clicked in Finder, opened with 'Open With', or dropped on the Dock icon arrives as a
    QFileOpenEvent (an Apple Event, not in argv). It opens in the running window; one that arrives before the window
    is up waits in `pending` and is opened by run()."""

    def __init__(self, argv: list[str]):
        super().__init__(argv)
        self.pending: list[Path] = []
        self.window = None  # the MainWindow that receives sent files (set by run() / the self-test)

    def event(self, e) -> bool:
        if e.type() == QEvent.Type.FileOpen:
            path = e.file() or e.url().toLocalFile()
            if path:
                self.open_sent(Path(path))
            return True
        return super().event(e)

    def open_sent(self, path: Path) -> None:
        log.info("file sent by the system: %s", path)
        win = self.window
        if win is None or not win.isVisible():
            self.pending.append(path)
            return
        if path.suffix.lower() != EXTENSION:
            win.statusBar().showMessage(f"not an {EXTENSION} file: {path.name}", 8000)
            return
        win.open_file(path)
        win.raise_()
        win.activateWindow()
        _probe_report(win, path, "QFileOpenEvent")


# CI only: `open --env EDSPRESSO_OPEN_PROBE=report.json -a EDSPRESSO.app file.edaxh5` (macOS) or a double-click through
# the Windows file association with the variable set. The app writes which file reached the window, and how, then
# quits; after 90 s without a file it writes "opened": null and quits. Unset (always, for users): no effect.
PROBE_ENV = "EDSPRESSO_OPEN_PROBE"
PROBE_WAIT_MS = 90_000


def _probe_report(win, requested, via: str | None) -> None:
    target = os.environ.get(PROBE_ENV)
    if not target:
        return
    import json
    from PySide6.QtCore import QTimer
    data = {"opened": str(win.project.path) if (via and win.project is not None) else None,
            "requested": None if requested is None else str(requested), "via": via, "cwd": os.getcwd(),
            "argv": sys.argv[1:]}
    Path(target).write_text(json.dumps(data, indent=1), encoding="utf-8")
    QTimer.singleShot(0, QApplication.instance().quit)


def _start_probe(win) -> None:
    if not os.environ.get(PROBE_ENV):
        return
    from PySide6.QtCore import QTimer
    t = QTimer(win)  # owned by the window: destroyed with it
    t.setSingleShot(True)
    t.timeout.connect(lambda: _probe_report(win, None, None))
    t.start(PROBE_WAIT_MS)


def app_icon():
    """The window icon (package data, drawn by tools/make_icon.py); built per call, never cached at module level."""
    from PySide6.QtGui import QIcon

    from ..config import package_data
    p = package_data("edspresso_256.png")
    return QIcon(str(p)) if p.is_file() else QIcon()


def create_app(argv: list[str] | None = None) -> QApplication:
    app = QApplication.instance()
    if app is None:
        app = EdspressoApplication(list(argv if argv is not None else sys.argv))
    app.setApplicationName(APP_NAME)
    app.setApplicationDisplayName(APP_NAME)
    app.setApplicationVersion(__version__)
    app.setOrganizationName(APP_NAME)
    app.setWindowIcon(app_icon())
    return app


def shutdown_app(app: QApplication, *windows) -> None:
    """Close the windows and destroy the QApplication in a fixed order. Left to interpreter teardown, PySide6 >= 6.12
    can segfault at exit (module globals and the application die in an arbitrary order). Background computations
    (gui/jobs.py) are plain Python threads with no Qt objects; the main window cancels and joins them in closeEvent,
    before anything here runs."""
    import shiboken6
    for w in windows:
        if w is not None and shiboken6.isValid(w):
            w.close()
            w.deleteLater()
    gc.disable()  # wrapping the top-level widgets while the collector runs crashed py3.11 on macOS (AURORA)
    try:
        tops = list(QApplication.topLevelWidgets())
    finally:
        gc.enable()
    for w in tops:
        if shiboken6.isValid(w):
            w.close()
            w.deleteLater()
    app.processEvents()
    app.sendPostedEvents(None, QEvent.Type.DeferredDelete)
    app.processEvents()
    gc.collect()
    if isinstance(app, EdspressoApplication):
        app.window = None
    shiboken6.delete(app)


def run(path: Path | None = None) -> int:
    from .main_window import MainWindow

    app = create_app()
    win = MainWindow()
    if isinstance(app, EdspressoApplication):
        app.window = win
    win.show()
    _start_probe(win)
    sent = list(getattr(app, "pending", []))
    if path is not None:
        win.open_file(Path(path))
        _probe_report(win, path, "argv")
    elif sent:
        app.open_sent(sent[-1])  # Finder sent a file before the window was up: the last one
    if hasattr(app, "pending"):
        app.pending.clear()
    code = app.exec()
    shutdown_app(app, win)
    return code
