"""`edspresso --selftest`, the command-line defaults of a double-clicked app, and the macOS behaviour of the GUI
(shortcut names, menu roles, config folder, files sent by Finder), tested on any OS by faking the platform."""

import json
import os
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

ROOT = Path(__file__).resolve().parents[1]
FIXTURE = ROOT / "tests" / "data" / "synthetic.edaxh5"


def test_selftest_subprocess(tmp_path):
    """The whole self-test in its own process, as the frozen app runs it: exit code 0, every check ok, a clean exit
    (a crash at interpreter teardown would change the exit code), nothing written into the package folder."""
    out = tmp_path / "report é.json"
    pkg = ROOT / "edspresso"
    before = sorted(p.relative_to(pkg) for p in pkg.rglob("*") if "__pycache__" not in p.parts)
    # this checkout's package, whatever an editable install elsewhere points at
    env = {**os.environ, "QT_QPA_PLATFORM": "offscreen",
           "PYTHONPATH": os.pathsep.join([str(ROOT), os.environ.get("PYTHONPATH", "")]).rstrip(os.pathsep)}
    proc = subprocess.run([sys.executable, "-m", "edspresso", "--selftest", "--out", str(out)], cwd=tmp_path, env=env,
                          capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=600)
    assert proc.returncode == 0, proc.stdout[-3000:] + proc.stderr[-3000:]
    rep = json.loads(out.read_text(encoding="utf-8"))
    assert rep["ok"] and rep["qt_platform"] == "offscreen", [c for c in rep["checks"] if not c["ok"]]
    names = [c["name"] for c in rep["checks"]]
    assert len(names) >= 20 and all(c["ok"] for c in rep["checks"])
    for part in ("imports", "xraylib", "read-only", "export spectra", "export quant", "raw TIFF", "main window",
                 "Finder", "close and shut down"):
        assert any(part in n for n in names), (part, names)
    assert {"platform", "machine", "cwd", "python", "versions", "build"} <= set(rep)
    after = sorted(p.relative_to(pkg) for p in pkg.rglob("*") if "__pycache__" not in p.parts)
    assert after == before, set(after) ^ set(before)


def test_selftest_in_process_core_only(tmp_path):
    from edspresso.selftest import run
    before = os.environ.get("EDSPRESSO_CONFIG_DIR")
    assert run(out=tmp_path / "r.json", gui=False) == 0
    assert os.environ.get("EDSPRESSO_CONFIG_DIR") == before  # the environment is given back
    rep = json.loads((tmp_path / "r.json").read_text(encoding="utf-8"))
    assert rep["ok"] and not any("window" in c["name"] for c in rep["checks"])


def test_bundled_sample_is_the_fixture():
    from edspresso.config import package_data
    assert package_data("selftest.edaxh5").read_bytes() == FIXTURE.read_bytes()
    maps = FIXTURE.with_name("synthetic_maps.edaxh5")
    assert package_data("selftest_maps.edaxh5").read_bytes() == maps.read_bytes()


@pytest.mark.parametrize("argv, want", [
    ([], ["gui"]),
    (["-psn_0_12345"], ["gui"]),
    (["C:/data/x.edaxh5"], ["gui", "C:/data/x.edaxh5"]),
    (["info", "x.edaxh5"], ["info", "x.edaxh5"]),
    (["--version"], ["--version"]),
])
def test_no_command_means_the_gui(argv, want):
    from edspresso.cli import _as_gui_args
    assert _as_gui_args(argv) == want


def test_version_flag(capsys):
    from edspresso import __version__
    from edspresso.cli import main
    with pytest.raises(SystemExit) as e:
        main(["--version"])
    assert e.value.code == 0 and __version__ in capsys.readouterr().out


# ------------------------------------------------------------------ macOS behaviour, faked on any OS
def test_config_folder_per_platform(monkeypatch):
    from edspresso import config
    monkeypatch.delenv("EDSPRESSO_CONFIG_DIR", raising=False)
    monkeypatch.setattr(config.sys, "platform", "darwin")
    assert config.user_dir() == Path.home() / "Library" / "Application Support" / "edspresso"
    monkeypatch.setattr(config.sys, "platform", "linux")
    monkeypatch.delenv("XDG_CONFIG_HOME", raising=False)
    assert config.user_dir() == Path.home() / ".config" / "edspresso"
    monkeypatch.setenv("EDSPRESSO_CONFIG_DIR", "/somewhere/else")
    assert config.user_dir() == Path("/somewhere/else")


def test_native_text_mac():
    pytest.importorskip("PySide6")
    from edspresso.gui.main_window import EMPTY_HINT
    from edspresso.gui.shortcuts import native_text
    assert native_text(EMPTY_HINT, "win32") == EMPTY_HINT
    mac = native_text(EMPTY_HINT, "darwin")
    assert "Ctrl" not in mac and "⌘O" in mac, mac
    assert native_text("Ctrl/Shift-click to overlay", "darwin") == "⌘/Shift-click to overlay"
    assert native_text("Ctrl+Shift+A", "darwin") == "⇧⌘A"


@pytest.fixture
def win():
    pytest.importorskip("PySide6")
    from PySide6.QtWidgets import QApplication
    from edspresso.gui.main_window import MainWindow
    app = QApplication.instance() or QApplication([])
    w = MainWindow()
    yield w
    w.close()
    w.deleteLater()
    app.processEvents()


def test_shortcut_help_has_no_ctrl_on_mac(win):
    mac = win.shortcuts_text("darwin")
    assert mac and "Ctrl" not in mac and "⌘O" in mac and "⌘Q" in mac, mac
    assert "Ctrl+O" in win.shortcuts_text("win32") or sys.platform == "darwin"


def test_menu_roles(win):
    from PySide6.QtGui import QAction
    from edspresso.gui.main_window import menu_actions
    assert win.act_quit.menuRole() == QAction.MenuRole.QuitRole
    assert win.act_about.menuRole() == QAction.MenuRole.AboutRole
    others = [a for a in menu_actions(win.menuBar()) if a not in (win.act_quit, win.act_about)]
    assert others and all(a.menuRole() == QAction.MenuRole.NoRole for a in others), \
        [a.text() for a in others if a.menuRole() != QAction.MenuRole.NoRole]
    assert any(a.text() == "Open settings folder" for a in others)  # would be Preferences by Qt's text heuristic
    win.open_file(FIXTURE)  # the recent-files menu is rebuilt: its entries stay put too
    assert all(a.menuRole() == QAction.MenuRole.NoRole for a in win.recent_menu.actions())


def test_file_sent_by_finder_opens_in_the_window(win, tmp_path):
    from edspresso.gui.app import EdspressoApplication
    fake = SimpleNamespace(window=win, pending=[])
    win.show()
    EdspressoApplication.open_sent(fake, FIXTURE)
    assert win.project is not None and win.project.path == FIXTURE.resolve()
    other = tmp_path / "notes.txt"
    EdspressoApplication.open_sent(fake, other)  # not an .edaxh5: a message, nothing opened
    assert win.project.path == FIXTURE.resolve()
    fake.window = None
    EdspressoApplication.open_sent(fake, FIXTURE)  # before the window is up: waits
    assert fake.pending == [FIXTURE]


def test_open_folder_command():
    from edspresso.gui.widgets import open_folder_command
    assert open_folder_command("/x", "darwin") == ["open", "/x"]
    assert open_folder_command("/x", "linux") == ["xdg-open", "/x"]
    assert open_folder_command("C:/x", "win32")[0] == "explorer"


def test_mac_fonts_and_sizes():
    pytest.importorskip("PySide6")
    from edspresso.gui import theme
    assert theme.ui_families("darwin")[0] == "Helvetica Neue" or sys.platform == "darwin"
    assert "Segoe UI" not in theme.ui_families("darwin")
    assert theme.point_size("normal", "darwin") == 12 and theme.point_size("normal", "win32") == 9


def test_no_windows_only_calls_in_the_package():
    bad = []
    for p in (ROOT / "edspresso").rglob("*.py"):
        text = p.read_text(encoding="utf-8")
        for word in ("os.startfile", "winreg", "ctypes.windll"):
            if word in text:
                bad.append(f"{p.name}: {word}")
    assert not bad, bad
