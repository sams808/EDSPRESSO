"""Colours, palette and style sheet. The only GUI module allowed to hold colour literals (tests enforce it).

Fusion + a complete QPalette (Active / Inactive / Disabled) + a short QSS keyed by object names. A partial
palette lets Windows dark mode bleed through (white-on-white text), and the native Windows 11 style elides
table cells, so the app always runs Fusion. Tokens follow AURORA (sami-desktop-gui skill, section 2).

Figures are not themed: the spectrum view is a WYSIWYG preview of the exported figure, drawn as a white
page; only the margins around a micrograph take the window colour.
"""

from __future__ import annotations

import sys
from dataclasses import dataclass

from PySide6.QtCore import Qt
from PySide6.QtGui import QColor, QFont, QFontDatabase, QGuiApplication, QPalette
from PySide6.QtWidgets import QApplication

SCHEMES = ("system", "light", "dark")
TEXT_SIZES_PT = {"small": 8, "normal": 9, "large": 11, "larger": 13}


@dataclass(frozen=True)
class Tokens:
    name: str
    paper: str  # window background
    card: str  # fields, tables, panels
    alt: str  # alternate rows, buttons
    ink: str  # text
    muted: str  # secondary text
    line: str  # separators, frames
    edge: str  # control borders
    action: str  # accent
    action_ink: str  # text on the accent
    select: str  # selected rows
    select_ink: str
    ok: str
    warn: str
    bad: str


LIGHT = Tokens("light", paper="#F3F5F9", card="#FFFFFF", alt="#EEF1F6", ink="#15213B", muted="#4E5D7A",
               line="#DDE3EE", edge="#7D89A1", action="#0E7C6B", action_ink="#FFFFFF", select="#C9ECE4",
               select_ink="#15213B", ok="#0A5F52", warn="#8A4B00", bad="#9B1C1C")
DARK = Tokens("dark", paper="#0F1626", card="#172033", alt="#1F2A42", ink="#E7EDF8", muted="#A3AFC6",
              line="#2C3956", edge="#6E7C98", action="#2EC4A6", action_ink="#06201B", select="#1E5A50",
              select_ink="#E7EDF8", ok="#5FD6BE", warn="#F2B45A", bad="#F59A9A")

# glyph + word: a tone is never carried by colour alone
TONE_GLYPH = {"error": "✗", "warning": "!", "info": "·"}

# On-screen plot colours (interactive views; exported figures use plot/style.py, always on white).
# Series: the first spectrum in the ink colour, then Okabe-Ito-like hues; curves also differ by dash after 6.
_SERIES = {"light": ["#2A6CCA", "#DB4A12", "#0FA175", "#B74898", "#BE881D", "#1393B4"],
           "dark": ["#6FA8F5", "#F2804F", "#3CCB9E", "#DD86C8", "#E4B451", "#4CC6E4"]}
# Element colours: one per marked element, the same in every view (markers, map tiles, chips, RGB channels)
_ELEMENTS = {"light": ["#1F5FBF", "#D55E00", "#0B8A62", "#B0359E", "#9A7000", "#00838F", "#C62828", "#6A3FC4",
                       "#5F7F00", "#8A5A2B", "#D81B60", "#6B6B6B"],
             "dark": ["#6FA8FF", "#FF9640", "#4CD97A", "#F07BE0", "#F2D649", "#3FD4E6", "#FF5C5C", "#B08CFF",
                      "#B5E655", "#D9A066", "#FF8FB8", "#C8CCD4"]}
# Twelve hues spread round the colour wheel (blue, orange, green, magenta, yellow, cyan, red, violet, olive, brown,
# pink, grey): neighbours in marking order never look alike. Any element can take a colour of its own (right-click
# it in the periodic table); profiles and series also differ by symbol or dash, never by colour alone.
# The three channels of an RGB composite (pure primaries by definition of the composite)
RGB_PRIMARIES = ("#FF0000", "#00FF00", "#0000FF")
# Electron images are drawn on black whatever the scheme (a grey image on a light page reads as washed out)
IMAGE_BG = "#000000"
IMAGE_INK = "#FFFFFF"


def series_color(i: int, scheme: str | None = None) -> str:
    """Colour of spectrum i: 0 = ink (black in a figure), then the series hues. scheme None = the window's."""
    name = scheme or _current.name
    if i == 0:
        return (LIGHT if name == "light" else DARK).ink if scheme is None else ("#000000" if name == "light"
                                                                                 else DARK.ink)
    s = _SERIES[name]
    return s[(i - 1) % len(s)]


def element_color(i: int) -> str:
    e = _ELEMENTS[_current.name]
    return e[i % len(e)]


def element_palette(name: str | None = None) -> list[str]:
    return list(_ELEMENTS[name or _current.name])


def marker_color() -> str:
    return _current.muted

_current: Tokens = LIGHT
_applied = False  # module state, never a Python attribute on the QApplication wrapper (see apply)


def applied() -> bool:
    return _applied


def tokens() -> Tokens:
    return _current


def tone_color(level: str) -> str:
    t = _current
    return {"error": t.bad, "warning": t.warn}.get(level, t.muted)


def system_is_dark() -> bool:
    try:
        return QGuiApplication.styleHints().colorScheme() == Qt.ColorScheme.Dark
    except (AttributeError, RuntimeError):
        return False


def resolve(scheme: str) -> Tokens:
    if scheme == "dark" or (scheme == "system" and system_is_dark()):
        return DARK
    return LIGHT


def _blend(a: str, b: str, f: float) -> QColor:
    ca, cb = QColor(a), QColor(b)
    return QColor(round(ca.red() + (cb.red() - ca.red()) * f), round(ca.green() + (cb.green() - ca.green()) * f),
                  round(ca.blue() + (cb.blue() - ca.blue()) * f))


def build_palette(t: Tokens) -> QPalette:
    p = QPalette()
    R = QPalette.ColorRole
    roles = {
        R.Window: t.paper, R.WindowText: t.ink, R.Base: t.card, R.AlternateBase: t.alt, R.Text: t.ink,
        R.Button: t.alt, R.ButtonText: t.ink, R.ToolTipBase: t.card, R.ToolTipText: t.ink,
        R.PlaceholderText: t.muted, R.Highlight: t.select, R.HighlightedText: t.select_ink,
        R.Link: t.action, R.LinkVisited: t.action, R.BrightText: t.bad,
    }
    for group in (QPalette.ColorGroup.Active, QPalette.ColorGroup.Inactive, QPalette.ColorGroup.Disabled):
        for role, colour in roles.items():
            p.setColor(group, role, QColor(colour))
        # Fusion bevels
        p.setColor(group, R.Light, _blend(t.alt, "#FFFFFF", 0.35))
        p.setColor(group, R.Midlight, _blend(t.alt, t.edge, 0.25))
        p.setColor(group, R.Mid, _blend(t.alt, t.edge, 0.6))
        p.setColor(group, R.Dark, QColor(t.edge))
        p.setColor(group, R.Shadow, _blend(t.edge, "#000000", 0.5))
        if hasattr(R, "Accent"):
            p.setColor(group, R.Accent, QColor(t.action))
    dim = _blend(t.muted, t.paper, 0.35)
    for role in (R.WindowText, R.Text, R.ButtonText):
        p.setColor(QPalette.ColorGroup.Disabled, role, dim)
    p.setColor(QPalette.ColorGroup.Disabled, R.Base, QColor(t.paper))
    return p


def qss(t: Tokens) -> str:
    return f"""
QToolTip {{ color: {t.ink}; background: {t.card}; border: 1px solid {t.edge}; padding: 4px; }}
QGroupBox {{ border: 1px solid {t.line}; border-radius: 6px; margin-top: 10px; padding-top: 6px; }}
QGroupBox::title {{ subcontrol-origin: margin; left: 8px; padding: 0 4px; color: {t.muted}; }}
QTabWidget::pane {{ border: 1px solid {t.line}; }}
QTableWidget, QTreeWidget, QListWidget, QPlainTextEdit {{ gridline-color: {t.line}; }}
QHeaderView::section {{ background: {t.alt}; color: {t.ink}; border: 0; border-right: 1px solid {t.line};
                        border-bottom: 1px solid {t.line}; padding: 3px 6px; }}
#viewer_note, #hint, #muted {{ color: {t.muted}; }}
#cursor_readout {{ color: {t.ink}; }}
QToolBar#main_toolbar {{ spacing: 6px; border: 0; }}
QToolBar#view_toolbar {{ spacing: 4px; border: 0; border-bottom: 1px solid {t.line}; padding: 2px 4px; }}
QToolBar#view_toolbar QToolButton {{ padding: 3px 6px; border-radius: 4px; }}
QToolBar#view_toolbar QToolButton:checked {{ background: {t.select}; color: {t.select_ink}; }}
QToolBar#view_toolbar QToolButton:hover {{ background: {t.alt}; }}
QTabWidget#documents::pane {{ border: 0; border-top: 1px solid {t.line}; }}
QTabBar::tab {{ padding: 5px 12px; }}
QToolButton#tab_close {{ border: none; color: {t.muted}; padding: 0px 3px; }}
QToolButton#tab_close:hover {{ color: {t.ink}; background: {t.line}; border-radius: 3px; }}
QDockWidget::title {{ padding: 4px 6px; background: {t.paper}; color: {t.muted}; }}
QToolButton#pt_cell {{ border: 1px solid {t.line}; border-radius: 3px; padding: 0; background: {t.card}; }}
QToolButton#pt_cell:disabled {{ color: {_blend(t.muted, t.card, 0.45).name()}; background: {t.paper}; }}
QToolButton#pt_cell:hover {{ border-color: {t.action}; }}
QFrame#chip {{ border: 1px solid {t.line}; border-radius: 9px; background: {t.card}; }}
QLabel#section {{ color: {t.muted}; font-weight: 600; padding-top: 6px; }}
QLabel#empty_hint {{ color: {t.muted}; }}
QToolButton#note_more {{ border: none; color: {t.action}; padding: 0px 4px; }}
QToolButton#note_more:hover {{ text-decoration: underline; }}
QToolButton#notes_button[tone="warning"] {{ color: {t.warn}; font-weight: 600; }}
QToolButton#notes_button[tone="error"] {{ color: {t.bad}; font-weight: 600; }}
"""


def apply(app: QApplication, scheme: str = "system", text_size: str = "normal") -> Tokens:
    """Style the whole application. Returns the tokens in use."""
    global _current, _applied
    t = resolve(scheme)
    _current = t
    _applied = True
    app.setStyle("Fusion")
    try:  # title bars and native dialogs follow (Qt >= 6.8)
        app.styleHints().setColorScheme(
            {"light": Qt.ColorScheme.Light, "dark": Qt.ColorScheme.Dark}.get(scheme, Qt.ColorScheme.Unknown))
    except AttributeError:
        pass
    app.setPalette(build_palette(t))
    f = QFont(app.font())
    f.setFamilies(ui_families())
    f.setPointSize(point_size(text_size))
    app.setFont(f)
    app.setStyleSheet(qss(t))
    return t


# Font families per platform, the one that exists there first (Qt falls back along the list).
UI_FAMILIES = {"win32": ["Segoe UI", "Arial"], "darwin": ["Helvetica Neue", "Arial"]}
MONO_FAMILIES = {"win32": ["Consolas", "Courier New"], "darwin": ["Menlo", "Monaco"]}
# Qt counts a point as 1/72 inch of logical pixels on macOS and 1/96 on Windows, so the same point size is 3/4 as
# tall on a Mac: macOS sizes are scaled to give the same pixel height as on Windows (9 pt -> 12 pt).
MAC_POINT_SCALE = 4 / 3


def ui_families(platform: str | None = None) -> list[str]:
    platform = platform or sys.platform
    fams = list(UI_FAMILIES.get(platform, ["DejaVu Sans", "Noto Sans", "Liberation Sans"]))
    if platform == "darwin" and platform == sys.platform:
        # the system font (San Francisco) first: not installable as a named family, Qt reports its name
        fams.insert(0, QFontDatabase.systemFont(QFontDatabase.SystemFont.GeneralFont).family())
    return fams


def point_size(text_size: str = "normal", platform: str | None = None) -> int:
    pt = TEXT_SIZES_PT.get(text_size, TEXT_SIZES_PT["normal"])
    return round(pt * MAC_POINT_SCALE) if (platform or sys.platform) == "darwin" else pt


def mono_font(point_size: int | None = None) -> QFont:
    f = QFont()
    f.setFamilies(MONO_FAMILIES.get(sys.platform, ["DejaVu Sans Mono", "Liberation Mono"]))
    f.setStyleHint(QFont.StyleHint.Monospace)
    if point_size:
        f.setPointSize(point_size)
    return f


def contrast(fg: str, bg: str) -> float:
    """WCAG 2 contrast ratio."""
    def lum(c: str) -> float:
        q = QColor(c)
        ch = []
        for v in (q.redF(), q.greenF(), q.blueF()):
            ch.append(v / 12.92 if v <= 0.04045 else ((v + 0.055) / 1.055) ** 2.4)
        return 0.2126 * ch[0] + 0.7152 * ch[1] + 0.0722 * ch[2]
    a, b = sorted((lum(fg), lum(bg)), reverse=True)
    return (a + 0.05) / (b + 0.05)
