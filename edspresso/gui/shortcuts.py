"""Shortcut names in user-visible text, written the way the platform writes them (adapted from AURORA).

Qt maps Ctrl to the Command key on macOS: a QKeySequence("Ctrl+O") is Command-O there, and its NativeText is
'⌘O'. Texts in the code are written with the Windows names; every place that shows one passes it through
native_text(), so a Mac never reads 'Ctrl' (Control-click is a right-click on a Mac)."""

from __future__ import annotations

import re
import sys

from PySide6.QtGui import QKeySequence

# a modifier chord written in a text: 'Ctrl+Shift+A', 'Alt+Up', 'Ctrl+/' (not 'Ctrl+click')
_CHORD = re.compile(r"\b((?:(?:Ctrl|Shift|Alt|Meta)\+)+(?:F\d{1,2}\b|PgUp\b|PgDown\b|Return\b|Enter\b|Up\b|Down\b|Left\b|"
                    r"Right\b|Del\b|Delete\b|Esc\b|Tab\b|Space\b|[A-Z0-9](?![A-Za-z])|[/\[\]+\-](?!\w)))")
# Ctrl written as a word, not in a chord: 'hold Ctrl', 'Ctrl-click', 'Ctrl+click' (a click, not a key)
_CTRL_CLICK = re.compile(r"\bCtrl\+(?=(?:click|drag)\b)")
_CTRL_WORD = re.compile(r"\bCtrl\b(?!\+)")


def is_mac(platform: str | None = None) -> bool:
    return (platform or sys.platform) == "darwin"


def native_text(text: str, platform: str | None = None) -> str:
    """Unchanged on Windows and Linux. On macOS 'Ctrl+O' reads '⌘O', 'Ctrl+Shift+A' '⇧⌘A', and Ctrl as a word
    reads ⌘ ('⌘/Shift-click')."""
    if not is_mac(platform) or not text or ("Ctrl" not in text and "+" not in text):
        return text
    if "+" in text:
        text = _CTRL_CLICK.sub("⌘-", text)
        text = _CHORD.sub(lambda m: key_text(QKeySequence(m.group(1)), platform) or m.group(1), text)
    return _CTRL_WORD.sub("⌘", text)


def key_text(seq: QKeySequence, platform: str | None = None) -> str:
    """A key sequence as this platform writes it in menus: NativeText ('⌘O' on macOS, 'Ctrl+O' elsewhere).
    `platform` only matters for tests run on another OS: there 'darwin' turns the portable text into Mac symbols."""
    native = seq.toString(QKeySequence.SequenceFormat.NativeText)
    if is_mac(platform) and not is_mac() and native:
        return _mac_symbols(seq.toString(QKeySequence.SequenceFormat.PortableText))
    return native


_MAC_MODS = (("Meta+", "⌃"), ("Alt+", "⌥"), ("Shift+", "⇧"), ("Ctrl+", "⌘"))  # Apple's order: ⌃ ⌥ ⇧ ⌘


def _mac_symbols(portable: str) -> str:
    """'Ctrl+Shift+A' -> '⇧⌘A' (what Qt's NativeText gives on a Mac); used when a test fakes macOS elsewhere."""
    out = []
    for chord in portable.split(", "):
        mods, key = "", chord
        for word, sym in _MAC_MODS:
            if word in key:
                key = key.replace(word, "")
                mods += sym
        out.append(mods + key)
    return ", ".join(out)
