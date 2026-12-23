"""Annotations of one image view (a map view or a field view): text notes and numbered markers the user puts on the
image, element maps or RGB composite.

Right-click on the image: Annotate ▸ Text here… / Marker here / Show annotations / Remove all; right-click on an
annotation: edit its text, change its colour, delete it. The list is kept per dataset (settings key
annotations/<sha1 of the source>) and drawn on every tile; the export dialog draws it or not (option "annotations").
"""

from __future__ import annotations

import hashlib
import json

from PySide6.QtGui import QColor
from PySide6.QtWidgets import QColorDialog, QInputDialog, QMenu

from ..plot.annotations import DEFAULT_COLOR, Annotation
from .views.base import ExportOption
from .widgets import settings

SHOWN_KEY = "annotations/shown"


class Annotations:
    def __init__(self, parent, canvas, source: str):
        self.parent = parent
        self.canvas = canvas
        self.key = "annotations/" + hashlib.sha1(source.encode("utf-8")).hexdigest()
        self.items: list[Annotation] = self._load()
        self.shown = str(settings().value(SHOWN_KEY, "true")).lower() == "true"
        self.redraw()

    # ------------------------------------------------------------------ storage
    def _load(self) -> list[Annotation]:
        raw = settings().value(self.key, "")
        if not raw:
            return []
        try:
            return [Annotation.from_dict(d) for d in json.loads(str(raw))]
        except (ValueError, KeyError, TypeError):  # a damaged entry is dropped with its key, never a crash
            settings().remove(self.key)
            return []

    def _save(self):
        if self.items:
            settings().setValue(self.key, json.dumps([a.to_dict() for a in self.items]))
        else:
            settings().remove(self.key)

    def redraw(self):
        self.canvas.set_annotations(self.items if self.shown else [])

    def _changed(self):
        self._save()
        self.redraw()

    # ------------------------------------------------------------------ edits
    def add(self, kind: str, x_um: float, y_um: float, text: str = "", color: str = DEFAULT_COLOR) -> Annotation:
        a = Annotation(kind, float(x_um), float(y_um), text, color)
        self.items.append(a)
        if not self.shown:
            self.set_shown(True)
        self._changed()
        return a

    def next_marker_text(self) -> str:
        nums = [int(a.text) for a in self.items if a.kind == "marker" and a.text.isdigit()]
        return str(max(nums, default=0) + 1)

    def ask_text(self, x_um: float, y_um: float):
        text, ok = QInputDialog.getText(self.parent, "Text on the image", "Text (shown on screen and in exports):")
        if ok and text.strip():
            self.add("text", x_um, y_um, text.strip())

    def add_marker(self, x_um: float, y_um: float):
        self.add("marker", x_um, y_um, self.next_marker_text())

    def edit(self, i: int):
        a = self.items[i]
        text, ok = QInputDialog.getText(self.parent, "Edit annotation", "Text:", text=a.text)
        if ok:
            if a.kind == "text" and not text.strip():
                self.delete(i)
                return
            a.text = text.strip()
            self._changed()

    def recolor(self, i: int):
        a = self.items[i]
        col = QColorDialog.getColor(QColor(a.color), self.parent, "Annotation colour")
        if col.isValid():
            a.color = col.name()
            self._changed()

    def delete(self, i: int):
        del self.items[i]
        self._changed()

    def clear(self):
        self.items = []
        self._changed()

    def set_shown(self, on: bool):
        self.shown = bool(on)
        settings().setValue(SHOWN_KEY, "true" if on else "false")
        self.redraw()

    # ------------------------------------------------------------------ menus and export
    def fill_menu(self, menu: QMenu, tile_key: str, x_um: float, y_um: float):
        """Entries for the annotation under the point (if any), then an Annotate submenu."""
        i = self.canvas.annotation_at(tile_key, x_um, y_um) if self.shown else None
        if i is not None:
            a = self.items[i]
            head = menu.addAction(f"{'Marker' if a.kind == 'marker' else 'Text'} “{a.text[:32]}”")
            head.setEnabled(False)
            menu.addAction("Edit text…", lambda: self.edit(i))
            menu.addAction("Colour…", lambda: self.recolor(i))
            menu.addAction("Delete", lambda: self.delete(i))
            menu.addSeparator()
        sub = menu.addMenu("Annotate")
        sub.setToolTipsVisible(True)
        sub.addAction("Text here…", lambda: self.ask_text(x_um, y_um)).setToolTip(
            "A note at this point, on every map and in exports")
        sub.addAction("Marker here", lambda: self.add_marker(x_um, y_um)).setToolTip(
            "A numbered ring at this point (right-click it to rename, recolour or delete)")
        sub.addSeparator()
        a = sub.addAction("Show annotations", lambda: self.set_shown(not self.shown))
        a.setCheckable(True)
        a.setChecked(self.shown)
        a.setToolTip("Display only: hiding keeps them (export: the Annotations option)")
        rm = sub.addAction(f"Remove all ({len(self.items)})", self.clear)
        rm.setEnabled(bool(self.items))

    def export_option(self) -> ExportOption:
        return ExportOption("annotations", "Annotations", bool(self.items) and self.shown,
                            f"The {len(self.items)} text note(s) and marker(s) placed on the image (right-click > "
                            "Annotate); listed in the JSON record", remember=False)

    def for_export(self, s: dict) -> list[Annotation]:
        return list(self.items) if s.get("annotations", False) else []
