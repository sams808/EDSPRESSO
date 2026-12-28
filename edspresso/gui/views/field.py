"""Field view: the electron image of a field with every analysis outlined where it was acquired.

Hover an outline to see which analysis it is; click it to open that analysis (spectrum, map or line scan); Ctrl+click
adds its spectrum to Compare. The grey colour bar sets the display levels (drag its ends); the stored pixel value is
always the one in the readout. Outline positions: REGION as fractions of the field (docs/FORMAT.md 7).
"""

from __future__ import annotations

import numpy as np
from PySide6.QtGui import QActionGroup
from PySide6.QtWidgets import QMenu

from ...core.image import DisplayLevels, analysis_regions, dtype_range
from ...io.model import Field
from .. import theme
from ..imagekit import TileCanvas, TileSpec, auto_levels, colormap
from .base import DocumentView, ExportOption, FigureRequest

HIT_PX = 6  # hover tolerance around spots and lines, in screen-independent image pixels


class FieldView(DocumentView):
    kind = "field"

    def __init__(self, workspace, project, field: Field):
        super().__init__(workspace, project)
        self.field = field
        self.images = field.images  # one per detector (SE, BSE, ...)
        from ..widgets import settings
        liked = str(settings().value("field_detector", "") or "")  # the image last chosen (e.g. BSE) opens first
        self.detector = liked if liked in {i.detector for i in self.images} else self.images[0].detector
        self.side_by_side = False
        im = self.img
        self.px = im.pixel_um_x if np.isfinite(im.pixel_um_x) else 1.0
        self.py = im.pixel_um_y if np.isfinite(im.pixel_um_y) else 1.0
        rows, cols = im.data.shape[:2]
        self.width_um, self.height_um = cols * self.px, rows * self.py
        self._levels = {i.detector: auto_levels(i.data, (0.1, 99.9)) for i in self.images}
        self.show_outlines = True
        self.label_mode = "name"  # name | short | number | none (plot.image.REGION_LABELS)
        self.full_field = False
        self._hover_name: str | None = None
        shapes, self.region_notes = analysis_regions(field.analyses, im.data.shape)
        self.shapes = shapes
        self.by_name = {a.name: a for a in field.analyses}

        if len(self.images) > 1:
            img_menu = QMenu(self)
            img_menu.setToolTipsVisible(True)
            ig = QActionGroup(img_menu)
            self.image_actions = {}
            for i, one in enumerate(self.images):
                a = img_menu.addAction(one.detector, self._image_setter(one.detector))
                a.setCheckable(True)
                a.setChecked(one.detector == self.detector)
                a.setToolTip(f"The {one.detector} image ({one.source.rsplit('::', 1)[-1]})")
                ig.addAction(a)
                self.image_actions[one.detector] = a
            img_menu.addSeparator()
            a = img_menu.addAction("Side by side", self._image_setter(None))
            a.setCheckable(True)
            a.setToolTip("Every image next to the others, zoomed together")
            ig.addAction(a)
            self.image_actions[None] = a
            self.image_button = self.tb_menu_button(
                "Image ▾", "Which electron image: " + " / ".join(i.detector for i in self.images)
                + ", or all side by side (the outlines are drawn on each)", img_menu)
        self.out_action = self.tb_action("Outlines", "Where each analysis was acquired (click one to open it)",
                                         self._toggle_outlines, checkable=True, checked=True)
        lab_menu = QMenu(self)
        lab_menu.setToolTipsVisible(True)
        g = QActionGroup(lab_menu)
        for key, text, tip in (("name", "Full names", "Selected Area 3"), ("short", "Short", "SA3, LM1, L1, S2"),
                               ("number", "Numbers", "3"), ("none", "None", "Outlines only")):
            a = lab_menu.addAction(text, self._label_setter(key))
            a.setCheckable(True)
            a.setChecked(key == self.label_mode)
            a.setToolTip(tip)
            g.addAction(a)
        self.tb_menu_button("Labels ▾", "Text next to each outline: full names, short codes, numbers or none",
                            lab_menu)
        self.toolbar.addSeparator()
        menu = QMenu(self)
        menu.setToolTipsVisible(True)
        for key, text, tip in (("auto", "0.1–99.9 %", "Levels at the 0.1 and 99.9 percentiles of the stored values"),
                               ("full", "Stored range", "The full range of the stored type (identity)"),
                               ("minmax", "Min–max", "The lowest and highest stored value")):
            a = menu.addAction(text, self._levels_setter(key))
            a.setToolTip(tip)
        self.tb_menu_button("Contrast ▾", "Display levels (display only); or drag the ends of the grey bar", menu)
        self.tb_spacer()
        self.tb_action("Raw TIFF…", "The stored image unchanged, with its pixel size in the TIFF tags", self._raw_tiff)
        self.tb_action("Export…", "Figure with scale bar and outlines, live preview (Ctrl+E)", self._export)

        self.canvas = TileCanvas()
        self.canvas.hovered.connect(self._hover)
        self.canvas.clicked.connect(self._clicked)
        self.canvas.context_requested.connect(self._menu)
        self.canvas.levels_changed.connect(self._bar_moved)
        from ..annotate import Annotations
        self.annotations = Annotations(self, self.canvas, self.images[0].source)
        self.body.addWidget(self.canvas)
        self._draw()
        self._update_note()

    @property
    def img(self):
        """The image on screen (the first one when side by side): exports and the raw TIFF use it."""
        return self.field.image_for(self.detector)

    @property
    def levels(self) -> tuple[float, float]:
        return self._levels[self.img.detector]

    @levels.setter
    def levels(self, lv):
        self._levels[self.img.detector] = tuple(lv)

    def _update_note(self):
        im = self.img
        rows, cols = im.data.shape[:2]
        n_shown = sum(1 for s in self.shapes if not s.covers_field)
        dets = (" + ".join(i.detector for i in self.images) if self.side_by_side else (im.detector or "image"))
        more = (f" ({len(self.images)} images: Image ▾ switches)" if len(self.images) > 1 and not self.side_by_side
                else "")
        self.note.setText(f"{self.field.name}: {dets}{more}, {cols} × {rows} px of {self.px:.4g} × {self.py:.4g} µm "
                          f"({self.width_um:.4g} × {self.height_um:.4g} µm), stored {im.data.dtype}. "
                          f"{n_shown} of {len(self.field.analyses)} analyses outlined"
                          + (f"; {len(self.region_notes)} not drawn (hover the note)" if self.region_notes else "")
                          + ". Display levels are display-only.")
        self.note.setToolTip("\n".join(self.region_notes))

    def _image_setter(self, detector):
        def slot(*_):
            self.set_image(detector)
        return slot

    def set_image(self, detector: str | None):
        """Show one detector's image (its label), or every image side by side (None). The zoom is kept."""
        if detector is None:
            self.side_by_side = True
        else:
            self.side_by_side = False
            self.detector = detector
            from ..widgets import settings
            settings().setValue("field_detector", detector)
        acts = getattr(self, "image_actions", {})
        if (None if self.side_by_side else self.detector) in acts:
            acts[None if self.side_by_side else self.detector].setChecked(True)
        self._draw()
        self._update_note()
        self.touched.emit()

    # ------------------------------------------------------------------ drawing
    def _tile_image(self, key: str):
        return self.field.image_for(key) if self.side_by_side else self.img

    def _draw(self):
        shown = self.images if self.side_by_side else [self.img]
        specs = []
        for im in shown:
            rows, cols = im.data.shape[:2]
            specs.append(TileSpec(im.detector if self.side_by_side else "image", f"{self.field.name}  ({im.detector})",
                                  cols * im.pixel_um_x if np.isfinite(im.pixel_um_x) else self.width_um,
                                  rows * im.pixel_um_y if np.isfinite(im.pixel_um_y) else self.height_um,
                                  values=im.data, cmap=colormap("gray"), levels=self._levels[im.detector],
                                  tooltip=im.source))
        self.canvas.set_tiles(specs, columns=len(specs), colorbar=len(specs) == 1)
        self._draw_shapes()

    def _shape_um(self, s):
        return (s.x * self.px, s.y * self.py, s.width * self.px, s.height * self.py)

    def _draw_shapes(self):
        if not self.show_outlines:
            self.canvas.set_shapes([])
            return
        out = []
        pal = theme.element_palette()
        for i, s in enumerate(self.shapes):
            if s.covers_field and not self.full_field:
                continue
            an = self.by_name.get(s.analysis)
            col = theme.tokens().action if (an is not None and an.is_map) else pal[i % len(pal)]
            from ...plot.image import _label_text
            out.append((s.kind, self._shape_um(s), col, _label_text(s.analysis, self.label_mode),
                        s.analysis == self._hover_name))
        self.canvas.set_shapes(out)

    def _toggle_outlines(self, on):
        self.show_outlines = on
        self._draw_shapes()

    @property
    def show_labels(self) -> bool:
        return self.label_mode != "none"

    def _label_setter(self, key):
        def slot(*_):
            self.label_mode = key
            self._draw_shapes()
            self.touched.emit()
        return slot

    def _levels_setter(self, key):
        def slot(*_):
            for im in (self.images if self.side_by_side else [self.img]):
                d = im.data
                lv = {"auto": auto_levels(d, (0.1, 99.9)), "full": dtype_range(d),
                      "minmax": (float(d.min()), float(d.max()) if d.max() > d.min() else float(d.min()) + 1)}[key]
                self._levels[im.detector] = lv
                self.canvas.set_levels(im.detector if self.side_by_side else "image", *lv)
        return slot

    def _bar_moved(self, key, lo, hi):
        self._levels[self._tile_image(key).detector] = (lo, hi)
        self.touched.emit()

    # ------------------------------------------------------------------ mouse
    def shape_at(self, x_um: float, y_um: float):
        """The analysis outline under a point (smallest area first; spots and lines within a few pixels)."""
        tol = HIT_PX * max(self.px, self.py)
        hits = []
        for s in self.shapes:
            if s.covers_field and not self.full_field:
                continue
            x, y, w, h = self._shape_um(s)
            if s.kind == "area" and x <= x_um <= x + w and y <= y_um <= y + h:
                hits.append((w * h, s))
            elif s.kind == "spot" and np.hypot(x_um - x, y_um - y) <= tol:
                hits.append((0.0, s))
            elif s.kind == "line":
                p, q = np.array([x, y]), np.array([x + w, y + h])
                d = q - p
                t = np.clip(np.dot([x_um - x, y_um - y], d) / max(np.dot(d, d), 1e-12), 0, 1)
                if np.hypot(*(p + t * d - [x_um, y_um])) <= tol:
                    hits.append((0.0, s))
        return min(hits, key=lambda h: h[0])[1] if hits else None

    def _hover(self, key, x, y):
        if not key or not np.isfinite(x):
            self.readout.emit("")
            if self._hover_name is not None:
                self._hover_name = None
                self._draw_shapes()
            return
        im = self._tile_image(key)
        px = im.pixel_um_x if np.isfinite(im.pixel_um_x) else self.px
        py = im.pixel_um_y if np.isfinite(im.pixel_um_y) else self.py
        c, r = int(np.floor(x / px)), int(np.floor(y / py))
        rows, cols = im.data.shape[:2]
        val = (f"{im.detector} stored value {im.data[r, c]}" if (0 <= r < rows and 0 <= c < cols)
               else "outside the image")
        s = self.shape_at(x, y) if self.show_outlines else None
        name = s.analysis if s else None
        if name != self._hover_name:
            self._hover_name = name
            self._draw_shapes()
        extra = f"  |  {name}: click to open, Ctrl+click to compare" if name else ""
        self.readout.emit(f"x {x:.2f} µm, y {y:.2f} µm  |  pixel row {r}, col {c}: {val}{extra}")

    def _clicked(self, key, x, y, ctrl):
        s = self.shape_at(x, y) if self.show_outlines else None
        if s is None:
            return
        an = self.by_name.get(s.analysis)
        if an is None:
            return
        if ctrl and an.spectrum is not None:
            self.ws.compare([an.spectrum])
        else:
            self.ws.open_node(self.project, an, pin=False)

    def _menu(self, key, gpos, x, y):
        menu = QMenu(self)
        s = self.shape_at(x, y) if self.show_outlines else None
        if s is not None and s.analysis in self.by_name:
            an = self.by_name[s.analysis]
            menu.addAction(f"Open {s.analysis}", lambda: self.ws.open_node(self.project, an, pin=True))
            if an.spectrum is not None:
                menu.addAction(f"{s.analysis} → Compare", lambda: self.ws.compare([an.spectrum]))
            menu.addSeparator()
        if len(self.images) > 1:
            im_menu = menu.addMenu("Image")
            for one in self.images:
                a = im_menu.addAction(one.detector, self._image_setter(one.detector))
                a.setCheckable(True)
                a.setChecked(not self.side_by_side and one.detector == self.detector)
            a = im_menu.addAction("Side by side", self._image_setter(None))
            a.setCheckable(True)
            a.setChecked(self.side_by_side)
        self.annotations.fill_menu(menu, key, x, y)
        menu.addSeparator()
        a = menu.addAction("Outline whole-field analyses", self._toggle_full)
        a.setCheckable(True)
        a.setChecked(self.full_field)
        menu.addAction("View all", self.canvas.view_all)
        menu.addSeparator()
        menu.addAction("Export figure…", self._export)
        menu.addAction("Export raw TIFF…", self._raw_tiff)
        menu.addAction("Copy view as image", lambda: self.ws.copy_image(self.canvas.grab_image()))
        menu.exec(gpos)

    def _toggle_full(self):
        self.full_field = not self.full_field
        self._draw_shapes()

    # ------------------------------------------------------------------ contract
    def key(self) -> str:
        return f"field:{self.project.path}::{self.field.h5path}"

    def title(self) -> str:
        return self.field.name

    def tooltip(self) -> str:
        return f"{self.project.path.name}: field {self.field.name} ({len(self.field.analyses)} analyses)"

    def beam_kev(self):
        ipr = self.field.ipr or {}
        if "KVolt" in ipr:
            return float(ipr["KVolt"]) / 10.0
        return max((a.spectrum.hv_kv for a in self.field.analyses if a.spectrum is not None), default=None)

    def edax_zs(self):
        return sorted({z for a in self.field.analyses if a.spectrum is not None for z in a.spectrum.z_identified})

    def details_nodes(self):
        return [self.field]

    def names_changed(self, old_labels):
        """The outlines are named after their analyses, the image after the field."""
        self.shapes, self.region_notes = analysis_regions(self.field.analyses, self.img.data.shape)
        self.by_name = {a.name: a for a in self.field.analyses}
        self._hover_name = None
        self._draw()
        self._update_note()

    def restyle(self):
        self.canvas.restyle()
        self._draw()

    def _export(self):
        self.ws.export_figure(self)

    def _raw_tiff(self):
        from ...export.image import write_raw_tiff
        from ...export.paths import safe_name
        f = self.field
        path = self.ws.ask_save(self.project, "Raw TIFF (stored array, unchanged)", "TIFF (*.tif)",
                                f"{safe_name(f.name)}_{safe_name(self.img.detector)}_raw.tif")
        if path is None:
            return
        files = self.ws.guarded_write(lambda: write_raw_tiff(self.img, path.with_suffix(".tif")), path.parent)
        if files:
            self.message.emit(f"wrote {files[0].name} (+ JSON) → {path.parent}")

    ROTATIONS = {"none": 0, "90° left": 90, "180°": 180, "90° right": 270}

    def visible_crop(self):
        """Whole-pixel (r0, r1, c0, c1) of the image area on screen, or None when the whole image is shown."""
        vr = self.canvas.view_range()
        if vr is None:
            return None
        rows, cols = self.img.data.shape[:2]
        (x0, x1), (y0, y1) = vr
        c0, c1 = max(0, int(np.floor(x0 / self.px + 1e-9))), min(cols, int(np.ceil(x1 / self.px - 1e-9)))
        r0, r1 = max(0, int(np.floor(y0 / self.py + 1e-9))), min(rows, int(np.ceil(y1 / self.py - 1e-9)))
        if c1 <= c0 or r1 <= r0 or (r0, r1, c0, c1) == (0, rows, 0, cols):
            return None
        return (r0, r1, c0, c1)

    def figure_request(self) -> FigureRequest:
        from ...core.image import Geometry
        from ...plot.image import (INFO_ITEMS, LINESTYLES, REGION_COLOR_MODES, MicrographOptions, draw_micrograph,
                                   figure_height_mm)
        fld = self.field
        img = self.img
        crop = self.visible_crop()
        names = [s.analysis for s in self.shapes if self.full_field or not s.covers_field]
        info_names = {"detector": "Detector", "hv": "kV", "wd": "Working distance", "hfw": "Field width",
                      "mag": "Magnification", "date": "Date"}
        label_modes = {"full names": "name", "short (SA3, LM1, L1)": "short", "numbers": "number", "none": "none"}
        current_label = next(k for k, v in label_modes.items() if v == self.label_mode)

        def opts_for(w, s):
            geom = Geometry(crop if (crop is not None and s.get("crop", True)) else None,
                            self.ROTATIONS.get(s.get("rotate", "none"), 0))
            length = float(s.get("scale_length", 0.0))
            items = tuple(k for k in INFO_ITEMS if info_names[k] in s.get("info_items", []))
            lo, hi = self._levels[s.get("detector", img.detector)]
            return MicrographOptions(
                levels=DisplayLevels(lo, hi, 1.0), geometry=geom, scale_bar=bool(s.get("scale_bar", True)),
                scale_length_um=length if length > 0 else None, scale_position=s.get("scale_position", "lower right"),
                scale_color=s.get("scale_color", "white"), scale_box=bool(s.get("scale_box", False)),
                scale_font_pt=float(s.get("label_pt", 8.0)),
                info_bar=bool(s.get("info_bar", True)) and bool(items), info_items=items or ("detector",),
                regions=bool(s.get("regions", True)), regions_full_field=self.full_field,
                regions_include=list(s.get("which", names)), region_label=label_modes.get(s.get("labels"), "name"),
                region_label_place=s.get("label_place", "inside"), region_label_box=bool(s.get("label_box", False)),
                region_color=s.get("region_color", "orange"),
                region_color_mode=s.get("color_mode", "one colour"),
                region_font_pt=float(s.get("label_pt", 8.0)), region_line_pt=float(s.get("line_pt", 1.0)),
                region_linestyle=s.get("linestyle", "dashed"), title=s.get("title", ""), width_mm=w,
                detector=s.get("detector", img.detector))

        def draw(fig, s):
            return draw_micrograph(fig, fld, opts_for(s["width_mm"], s), s["style"],
                                   annotations=self.annotations.for_export(s))

        options = []
        if crop is not None:
            r0, r1, c0, c1 = crop
            options.append(ExportOption("crop", "Only the area on screen", True,
                                        f"Crop to rows {r0}–{r1 - 1}, columns {c0}–{c1 - 1} (whole pixels; recorded "
                                        "in the JSON). Untick for the whole image."))
        if len(self.images) > 1:
            options.append(ExportOption("detector", "Image", [img.detector] + [i.detector for i in self.images
                                                                               if i.detector != img.detector],
                                        "Which electron image (the one on screen first)", remember=False))
        options += [
            ExportOption("rotate", "Rotate", list(self.ROTATIONS),
                         "Exact 90° turns of the stored pixels (numpy.rot90, no interpolation; recorded)"),
            self.annotations.export_option(),
            ExportOption("regions", "Outlines", True, "Where each analysis was acquired", group="Analyses"),
            ExportOption("which", "Which", [(n, True) for n in names],
                         "Tick the analyses to outline", kind="multi"),
            ExportOption("labels", "Labels", [current_label] + [k for k in label_modes if k != current_label],
                         "Text next to each outline"),
            ExportOption("label_place", "Label place", ["inside", "above", "below", "right"],
                         "Preferred place; a label that would overlap another one moves to the next free place"),
            ExportOption("label_pt", "Text size", 8.0, "Size of the labels and the scale bar text",
                         range=(4.0, 24.0, 0.5), suffix=" pt"),
            ExportOption("label_box", "Dark box behind labels", False, "Readable on any background"),
            ExportOption("color_mode", "Colours", list(REGION_COLOR_MODES),
                         "One colour for all, one per kind (area, spot, line, map), or each its own"),
            ExportOption("region_color", "Colour", "orange", "The colour of the outlines (one colour)", kind="color"),
            ExportOption("linestyle", "Outline", list(LINESTYLES), "Line style of the area outlines"),
            ExportOption("line_pt", "Line width", 1.0, "Width of the outlines", range=(0.3, 4.0, 0.1), suffix=" pt"),
            ExportOption("scale_bar", "Scale bar", True, "Its length is exact in the image's micrometres",
                         group="Scale bar"),
            ExportOption("scale_length", "Length", 0.0, "0 = automatic (≤ 20 % of the width)", range=(0.0, 5000.0, 1.0),
                         suffix=" µm"),
            ExportOption("scale_position", "Position", ["lower right", "lower left", "upper right", "upper left"],
                         "Corner of the scale bar"),
            ExportOption("scale_color", "Colour", "white", "Colour of the bar and its label", kind="color"),
            ExportOption("scale_box", "Box behind it", False, "A contrasting box behind the bar and its label"),
            ExportOption("info_bar", "Info bar", True, "The black band under the image", group="Info bar"),
            ExportOption("info_items", "Shows", [(info_names[k], k in ("detector", "hv", "wd", "hfw", "date"))
                                                for k in INFO_ITEMS], "What the info bar lists", kind="multi")]
        return FigureRequest(
            what=f"Field {fld.name}", suggested_name=f"{fld.name}_{img.detector}",
            folder=self.ws.default_dir(self.project), draw=draw, width_mm=85,
            height_for=lambda w, s: figure_height_mm(fld, opts_for(w, s)), options=options, kind="field")
