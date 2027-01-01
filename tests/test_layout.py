"""Layout of the views: what keeps them readable with many maps and many marked elements. The note under a view on
one line with its sentences behind Details; the messages of a composition behind one button; map tiles of one size;
the legend of a profile in columns; a spectrum scrolled by its axes and reset by View all; line labels near their
lines; right-click menus within a dozen rows; the Elements panel."""

import re

import numpy as np
import pyqtgraph as pg
import pytest
from PySide6.QtCore import QPoint, QPointF, Qt
from PySide6.QtGui import QColor
from PySide6.QtTest import QTest

from edspresso.gui import plotkit, theme
from edspresso.io.elements import symbol
from tests.test_gui_exports import _spectra_view
from tests.test_gui_views import _map_view, _open_maps, app, settle, win  # noqa: F401  (fixtures)

MANY = [6, 8, 9, 11, 12, 13, 14, 16, 17, 19, 22, 26, 28, 29, 30, 40, 42, 43, 83]  # the marks of a crowded real map
MAX_ROWS = 12  # of a menu, separators not counted (house rule: a menu is read at a glance)


def _rows(menu):
    return [a for a in menu.actions() if not a.isSeparator()]


class _Drag:
    """A left-button drag between two scene points, as pyqtgraph hands it to a ViewBox."""

    def __init__(self, start: QPointF, end: QPointF):
        self._a, self._b = start, end

    def button(self):
        return Qt.MouseButton.LeftButton

    def modifiers(self):
        return Qt.KeyboardModifier.NoModifier

    def accept(self):
        pass

    def scenePos(self):
        return self._b

    def lastScenePos(self):
        return self._a

    def buttonDownScenePos(self):
        return self._a

    def isStart(self):
        return False

    def isFinish(self):
        return True


# ------------------------------------------------------------------------------------------------ panels
def test_a_squeezed_project_panel_gets_its_width_back_when_the_window_has_room(app, win):
    from edspresso.gui import main_window as mw

    win.resize(1700, 940)
    settle(app)
    win._reset_layout()
    settle(app)
    assert win.nav_dock.isVisible() and win.el_dock.isVisible() and not win.tabifiedDockWidgets(win.nav_dock)
    win.resizeDocks([win.nav_dock], [90], Qt.Orientation.Horizontal)  # what a small window leaves of the panel
    settle(app)
    assert win.nav_dock.width() < mw.NAV_USABLE_PX
    win.resize(1800, 940)  # room again
    settle(app)
    assert abs(win.nav_dock.width() - mw.NAV_PX) <= 4

    # a width the names can be read at is left where the user put it
    win.resizeDocks([win.nav_dock], [190], Qt.Orientation.Horizontal)
    settle(app)
    kept = win.nav_dock.width()
    assert mw.NAV_USABLE_PX <= kept < mw.NAV_PX - 20
    win.resize(1850, 940)
    settle(app)
    assert win.nav_dock.width() == kept

    # a hidden panel stays hidden; a window made narrower changes nothing
    win.resizeDocks([win.nav_dock], [90], Qt.Orientation.Horizontal)
    settle(app)
    squeezed = win.nav_dock.width()
    win.resize(1840, 940)
    settle(app)
    assert win.nav_dock.width() == squeezed
    win.nav_dock.hide()
    win.resize(1900, 940)
    settle(app)
    assert not win.nav_dock.isVisible()


# ------------------------------------------------------------------------------------------------ notes
def test_the_note_under_a_view_is_one_line_with_the_whole_text_behind_details(app):
    from edspresso.gui.widgets import NoteLine, NotesWindow
    note = NoteLine("Notes of a test")
    note.resize(1200, 24)
    parts = ["First fact of the view, in a full sentence.", "Second fact, which is long enough not to fit the line."]
    short = "first fact of the view · second fact of the view · third fact of the view · fourth fact of the view"
    note.setText(" ".join(parts), short=short.replace(" · ", "  ·  "), parts=parts)
    assert note.text() == " ".join(parts)  # always the whole text
    assert note.shown_text() == short and not note.more.isHidden()  # the short line; Details offered
    assert not note.line.wordWrap()
    note.resize(300, 24)
    assert note.shown_text().endswith("…") and 3 < len(note.shown_text()) < len(short)  # cut, never wrapped
    win_ = note.show_details()
    try:
        assert isinstance(win_, NotesWindow) and not win_.isModal()  # a read-only window never blocks the app
        assert all(p in win_.body.text() for p in parts)
        note.setText("Changed.", parts=["Changed."])
        assert "Changed." in win_.body.text()  # the open window follows
    finally:
        win_.close()
    note.resize(900, 24)
    note.setText("Short and whole.")
    assert note.shown_text() == "Short and whole." and note.more.isHidden()  # nothing more to show: no button
    note.setText("")
    assert note.isHidden()


def test_the_map_note_is_one_line_and_the_messages_of_a_composition_are_behind_one_button(app, win):
    mv, _ = _map_view(win, app)
    m = mv.m
    line = mv.note.shown_text()
    assert line.startswith(f"{m.n_points} × {m.n_lines} px") and " · " in line and "\n" not in line
    assert mv.note.text().endswith("Display levels and colours are display-only.") and len(mv.note.text()) > len(line)
    assert mv.note.height() < 40  # one line, whatever the note holds
    # the composition panel: one button, the notes in a window that does not block
    cp = mv.composition
    assert not cp.notes_window.isModal() and cp.notes_window.isHidden()
    warn, err = theme.tone_color("warning"), theme.tone_color("error")
    cp._set_notes("<br>".join([f"<span style='color:{warn}'>! check this</span>",
                               f"<span style='color:{err}'>✗ this cannot be</span>", "method: a plain remark"]))
    assert cp.note_counts() == (1, 1)
    assert cp.notes_button.text() == f"{theme.TONE_GLYPH['error']} 2 to check" and cp.notes_button.property("tone") == "error"
    assert "check this" in cp.notes_button.toolTip() and "this cannot be" in cp.notes_button.toolTip()
    cp._set_notes(f"<span style='color:{warn}'>! check this</span><br>method: a plain remark")
    assert cp.notes_button.text() == f"{theme.TONE_GLYPH['warning']} 1 to check"
    assert cp.notes_button.property("tone") == "warning"
    cp._set_notes("method: a plain remark")
    assert cp.notes_button.text() == "Notes" and cp.notes_button.property("tone") == "" and cp.notes_button.isEnabled()
    cp._set_notes("", busy=True)
    assert cp.notes_button.text() == "computing…" and not cp.notes_button.isEnabled()
    cp._set_notes("method: a plain remark")
    cp.notes_button.click()
    settle(app)
    try:
        assert not cp.notes_window.isHidden() and "a plain remark" in cp.notes_window.body.text()
    finally:
        cp.notes_window.close()
    # a real selection: the button says how many messages its notes hold
    mv.select_box(2, 8, 3, 12, wait=True)
    mv.bottom.setCurrentWidget(cp)
    win.jobs.wait(60)
    settle(app)
    n = sum(cp.note_counts())
    assert (cp.notes_button.text() == "Notes") if n == 0 else re.fullmatch(rf". {n} to check", cp.notes_button.text())


def test_the_composition_sign_names_what_auto_id_finds_and_is_not_marked(app, win):
    """One check in the app: the Composition tab reads the list of Auto ID. Everything of that list marked: no
    message about an element left out. One of them unmarked: one amber line that names it with a link to mark it,
    counted on the button (a small sign, the table stays the tab)."""
    from edspresso.core import autoid
    mv, _ = _map_view(win, app)
    cp, m = mv.composition, mv.m
    mv.select_box(0, m.n_lines - 1, 0, m.n_points - 1, wait=True)
    mv.bottom.setCurrentWidget(cp)
    coat = set(cp.coat()[0])
    found = sorted(f.z for f in autoid.identify(mv.sel_spec).found)
    free = [z for z in found if z not in coat]
    assert len(free) >= 2, found

    def notes(zs):
        win.elements.set(zs)
        win.jobs.wait(60)
        settle(app)
        cp.refresh(wait=True)
        settle(app)
        return cp.notes.text().split("<br>")

    assert not [ln for ln in notes(found) if "is seen in the spectrum" in ln]
    before = sum(cp.note_counts())
    gone = free[-1]
    said = [ln for ln in notes([z for z in found if z != gone]) if "is seen in the spectrum" in ln]
    assert len(said) == 1 and f"{symbol(gone)} is seen in the spectrum" in said[0], said
    assert f"color:{theme.tone_color('warning')}'" in said[0]  # to check, not an error
    assert f"<a href='mark:{gone}'>Mark {symbol(gone)}</a>" in said[0]
    n = sum(cp.note_counts())
    assert n >= 1 and re.fullmatch(rf". {n} to check", cp.notes_button.text())
    assert f"{symbol(gone)} is seen in the spectrum" in cp.notes_button.toolTip()
    cp._link(f"mark:{gone}")  # the link of the line
    assert gone in win.elements.zs
    win.jobs.wait(60)
    settle(app)
    cp.refresh(wait=True)
    settle(app)
    assert "is seen in the spectrum" not in cp.notes.text() and sum(cp.note_counts()) <= max(before, n - 1)


def test_the_composition_table_is_as_wide_as_its_tab_with_a_bar_beside_each_number(app):
    """The table of the Composition tab takes the width of the tab: the columns of the spectra share what the others
    leave, all the same, never narrower than their numbers. Beside each number a bar as long as the value over the
    largest of the table: read off the painted pixels and compared with the numbers of the cells. Compositions of
    synthetic glass spectra (those of tests/test_composition_tools)."""
    from edspresso.core import composition as C
    from edspresso.gui.composition_panel import BAR_MIN_PX, BAR_PAD_PX, BAR_ROLE, NO_VALUE, VALUE_MIN_PX, _BarDelegate
    from edspresso.io import open_project
    from tests.test_composition_tools import AL, CA, DATA, GLASS, NA, O, SI, _calibration, _emitted, _panel
    proj = open_project(DATA / "synthetic.edaxh5")
    try:
        template = next(a.spectrum for _, _, a in proj.iter_analyses() if a.spectrum is not None)
        cal, zs = _calibration(template), [O, NA, AL, SI, CA]
        comps = [(f"region {k + 1} of a glass with a long name, rows 20 to 79", C.compose(
            _emitted(template, GLASS, zs, 300 + k, f"layout{k}"), zs, cal, check=False)) for k in range(5)]
    finally:
        proj.close()
    panel = _panel(app, comps[:1], "oxwt")
    t = panel.table
    panel.resize(1000, 360)
    panel.show()
    settle(app)
    try:
        assert panel._value_cols == [1] and t.rowCount() >= 4

        def widths():
            return [t.columnWidth(c) for c in range(t.columnCount())]

        def whole():  # no cell cut: every column holds its widest cell
            return all(t.columnWidth(c) >= t.sizeHintForColumn(c) for c in range(t.columnCount()))

        assert abs(sum(widths()) - t.viewport().width()) <= 1 and whole()  # as wide as the tab
        assert t.columnWidth(1) > 3 * t.columnWidth(0)  # the room goes to the column of the spectrum
        # the bars: the value over the largest value of the table; none for the total
        rows = range(t.rowCount() - 1)
        vals = {r: float(t.item(r, 1).text()) for r in rows if t.item(r, 1).text() not in NO_VALUE}
        top = max(vals.values())
        assert len(vals) >= 3 and top > 0
        for r in rows:
            assert t.item(r, 1).data(BAR_ROLE) == (pytest.approx(vals[r] / top) if r in vals else None)
        assert t.item(t.rowCount() - 1, 0).text() == "Total" and t.item(t.rowCount() - 1, 1).data(BAR_ROLE) is None
        assert t.item(0, 2).data(BAR_ROLE) is None  # the ± column: no bar
        # ... as painted: along the middle of a row the bar starts after the padding and has its length
        img = t.viewport().grab().toImage()
        ratio = img.devicePixelRatio()
        for r in sorted(vals, key=vals.get)[-3:]:
            it = t.item(r, 1)
            rect = t.visualItemRect(it)
            room = _BarDelegate.bar_room(rect.width(), t.fontMetrics().horizontalAdvance(it.text()))
            assert room >= BAR_MIN_PX
            y = rect.center().y()

            def colour(x):
                return img.pixelColor(int(x * ratio), int(y * ratio)).rgb()

            ground = colour(rect.left() + 2)  # the padding before the bar: the row itself
            length = room * vals[r] / top
            x, painted = rect.left() + BAR_PAD_PX + 1, 0
            while x < rect.right() and colour(x) != ground:
                x, painted = x + 1, painted + 1
            assert abs(painted - length) <= 3, (t.item(r, 0).text(), painted, length)
        # the tab resized: the table follows
        panel.resize(700, 360)
        settle(app)
        assert abs(sum(widths()) - t.viewport().width()) <= 1 and whole()
        # five spectra in a narrow tab: equal columns, headers cut with … and whole in their tooltips, the numbers
        # whole, and the table scrolls when even that does not fit
        panel.results = [(lab, comp, "") for lab, comp in comps]
        panel.render()
        settle(app)
        values = panel._value_cols
        assert len(values) == 5 and len({t.columnWidth(c) for c in values}) == 1
        assert t.columnWidth(values[0]) >= VALUE_MIN_PX and whole()
        head = t.horizontalHeader()
        assert head.textElideMode() == Qt.TextElideMode.ElideRight
        assert t.columnWidth(values[0]) < head.sectionSizeHint(values[0])  # the long names do not fit: cut
        assert all("rows 20 to 79" in t.horizontalHeaderItem(c).toolTip() for c in values)
        assert sum(widths()) >= t.viewport().width() - len(values)  # the width of the tab, or more and it scrolls
        panel.resize(1600, 360)
        settle(app)
        assert abs(sum(widths()) - t.viewport().width()) <= len(values) and whole()
    finally:
        panel.close()
        settle(app)


def test_a_single_spectrum_named_above_the_plot_has_no_legend(app, win):
    """Under a map the line above the plot names the spectrum shown: a legend of one entry would repeat it. Two
    curves: the legend is back. The user's choice (Display > Legend) is kept apart from what is shown."""
    mv, _ = _map_view(win, app)
    pl = mv.spec
    old = pl.legend_on
    try:
        pl.set_legend_visible(True, remember=False)
        assert pl.named_beside and len([c for c in pl.curves() if c.visible]) == 1
        assert "whole map" in mv.sel_label.text() and pl.curves()[0].label.startswith("whole map")
        assert pl.legend_on and not pl.legend.isVisible()
        menu = mv.spec_menu(mv.mapToGlobal(mv.rect().center()), 1.5)
        legend = next(a for sub in menu.actions() if sub.menu() for a in sub.menu().actions() if a.text() == "Legend")
        assert legend.isChecked() and "a single one is named in the line above the plot" in legend.toolTip()
        mv.select_box(2, 8, 3, 12, wait=True)
        win.jobs.wait(60)
        settle(app)
        assert len([c for c in pl.curves() if c.visible]) >= 2 and pl.legend.isVisible()
        pl.set_legend_visible(False, remember=False)
        assert not pl.legend.isVisible() and not pl.legend_on
        pl.set_legend_visible(True, remember=False)
        mv.whole_map()
        win.jobs.wait(60)
        settle(app)
        assert len([c for c in pl.curves() if c.visible]) == 1 and not pl.legend.isVisible()
        # a plot whose view names nothing beside it keeps the legend of its single spectrum
        v = _spectra_view(win, app)
        v.plot.set_legend_visible(True, remember=False)
        assert not v.plot.named_beside and v.plot.legend.isVisible()
    finally:
        pl.set_legend_visible(old, remember=False)


# ------------------------------------------------------------------------------------------------ map tiles
def test_map_tiles_have_one_size_whatever_their_titles(app, win):
    mv, _ = _map_view(win, app)

    def sizes():
        QTest.qWait(250)  # the relayout timer of the canvas
        settle(app)
        rects = [mv.canvas.tiles[k].box.sceneBoundingRect() for k in mv.canvas._order]
        return np.array([[r.width(), r.height()] for r in rects])

    titles = [mv.canvas.tiles[k].spec.title for k in mv.canvas._order]
    assert len(titles) > 6 and max(map(len, titles)) >= 3 * min(map(len, titles))  # short and long titles
    for step in ("as opened", "smaller window", "single and back"):
        if step == "smaller window":
            win.resize(1200, 760)
        elif step == "single and back":
            mv.set_mode("single")
            settle(app)
            mv.set_mode("grid")
        s = sizes()
        assert np.ptp(s[:, 0]) <= 1.0 and np.ptp(s[:, 1]) <= 1.0, (step, s)
        assert s[0, 0] > 40
    # under an image, over its extent only: black, so a pixel without a value is dark in both schemes
    tile = mv.canvas.tiles[mv.canvas._order[0]]
    assert tile.backing.isVisible() and tile.backing.brush().color().name() == QColor(theme.IMAGE_BG).name()
    r = tile.backing.rect()
    assert (r.x(), r.y(), r.width(), r.height()) == pytest.approx((0, 0, mv.width_um, mv.height_um))
    assert tile.backing.zValue() < tile.image.zValue() and not tile.box.background.isVisible()


def test_the_profile_legend_takes_columns_and_the_grid_leaves_total_counts_out(app, win):
    from edspresso.gui.profiles import LEGEND_MARGIN_PX, LEGEND_ROW_PX
    mv, _ = _map_view(win, app)
    mv._line(mv.canvas._order[0], 0.1 * mv.width_um, 0.3 * mv.height_um, 0.9 * mv.width_um, 0.6 * mv.height_um)
    mv.bottom.setCurrentIndex(2)
    win.jobs.wait(30)
    settle(app)
    pp = mv.profile_panel
    shown = mv.profile_layers()
    assert len(shown) >= 6 and all(ly.kind != "total" for ly in shown)  # next to element maps: not the total counts
    rows = max(2, (pp.scroll.viewport().height() - LEGEND_MARGIN_PX) // LEGEND_ROW_PX)
    assert pp.legend_columns(1) == 1 and pp.legend_columns(rows) == 1 and pp.legend_columns(rows + 1) == 2
    assert pp.legend_columns(5 * rows) == 5
    assert pp.legend is not None and pp.legend.columnCount == pp.legend_columns(len(pp.shown()))
    # the total counts are profiled when they are the map shown
    mv.single_key = "total"
    mv.set_mode("single")
    assert [ly.kind for ly in mv.profile_layers()] == ["total"]


# ------------------------------------------------------------------------------------------------ spectrum
def test_an_axis_drag_scrolls_the_spectrum_and_view_all_brings_it_back(app, win):
    mv, _ = _map_view(win, app)
    pl = mv.spec
    box = pl.box
    settle(app)
    pl.view_all()
    settle(app)
    (x0, x1), (y0, y1) = box.viewRange()
    canvas_range = mv.canvas.view_range()
    # the header: Keep regions, then View all, then Whole map, on one line
    at = [b.mapTo(mv, QPoint(0, 0)) for b in (mv.keep_box, mv.view_all_button, mv.whole_button)]
    assert at[0].x() < at[1].x() < at[2].x() and abs(at[1].y() - at[2].y()) <= 2
    # a drag along the energy axis: the plot follows the pointer, the counts axis does not move
    a, b = box.mapViewToScene(QPointF(2.0, 0.0)), box.mapViewToScene(QPointF(3.0, 0.0))
    box.mouseDragEvent(_Drag(a, b), axis=0)
    (u0, u1), (v0, v1) = box.viewRange()
    assert u0 == pytest.approx(x0 - 1.0, abs=0.02) and u1 == pytest.approx(x1 - 1.0, abs=0.02)
    assert (v0, v1) == pytest.approx((y0, y1))
    # a drag along the counts axis: up and down only
    dy = 0.2 * (y1 - y0)
    a, b = box.mapViewToScene(QPointF(0.0, y0)), box.mapViewToScene(QPointF(0.0, y0 + dy))
    box.mouseDragEvent(_Drag(a, b), axis=1)
    (w0, w1), (z0, z1) = box.viewRange()
    assert (w0, w1) == pytest.approx((u0, u1))
    assert z0 == pytest.approx(v0 - dy, rel=0.02, abs=1e-6 * (y1 - y0)) and z1 - z0 == pytest.approx(v1 - v0, rel=1e-6)
    # View all: the whole spectrum again; the maps keep their own view
    mv.view_all_button.click()
    settle(app)
    (r0, r1), (s0, s1) = box.viewRange()
    assert (r0, r1) == pytest.approx((x0, x1), abs=1e-6) and (s0, s1) == pytest.approx((y0, y1), rel=1e-6)
    assert mv.canvas.view_range() == canvas_range


def test_line_labels_stay_near_their_lines_when_many_elements_are_marked(app, win):
    win.elements.set(MANY)
    v = _spectra_view(win, app)
    pl = v.plot
    pl.view_all()
    settle(app)
    kev_per_px = (pl.x_range()[1] - pl.x_range()[0]) / pl.box.width()
    texts = [it for it in pl._marker_items if isinstance(it, pg.TextItem)]
    in_view = [m for m in pl._markers if pl.x_range()[0] <= m[0] <= pl.x_range()[1]]
    assert 8 <= len(texts) < len(in_view)  # the main lines are named, not every line
    for t in texts:
        name = t.textItem.toPlainText()
        nearest = min(abs(m[0] - t.pos().x()) for m in in_view if m[2] == name)
        assert nearest / kev_per_px <= plotkit.LABEL_REACH_PX + 1.5, (name, nearest / kev_per_px)
    main_named = {t.textItem.toPlainText() for t in texts} & {m[2] for m in in_view if m[1] == 1}  # rank 1: main
    assert len(main_named) >= 8
    # zoomed in on a crowded part, the lines left out get their labels
    before = {t.textItem.toPlainText() for t in texts}
    pl.set_x_range(0.2, 3.0)
    settle(app)
    zoomed = {it.textItem.toPlainText() for it in pl._marker_items if isinstance(it, pg.TextItem)}
    low = {m[2] for m in pl._markers if 0.2 <= m[0] <= 3.0}
    assert len(zoomed) > len(before & low)


def test_the_sum_peaks_option_draws_a_dozen_markers_at_most(app, win):
    """Lines > Sum peaks with many marked elements: the pairs of the lines that stand in the spectra shown, in the
    three views, not the hundreds of pairs of marked lines."""
    from edspresso.core import identify
    win.elements.set(MANY)

    def sums(markers):
        return [m for m in markers if m[4] == "dot" and (" + " in m[2] or m[2].endswith("×2"))]

    try:
        win.elements.set_option("sums", True)
        v = _spectra_view(win, app)
        settle(app)
        beam = v.beam_kev()
        every = identify.sum_peaks(MANY, beam)
        assert len(every) > 100
        shown = [e.spectrum for e in v.entries if e.visible]
        drawn = sums(v.plot._markers)
        assert drawn and len(drawn) <= identify.SUM_SHOWN_MAX
        assert sorted(m[2] for m in drawn) == sorted(a.label for a in identify.sum_peaks_shown(shown, MANY, beam, 0.0, beam))
        mv, _ = _map_view(win, app)
        win.elements.set(MANY)  # opening a map marks its stored elements
        settle(app)
        assert len(sums(mv.spec._markers)) <= identify.SUM_SHOWN_MAX < len(identify.sum_peaks(MANY, mv.beam_kev()))
        # one pixel selected: the whole map is drawn beside it, and the markers are those of the curves drawn (a
        # pixel of a few dozen counts has no line of its own to pair: chosen from it alone, the markers of the
        # whole-map curve went away)
        whole = sorted(m[2] for m in sums(mv.spec._markers))
        mv.select_box(3, 4, 3, 4, wait=True)
        settle(app)
        drawn_spectra = mv.spectra_drawn()
        assert len(drawn_spectra) == 2 and drawn_spectra[0] is mv.an.spectrum and drawn_spectra[1] is mv.sel_spec
        assert not identify.sum_peaks_shown([mv.sel_spec], MANY, mv.beam_kev(), 0.0, mv.beam_kev())
        assert whole and sorted(m[2] for m in sums(mv.spec._markers)) == whole
        assert "Label a peak here" in identify.SUM_SHOWN_NOTE and str(identify.SUM_SHOWN_MAX) in identify.SUM_SHOWN_NOTE
    finally:
        win.elements.set_option("sums", False)


# ------------------------------------------------------------------------------------------------ menus
def test_right_click_menus_stay_within_a_dozen_rows(app, win):
    win.elements.set(MANY)
    p, man, lan = _open_maps(win, app)
    mv = win.open_node(p, man, pin=True)
    win.jobs.wait(60)
    settle(app)
    key = next(k for k in mv.canvas._order if mv.layer(k) is not None and mv.layer(k).z)
    mv.select_box(2, 6, 3, 9, wait=True, keep=True)  # a kept region adds its entries
    menus = {"map tile": mv.tile_menu(key, 5.0 * mv.px, 4.0 * mv.py), "map spectrum": mv.spec_menu(QPoint(0, 0), 1.74)}
    lv = win.open_node(p, lan, pin=True)
    win.jobs.wait(60)
    settle(app)
    menus["line spectrum"] = lv.spec_menu(QPoint(0, 0), 1.74)
    menus["line profiles"] = lv.profiles_menu(QPoint(0, 0))
    sv = _spectra_view(win, app)
    menus["compare spectrum"] = sv.context_menu(QPoint(0, 0), 1.74)
    for name, menu in menus.items():
        assert len(_rows(menu)) <= MAX_ROWS, (name, [a.text() for a in _rows(menu)])
    # the display choices of a spectrum are in one submenu, the same in the three views
    for name in ("map spectrum", "line spectrum", "compare spectrum"):
        show = next(a.menu() for a in _rows(menus[name]) if a.text() == "Display")
        texts = [a.text() for a in _rows(show)]
        assert texts[:2] == ["Legend", "Peak areas"] and "Stack spectra" in texts, (name, texts)
    # the spectra and the regions of a map tile likewise
    spec = next(a.menu() for a in _rows(menus["map tile"]) if a.text() == "Spectrum")
    texts = [a.text() for a in _rows(spec)]
    assert texts[-2:] == ["Of the whole map", "Send to Compare"] and sum("brightest" in t for t in texts) == 3
    regions = next(a.menu() for a in _rows(menus["map tile"]) if a.text() == "Regions")
    assert [a.text() for a in _rows(regions)] == ["Remove region R1", "Keep the current selection",
                                                  "Remove all kept regions (1)"]
    # the menus of the menu bar and of the map toolbar
    for a in win.menuBar().actions():
        if a.menu() is not None:
            a.menu().aboutToShow.emit()
            assert len(_rows(a.menu())) <= MAX_ROWS, a.text()
    mv.display_menu.aboutToShow.emit()
    assert len(_rows(mv.display_menu)) <= MAX_ROWS


# ------------------------------------------------------------------------------------------------ Elements panel
def test_the_elements_panel_gives_its_height_to_the_list_in_use_and_keeps_the_colours(app, win):
    win.elements.set([16, 42, 82])  # S, Mo, Pb: lines the detector does not separate
    _spectra_view(win, app)
    panel = win.elements_panel
    lay = panel.layout()
    assert lay.stretch(lay.indexOf(panel.marked)) > lay.stretch(lay.indexOf(panel.peaks))  # only a hint below
    items = [panel.marked.item(i) for i in range(panel.marked.count())]
    assert [it.text().split()[1] for it in items] == ["S", "Mo", "Pb"]
    for it, z in zip(items, (16, 42, 82)):
        assert it.foreground().color().name() == QColor(win.elements.color(z)).name()  # the list is the legend
        assert "!" not in it.text()
    assert all("not resolved from" in it.text() for it in items[:2])
    assert "Not resolved (closer than the detector FWHM)" in items[0].toolTip()  # the numbers are in the tooltip
    panel.show_peak(2.31)
    assert panel.peaks.count() >= 2
    assert lay.stretch(lay.indexOf(panel.peaks)) > lay.stretch(lay.indexOf(panel.marked))  # candidates listed
    panel.show_peak(None)
    assert lay.stretch(lay.indexOf(panel.marked)) > lay.stretch(lay.indexOf(panel.peaks))
    assert symbol(16) == "S"
