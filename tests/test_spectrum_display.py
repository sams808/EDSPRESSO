"""Spectrum plot display: the wheel on the y axis zooms y, and the log scale and legend choices carry over to the
next spectrum plot (another dataset, another sample), while axis ranges do not."""

import numpy as np
import pytest
from PySide6.QtCore import QPoint, QPointF, Qt
from PySide6.QtGui import QWheelEvent
from PySide6.QtWidgets import QApplication

from edspresso.gui.plotkit import Curve, SpectrumPlot, edges_of
from tests.test_gui_exports import _spectra_view, app, settle, win  # noqa: F401  (fixtures)


def _wheel(plot: SpectrumPlot, scene_pt: QPointF, steps: int, mods=Qt.KeyboardModifier.NoModifier):
    """A real wheel event at a scene point, delivered to the plot's viewport (the path a mouse takes)."""
    vp = plot.widget.viewport()
    local = plot.widget.mapFromScene(scene_pt)
    ev = QWheelEvent(QPointF(local), QPointF(vp.mapToGlobal(local)), QPoint(0, 0), QPoint(0, 120 * steps),
                     Qt.MouseButton.NoButton, mods, Qt.ScrollPhase.NoScrollPhase, False)
    QApplication.sendEvent(vp, ev)


@pytest.fixture
def plot(app):
    pl = SpectrumPlot()
    pl.resize(800, 400)
    pl.show()
    e = np.linspace(0.0, 10.0, 1000)
    y = 100 + 1000 * np.exp(-0.5 * ((e - 1.74) / 0.03) ** 2)
    pl.set_curves([Curve("a", "a", edges_of(e), y, "#000000")], x_max=10.0, keep_view=False)
    settle(app)
    yield pl
    pl.set_log(False)
    pl.set_legend_visible(True)
    pl.close()
    pl.deleteLater()  # a parentless plot left to the garbage collector crashes a later test's teardown
    settle(app)


def test_wheel_on_the_y_axis_zooms_y_only_and_double_click_refits(app, plot):
    (x0, x1), (y0, y1) = plot.box.viewRange()
    ax = plot.plot.getAxis("left")
    centre = ax.sceneBoundingRect().center()
    _wheel(plot, centre, +1)  # zoom in
    settle(app)
    (nx0, nx1), (ny0, ny1) = plot.box.viewRange()
    assert (nx0, nx1) == pytest.approx((x0, x1))  # energy axis untouched
    assert ny1 - ny0 < 0.99 * (y1 - y0)  # y range smaller
    assert not plot.box.autoRangeEnabled()[1]  # y stays where the user put it
    # the point under the cursor stays put (zoom about the cursor)
    yc = plot.box.mapSceneToView(centre).y()
    assert (yc - ny0) / (ny1 - ny0) == pytest.approx((yc - y0) / (y1 - y0), abs=0.02)
    _wheel(plot, centre, -2)  # zoom out past the start
    settle(app)
    assert plot.box.viewRange()[1][1] - plot.box.viewRange()[1][0] > y1 - y0
    plot.view_all()
    assert plot.box.autoRangeEnabled()[1]


def test_shift_wheel_in_the_plot_zooms_y_and_plain_wheel_zooms_energy(app, plot):
    inside = plot.box.sceneBoundingRect().center()
    (x0, x1), (y0, y1) = plot.box.viewRange()
    _wheel(plot, inside, +1, Qt.KeyboardModifier.ShiftModifier)
    settle(app)
    (nx0, nx1), (ny0, ny1) = plot.box.viewRange()
    assert (nx0, nx1) == pytest.approx((x0, x1)) and ny1 - ny0 < 0.99 * (y1 - y0)
    _wheel(plot, inside, +1)
    settle(app)
    (mx0, mx1), (my0, my1) = plot.box.viewRange()
    assert mx1 - mx0 < 0.99 * (x1 - x0) and (my0, my1) == pytest.approx((ny0, ny1))


def test_log_and_legend_carry_over_to_the_next_dataset_but_not_the_range(app, win):
    v = _spectra_view(win, app, n=2)
    v.plot.set_log(True)
    v.plot.set_legend_visible(False)
    v.plot.set_x_range(1.0, 2.0)
    try:
        # a new spectra view (another dataset) opens in log without legend, its toolbar says so, and its energy range
        # is its own (the whole spectrum)
        p = win.projects[-1]
        ans = [a for _, _, a in p.iter_analyses() if a.spectrum is not None and not a.is_map and not a.is_line]
        v2 = win.open_node(p, ans[-1:], pin=True)
        settle(app)
        assert v2 is not v and v2.plot.log_y and not v2.plot.legend.isVisible()
        assert v2.plot.plot.getAxis("left").logMode
        checked = [a.data() for a in v2.scale_group.actions() if a.isChecked()]
        assert checked == ["log"]
        lo, hi = v2.plot.x_range()
        assert lo == pytest.approx(0.0) and hi > 2.0
    finally:
        v.plot.set_log(False)
        v.plot.set_legend_visible(True)
