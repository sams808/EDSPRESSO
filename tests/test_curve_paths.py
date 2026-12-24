"""No curve handed to Qt starts with a point that stands alone.

Qt's stroker for cosmetic pens of 1 px or less (`QCosmeticStroker::drawPath`, qtbase 5.0 to 6.11) takes a sub-path
of one MoveTo for a closed one and reads the point before it (`p[-4]`); when that sub-path is the first of the path,
the read is outside the buffer. On macOS the buffer of a curve of 8192 points starts a memory page: the Intel build
of 0.2.0 crashed about once in five self-tests on the dashed continuum curve, which starts below the detector's
low-energy cut-off where the continuum is not defined.

The condition checked is the one in the Qt source, read from the QPainterPath each curve item paints, whatever
built it: the path has two elements or more and the second one is a MoveTo."""

import struct

import numpy as np
import pyqtgraph as pg
import pytest
from PySide6.QtCore import QByteArray, QDataStream
from PySide6.QtGui import QPainterPath

from edspresso.gui.plotkit import BackgroundCurve, Curve, SpectrumPlot, edges_of, finite_span
from edspresso.gui.profiles import ProfileLine, ProfilePanel
from tests.test_gui_exports import _open_maps, _spectra_view, app, settle, win  # noqa: F401  (fixtures)

MOVE = QPainterPath.ElementType.MoveToElement
NAN = float("nan")


def _starts_alone(path: QPainterPath) -> bool:
    return path.elementCount() >= 2 and path.elementAt(1).type == MOVE


def _curve_items(widget) -> list:
    return [it for it in widget.scene().items() if isinstance(it, pg.PlotCurveItem)]


def _bad_curves(widget) -> list[str]:
    out = []
    for it in _curve_items(widget):
        pen = it.opts["pen"]
        if pen is not None and _starts_alone(it.getPath()):
            out.append(f"{pen.style().name} {pen.widthF():g} px, {it.getPath().elementCount()} elements")
    return out


def _stream_path(kinds: list[int]) -> QPainterPath:
    """A path with exactly these element types (0 MoveTo, 1 LineTo), read from a stream as pyqtgraph does:
    `QPainterPath.moveTo` cannot leave two MoveTo in a row."""
    raw = struct.pack(">i", len(kinds))
    for k, kind in enumerate(kinds):
        raw += struct.pack(">idd", kind, float(k), float(k % 3))
    raw += struct.pack(">ii", 0, 0)
    path = QPainterPath()
    QDataStream(QByteArray(raw)) >> path
    assert path.elementCount() == len(kinds)
    return path


def test_the_check_sees_a_first_point_that_stands_alone(app):
    assert _starts_alone(_stream_path([0, 0, 1, 1]))
    assert not _starts_alone(_stream_path([0, 1, 0, 1]))
    assert not _starts_alone(_stream_path([0, 1, 1, 0]))  # alone at the end: the read stays inside the buffer
    assert not _starts_alone(QPainterPath())


@pytest.mark.parametrize("y, lo, hi", [
    ([NAN, NAN, 1.0, 2.0, NAN, 4.0, NAN], 2, 6),  # the gap inside the span stays
    ([1.0, 2.0, 3.0], 0, 3),
    ([NAN, 5.0], 1, 2),
    ([float("inf"), 5.0, 6.0, -float("inf")], 1, 3),
])
def test_finite_span_is_the_part_between_the_first_and_the_last_finite_sample(y, lo, hi):
    y = np.array(y)
    x = np.arange(len(y), dtype=float) * 0.5
    edges = np.arange(len(y) + 1, dtype=float) * 0.5
    xs, ys = finite_span(x, y)
    assert np.array_equal(xs, x[lo:hi]) and np.array_equal(ys, y[lo:hi], equal_nan=True)
    xe, ye = finite_span(edges, y, step=True)
    assert np.array_equal(xe, edges[lo:hi + 1]) and np.array_equal(ye, y[lo:hi], equal_nan=True)
    assert np.isfinite(ys[0]) and np.isfinite(ys[-1]) and len(xe) == len(ye) + 1


def test_finite_span_of_a_curve_with_no_finite_sample_is_empty():
    y = np.full(5, NAN)
    xs, ys = finite_span(np.arange(5.0), y)
    assert len(xs) == 0 and len(ys) == 0
    xe, ye = finite_span(np.arange(6.0), y, step=True)
    assert len(xe) == 1 and len(ye) == 0  # a stepped curve item wants one edge more than values


def test_a_stepped_curve_starting_on_nan_would_start_alone_and_the_span_does_not(app):
    """The trigger itself, on pyqtgraph alone: 4096 channels of which the first ones and the upper third are not
    defined, as the continuum curve is."""
    y = np.linspace(50.0, 1.0, 4096)
    y[:12] = NAN
    y[2700:] = NAN
    edges = np.arange(4097, dtype=float) * 0.01
    raw = pg.PlotCurveItem(edges, y, stepMode="center", connect="finite")
    assert raw.getPath().elementCount() == 8192 and _starts_alone(raw.getPath())
    cut = pg.PlotCurveItem(*finite_span(edges, y, step=True), stepMode="center", connect="finite")
    assert not _starts_alone(cut.getPath())
    drawn = [cut.getPath().elementAt(i) for i in range(cut.getPath().elementCount())]
    assert (drawn[0].x, drawn[0].y) == (edges[12], y[12]) and (drawn[-1].x, drawn[-1].y) == (edges[2700], y[2699])


@pytest.fixture
def plot(app):
    pl = SpectrumPlot()
    pl.resize(800, 400)
    pl.show()
    settle(app)
    yield pl
    pl.set_log(False)
    pl.close()
    pl.deleteLater()  # a parentless plot left to the garbage collector crashes a later test's teardown
    settle(app)


def test_spectrum_plot_curves_never_start_alone_linear_or_log(app, plot):
    e = np.arange(4096) * 0.01
    y = 200.0 * np.exp(-e / 4.0) + 3000.0 * np.exp(-0.5 * ((e - 1.74) / 0.04) ** 2)
    y[:15] = 0.0  # below the low-energy cut-off: no counts, not defined on a log scale
    y[3000:] = 0.0
    continuum = 200.0 * np.exp(-e / 4.0)
    continuum[:15] = 0.0
    continuum[3000:] = 0.0
    edges = edges_of(e)
    plot.set_curves([Curve("a", "a", edges, y, "#000000"), Curve("empty", "empty", edges, np.zeros(4096), "#555555")],
                    x_max=20.0, keep_view=False)
    plot.set_markers([(1.74, 1, "Si Kα", "#aa0000", "solid")])  # the invisible headroom curve needs a marker
    plot.set_backgrounds([BackgroundCurve("a", edges, continuum, "#000000")])
    for log in (False, True, False):
        plot.set_log(log)
        settle(app)
        dashed = [it for it in _curve_items(plot.widget) if it.opts["pen"].style().name == "DashLine"]
        assert dashed and max(it.getPath().elementCount() for it in dashed) > 5000  # the continuum curve is drawn
        assert _bad_curves(plot.widget) == [], f"log {log}"
        plot.widget.grab()  # and Qt paints them


@pytest.mark.filterwarnings("ignore:All-NaN slice")  # pyqtgraph's bounds of the symbols of the profile without a value
def test_profile_curves_never_start_alone(app):
    panel = ProfilePanel()
    panel.resize(700, 400)
    panel.show()
    d = np.arange(300, dtype=float)
    ratio = np.full(300, 1.5)
    ratio[:20] = NAN  # a ratio is not defined where its denominator has no counts
    ratio[150:170] = NAN
    sigma = np.full(300, 0.1)
    try:
        panel.set_data(d, [ProfileLine("a / b", ratio, sigma, "#0000aa"),
                           ProfileLine("none", np.full(300, NAN), None, "#aa0000")], "ratio")
        settle(app)
        curves = [it for pl in panel.plots for it in _curve_items(pl.getViewWidget())]
        assert len({id(it) for it in curves}) >= 3  # the line and the two edges of its band
        for pl in panel.plots:
            assert _bad_curves(pl.getViewWidget()) == []
        panel.gw.grab()
    finally:
        panel.close()
        panel.deleteLater()
        settle(app)


def test_no_curve_of_the_views_starts_alone(app, win):
    """The views as the self-test drives them: spectra with marked elements once the fits delivered their continuum
    curves (linear and log), the map view's spectrum and the line view's profiles."""
    win.elements.set([8, 11, 14])
    v = _spectra_view(win, app, n=2)
    v.plot.set_background_visible(True)
    win.jobs.wait()
    settle(app)
    was_log = v.plot.log_y
    try:
        assert v.plot._bg_items  # the continuum curves are on the plot
        for log in (False, True):
            v.plot.set_log(log, remember=False)
            win.jobs.wait()
            settle(app)
            assert _bad_curves(v.plot.widget) == [], f"spectra view, log {log}"
    finally:
        v.plot.set_log(was_log, remember=False)
    p, man, lan = _open_maps(win, app)
    mv = win.open_node(p, man, pin=True)
    win.jobs.wait()
    settle(app)
    assert _curve_items(mv.spec.widget) and _bad_curves(mv.spec.widget) == []
    lv = win.open_node(p, lan, pin=True)
    win.jobs.wait()
    settle(app)
    assert _bad_curves(lv.spec.widget) == []
    for pl in lv._plots:
        assert _bad_curves(pl.getViewWidget()) == []
