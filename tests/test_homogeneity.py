"""Homogeneity test of a map (core/homogeneity.py): the chi-square and p against scipy's contingency-table routine,
the null law and the sensitivity against seeded Poisson simulations of known truth, the block sums against the
reader's own window sums, and the window the map view opens."""

import os
from pathlib import Path

import numpy as np
import pytest
from scipy import stats

from edspresso.core import homogeneity as hg

MAPS = Path(__file__).parent / "data" / "synthetic_maps.edaxh5"


def _table(rng, n_blocks, counts_per_block, fraction):
    """Seeded Poisson blocks: (window counts, total counts), the window holding `fraction` of each block (a number
    or one value per block)."""
    f = np.broadcast_to(np.asarray(fraction, dtype=float), (n_blocks,))
    mean = np.broadcast_to(np.asarray(counts_per_block, dtype=float), (n_blocks,))
    window = rng.poisson(mean * f)
    rest = rng.poisson(mean * (1 - f))
    return window, window + rest


def _blocks(window, total):
    """A row of blocks, as `scale_test` takes them."""
    return np.asarray(window)[None, :], np.asarray(total)[None, :]


# ============================================================================ the chi-square itself
def test_chi2_and_p_equal_scipys_contingency_test():
    rng = np.random.default_rng(11)
    for n_blocks, f in ((16, 0.05), (64, 0.3), (200, 0.01)):
        window, total = _table(rng, n_blocks, rng.uniform(2e3, 3e4, n_blocks), f * rng.uniform(0.8, 1.2, n_blocks))
        chi2, dof, p, low = hg.chi2_homogeneity(window, total)
        ref = stats.chi2_contingency(np.column_stack([window, total - window]), correction=False)
        assert chi2 == pytest.approx(ref.statistic, rel=1e-9)
        assert dof == ref.dof == n_blocks - 1
        assert p == pytest.approx(ref.pvalue, rel=1e-9, abs=1e-300)
        assert low == pytest.approx(ref.expected_freq.min(), rel=1e-12)


def test_one_common_fraction_follows_the_chi_square_law():
    # one table: inside the 0.1 % - 99.9 % band of chi2 / dof for its degrees of freedom
    rng = np.random.default_rng(0)
    window, total = _table(rng, 64, 2.0e4, 0.05)
    t = hg.scale_test(*_blocks(window, total), 1.0, 1.0)
    lo, hi = stats.chi2.ppf([0.001, 0.999], t.dof) / t.dof
    assert t.status == hg.TESTED and t.dof == 63
    assert lo < t.index ** 2 < hi and t.p_value > 0.001
    assert t.words() == "uniform at this scale (scatter = counting statistics)"
    # many tables: chi2 / dof averages 1 and p < 0.01 comes about once in a hundred (the law itself)
    n_tables = 500
    tests = [hg.scale_test(*_blocks(*_table(rng, 64, 2.0e4, 0.05)), 1.0, 1.0) for _ in range(n_tables)]
    ratio = np.array([x.chi2 / x.dof for x in tests])
    assert abs(ratio.mean() - 1.0) < 5 * np.sqrt(2.0 / (63 * n_tables))
    flagged = sum(x.uniform is False for x in tests)
    assert flagged <= stats.binom.ppf(0.9999, n_tables, hg.P_UNIFORM), flagged


def test_topography_alone_is_not_a_variation():
    # half of the blocks three times brighter in every channel (a tilted facet, a shadow): same fraction, uniform
    rng = np.random.default_rng(1)
    mean = np.where(np.arange(64) < 32, 3.0e4, 1.0e4)
    flagged = sum(hg.scale_test(*_blocks(*_table(rng, 64, mean, 0.05)), 1.0, 1.0).uniform is False
                  for _ in range(200))
    assert flagged <= stats.binom.ppf(0.9999, 200, hg.P_UNIFORM), flagged


def test_a_fraction_20_percent_higher_in_half_of_the_blocks_is_seen():
    rng = np.random.default_rng(2)
    f = np.where(np.arange(64) < 32, 0.05, 0.06)
    t = hg.scale_test(*_blocks(*_table(rng, 64, 2.0e4, f)), 1.0, 1.0)
    assert t.p_value < 1e-6 and t.index > 1 and t.uniform is False
    assert t.words().startswith("varies: ") and t.words().endswith("× the counting scatter")
    # two halves at f (1 ± 1/11): a relative standard deviation of 1/11 between blocks
    assert t.spread_rel == pytest.approx(1 / 11, rel=0.15)


def test_spread_beyond_counting_is_recovered():
    # true fractions drawn with a 5 % relative standard deviation: the moment estimate of the squared spread is
    # unbiased, so its mean over seeds is the truth within the scatter of that mean
    rho, got = 0.05, []
    for seed in range(40):
        rng = np.random.default_rng(100 + seed)
        f = 0.05 * (1 + rho * rng.standard_normal(64))
        got.append(hg.scale_test(*_blocks(*_table(rng, 64, 2.0e4, f)), 1.0, 1.0).spread_rel ** 2)
    got = np.array(got)
    assert abs(got.mean() - rho ** 2) < 4 * got.std(ddof=1) / np.sqrt(got.size)


def test_sensitivity_is_the_spread_flagged_nine_times_in_ten():
    rng = np.random.default_rng(3)
    det = hg.scale_test(*_blocks(*_table(rng, 64, 5.0e3, 0.04)), 1.0, 1.0).detectable_rel
    n_tables, flagged = 400, 0
    for _ in range(n_tables):
        f = 0.04 * (1 + det * rng.standard_normal(64))
        flagged += hg.scale_test(*_blocks(*_table(rng, 64, 5.0e3, f)), 1.0, 1.0).uniform is False
    assert abs(flagged / n_tables - hg.POWER) < 4 * np.sqrt(hg.POWER * (1 - hg.POWER) / n_tables)


def test_a_spread_below_what_the_map_sees_is_not_given_as_a_number():
    # A row is flagged when its chi-square came out high: below the detectable spread the estimate of a flagged row
    # is selected upward and reads about the same whatever the truth. Shown as "< detectable", not as a number.
    rng = np.random.default_rng(11)
    det = hg.scale_test(*_blocks(*_table(rng, 64, 2.0e4, 0.05)), 1.0, 1.0).detectable_rel

    def flagged(true_rel, n_tables):
        out = []
        for _ in range(n_tables):
            f = 0.05 * (1 + true_rel * rng.standard_normal(64))
            t = hg.scale_test(*_blocks(*_table(rng, 64, 2.0e4, f)), 1.0, 1.0)
            if t.uniform is False:
                out.append(t)
            else:  # uniform: no spread shown, nothing said about it
                assert t.spread_measured is None and t.spread_words() == "—"
        return out

    low = flagged(0.5 * det, 600)
    assert len(low) >= 40
    raw = np.median([t.spread_rel for t in low])
    assert raw > 1.4 * 0.5 * det  # the reason: the number of a flagged row is far above the truth here
    below = [t for t in low if not t.spread_measured]
    assert len(below) >= 0.9 * len(low)
    assert all(t.spread_words() == f"< {100 * t.detectable_rel:.2g}" for t in below)
    assert all(t.record()["spread_measured"] is False for t in below)
    # well above the detectable spread every table is flagged and the number is the truth
    high = flagged(3 * det, 100)
    assert len(high) == 100 and all(t.spread_measured for t in high)
    assert all(t.spread_words() == f"{100 * t.spread_rel:.2g}" for t in high)
    assert np.median([t.spread_rel for t in high]) == pytest.approx(3 * det, rel=0.1)
    few = hg.scale_test(*_blocks(*_table(rng, 64, 50.0, 0.01)), 1.0, 1.0)
    assert few.status == hg.TOO_FEW and few.spread_measured is None and few.spread_words() == "—"


def test_too_few_counts_is_said_not_computed():
    rng = np.random.default_rng(4)
    window, total = _table(rng, 64, 100.0, 0.03)  # 3 counts expected in a window: the chi-square law does not hold
    t = hg.scale_test(*_blocks(window, total), 1.0, 1.0)
    assert t.status == hg.TOO_FEW and t.chi2 is None and t.p_value is None and t.index is None and t.uniform is None
    assert t.words().startswith("too few counts (") and "5 needed" in t.words()
    assert t.min_expected == pytest.approx(total.min() * window.sum() / total.sum())
    one = hg.scale_test(np.array([[50]]), np.array([[1000]]), 1.0, 1.0)
    assert one.status == hg.ONE_BLOCK and one.chi2 is None


# ============================================================================ blocks
@pytest.mark.parametrize("shape", [(16, 20), (37, 53), (400, 512), (5, 9)])
def test_block_sums_hold_every_pixel_once(shape):
    rng = np.random.default_rng(5)
    values = rng.integers(0, 50, shape)
    for k in hg.SCALES:
        n_by, n_bx = hg.block_grid(*shape, k)
        sums = hg.block_sums(values, n_by, n_bx)
        rows, cols = hg.block_bounds(shape[0], n_by), hg.block_bounds(shape[1], n_bx)
        assert sums.shape == (n_by, n_bx) and sums.sum() == values.sum()
        assert rows[0] == 0 and rows[-1] == shape[0] and cols[0] == 0 and cols[-1] == shape[1]
        assert np.ptp(np.diff(rows)) <= 1 and np.ptp(np.diff(cols)) <= 1 and np.diff(rows).min() >= 1
        ref = np.array([[values[rows[i]:rows[i + 1], cols[j]:cols[j + 1]].sum() for j in range(n_bx)]
                        for i in range(n_by)])
        assert np.array_equal(sums, ref)
        assert max(n_by, n_bx) == min(k, max(shape))  # about k blocks along the longer side


def test_blocks_are_square_in_micrometres():
    # pixels twice as tall as wide: half as many pixels per block along y
    assert hg.block_grid(100, 100, 4, (1.0, 2.0)) == (4, 2)
    assert hg.block_grid(16, 20, 4, (0.38, 0.38)) == (3, 4)


# ============================================================================ on the synthetic map
@pytest.fixture(scope="module")
def map_analysis():
    from edspresso.io import open_project
    p = open_project(MAPS)
    yield next(a for _, _, a in p.iter_analyses() if a.is_map and a.spectrum is not None)
    p.close()


def test_map_sums_equal_the_readers_window_sums(map_analysis):
    an = map_analysis
    m = an.map_data
    zs = list(an.spectrum.z_identified)
    res = hg.map_homogeneity(an, [(z, None) for z in zs], zs)
    assert res.total_counts == int(m.pixel_totals_from_cube().sum())
    assert len(res.elements) == len(zs) and not res.skipped
    for e in res.elements:
        whole = int(m.window_map(*e.channels).sum())  # the reader's own window sum
        assert len(e.scales) == len(hg.SCALES)
        for s in e.scales:
            assert s.window_counts == whole and s.total_counts == res.total_counts
            assert s.edge_x_um * s.n_bx == pytest.approx(m.n_points * m.pixel_um_x)
            assert s.edge_y_um * s.n_by == pytest.approx(m.n_lines * m.pixel_um_y)
            if s.status == hg.TESTED:  # the whole pipeline against scipy, from the cube
                rows, cols = hg.block_bounds(m.n_lines, s.n_by), hg.block_bounds(m.n_points, s.n_bx)
                cube = m.read_block(0, m.n_lines).astype(np.int64)
                table = [[cube[rows[i]:rows[i + 1], cols[j]:cols[j + 1], e.channels[0]:e.channels[1] + 1].sum(),
                          0] for i in range(s.n_by) for j in range(s.n_bx)]
                tot = [cube[rows[i]:rows[i + 1], cols[j]:cols[j + 1]].sum() for i in range(s.n_by)
                       for j in range(s.n_bx)]
                table = np.array(table)
                table[:, 1] = np.array(tot) - table[:, 0]
                ref = stats.chi2_contingency(table, correction=False)
                assert s.chi2 == pytest.approx(ref.statistic, rel=1e-9) and s.dof == ref.dof
                assert s.p_value == pytest.approx(ref.pvalue, rel=1e-9)
    assert any(s.status == hg.TESTED for e in res.elements for s in e.scales)
    assert any(s.status == hg.TOO_FEW for e in res.elements for s in e.scales)  # the fixture holds few counts
    rec = res.record()
    assert rec["method"] == hg.METHOD and len(rec["elements"]) == len(zs)
    assert {"chi2", "dof", "p_value", "index"} <= set(next(
        s for e in rec["elements"] for s in e["scales"] if s["status"] == hg.TESTED))


def test_an_element_without_a_line_in_the_cube_is_named(map_analysis):
    an = map_analysis
    # He has no X-ray line; the L lines of U are not excited at this beam energy: its default line is tested
    res = hg.map_homogeneity(an, [(14, "K"), (2, None), (92, "L")], [14])
    assert [e.line for e in res.elements] == ["Si Kα", "U Mα"]
    assert len(res.skipped) == 1 and res.skipped[0].startswith("He:")
    assert "Not in the pixel spectra" in res.summary()
    # pixel spectra that stop at 3 keV: Ca Kα lies above them
    from types import SimpleNamespace
    m = an.map_data
    short = SimpleNamespace(map_data=SimpleNamespace(energy_kev=m.energy_kev[:300], n_channels=300),
                            spectrum=an.spectrum)
    found, skipped = hg.element_windows(short, [(14, None), (20, None)], [14, 20])
    assert [e.line for e in found] == ["Si Kα"]
    assert len(skipped) == 1 and skipped[0].startswith("Ca Kα") and "above the per-pixel spectra" in skipped[0]


def test_shared_windows_are_named(map_analysis):
    an = map_analysis
    found, _ = hg.element_windows(an, [(13, "K"), (35, "L"), (14, "K")], [13, 14, 35])
    notes = {e.line: e.note for e in found}
    assert "Br Lα" in notes["Al Kα"] and "Al Kα" in notes["Br Lα"] and notes["Si Kα"] == ""


def test_cancel_stops_the_pass(map_analysis):
    from edspresso.core.maptools import Cancelled
    with pytest.raises(Cancelled):
        hg.map_homogeneity(map_analysis, [(14, None)], [14], cancelled=lambda: True)


# ============================================================================ the window of the map view
from tests.test_gui_views import _map_view, app, settle, win  # noqa: E402,F401  (fixtures)


def _result_windows():
    from PySide6.QtWidgets import QApplication
    from edspresso.gui.profiles import ResultWindow
    return [w for w in QApplication.topLevelWidgets() if isinstance(w, ResultWindow) and w.isVisible()]


def test_homogeneity_window_opens_next_to_the_app(app, win):
    mv, an = _map_view(win, app)
    marked = list(win.elements.zs)
    assert len(marked) >= 3
    mv._fill_display_menu()
    act = next(a for a in mv.display_menu.actions() if a.text() == "Homogeneity…")
    assert act.toolTip() and act.toolTip() != act.text()
    act.trigger()
    assert win.jobs.busy()  # the cube is read on a worker
    win.jobs.wait(30)
    settle(app)
    (dlg,) = _result_windows()
    assert not dlg.isModal() and an.label in dlg.windowTitle()
    t = dlg.table
    last = t.columnCount() - 1
    assert t.rowCount() == len(marked) * len(hg.SCALES)  # one row per marked element and block size
    assert len({t.item(r, 0).text() for r in range(t.rowCount())}) == len(marked)
    assert all(t.horizontalHeaderItem(c).toolTip() for c in range(t.columnCount()))
    # the numbers shown are those of the test run here on the same elements
    stored = {e.element: e.family for e in an.map_data.element_maps}
    from edspresso.io.elements import symbol
    ref = hg.map_homogeneity(an, [(z, stored.get(symbol(z)) or None) for z in marked], mv._avoid(), (mv.px, mv.py))
    flat = [(e, s) for e in ref.elements for s in e.scales]
    assert len(flat) == t.rowCount()
    said = {hg.TESTED: 0, hg.TOO_FEW: 0}
    for r, (e, s) in enumerate(flat):
        assert t.item(r, 0).text() == e.line and t.item(r, 1).text() == f"{s.n_bx} × {s.n_by}"
        said[s.status] += 1
        if s.status == hg.TESTED:
            assert float(t.item(r, 3).text()) == pytest.approx(s.chi2, rel=1e-3)
            assert int(t.item(r, 4).text()) == s.dof == s.n_blocks - 1
            assert s.words() in t.item(r, last).text()
            assert t.item(r, 7).text() == s.spread_words() and t.horizontalHeaderItem(7).text() == "Spread (%)"
        else:  # a scale with too few counts says so and shows no number
            assert t.item(r, last).text().startswith("too few counts (")
            assert {t.item(r, c).text() for c in range(3, last)} == {"—"}
    assert said[hg.TESTED] and said[hg.TOO_FEW]
    assert "cannot see a variation smaller than a block" in dlg.notes.text()
    assert "continuum under the peak and any overlapping line" in dlg.notes.text()
    assert dlg.text().count("\n") >= t.rowCount() and "\t" in dlg.text()
    # the app is not blocked: the view still works with the window open, and the window is a snapshot
    mv.set_mode("single")
    win.elements.remove(marked[-1])
    settle(app)
    assert dlg.isVisible() and dlg.table.rowCount() == len(marked) * len(hg.SCALES)
    mv.run_homogeneity()
    win.jobs.wait(30)
    settle(app)
    assert sorted(w.table.rowCount() for w in _result_windows()) == [(len(marked) - 1) * len(hg.SCALES),
                                                                    len(marked) * len(hg.SCALES)]
    win.set_scheme("dark")  # the open windows follow the theme without an error
    settle(app)
    win.set_scheme("light")
    for w in _result_windows():
        w.close()
    settle(app)


def test_a_map_with_no_pixel_size_gives_block_sizes_in_pixels(app, win):
    mv, an = _map_view(win, app)
    assert mv.px_known  # the fixture stores a pixel size
    from edspresso.gui.views.map import homogeneity_headers
    assert "Block (µm)" in [h for h, _ in homogeneity_headers("µm")]
    # as the view sets them for a file with neither a pixel size nor a field width: lengths are pixels
    mv.px_known, mv.px, mv.py = False, 1.0, 1.0
    mv.run_homogeneity()
    win.jobs.wait(30)
    settle(app)
    (dlg,) = _result_windows()
    t = dlg.table
    heads = [t.horizontalHeaderItem(c).text() for c in range(t.columnCount())]
    assert "Block (px)" in heads and "Block (µm)" not in heads
    assert "the file holds no pixel size" in t.horizontalHeaderItem(heads.index("Block (px)")).toolTip()
    assert "no pixel size in the file: block sizes are in pixels" in dlg.intro.text() and "µm" not in dlg.intro.text()
    n_bx = int(t.item(0, 1).text().split(" × ")[0])
    assert float(t.item(0, 2).text().split(" × ")[0]) == pytest.approx(an.map_data.n_points / n_bx, rel=0.01)
    dlg.close()
    settle(app)


def test_closing_the_map_cancels_its_homogeneity_job(app, win):
    mv, an = _map_view(win, app)
    mv.run_homogeneity()
    mv.shutdown()
    win.jobs.wait(30)
    settle(app)
    assert not _result_windows()


def test_no_marked_element_says_what_to_do(app, win):
    mv, an = _map_view(win, app)
    said = []
    mv.message.connect(said.append)
    win.elements.set([])
    settle(app)
    mv.run_homogeneity()
    win.jobs.wait(30)
    settle(app)
    assert not _result_windows() and said and "mark elements first" in said[-1]
