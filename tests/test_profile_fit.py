"""Step fit and stretch statistics of a profile (core/profilefit.py) against seeded Poisson profiles of known truth,
invariances (mirror, unit) and numpy closed forms; then the entries of the line scan's profile menu."""

from pathlib import Path

import numpy as np
import pytest
from scipy import stats

from edspresso.core import profilefit as pf

MAPS = Path(__file__).parent / "data" / "synthetic_maps.edaxh5"
X0_UM, WIDTH_UM, LEFT, RIGHT = 6.1, 1.5, 80.0, 240.0  # the truth of the simulated step


def _profile(seed, n=60, spacing_um=0.2, x0_um=X0_UM, width_um=WIDTH_UM, left=LEFT, right=RIGHT):
    """Poisson counts of a step of known position, 10-90 % width and levels, one point every spacing_um."""
    rng = np.random.default_rng(seed)
    x = np.arange(n) * spacing_um
    return x, rng.poisson(pf.step_model(x, x0_um, width_um / pf.WIDTH_PER_S, left, right)).astype(float)


def _pulls(fits, name, truth):
    return np.array([(getattr(f, name) - truth) / getattr(f, f"{name.removesuffix('_um')}_sigma"
                                                          + ("_um" if name.endswith("_um") else "")) for f in fits])


# ============================================================================ the model
def test_width_is_the_10_to_90_percent_distance():
    assert pf.WIDTH_PER_S == pytest.approx(2 * stats.norm.ppf(0.9), rel=1e-15)
    s = 0.7
    w = pf.WIDTH_PER_S * s
    lo, hi = pf.step_model(np.array([3.0 - w / 2, 3.0 + w / 2]), 3.0, s, 10.0, 50.0)
    assert lo == pytest.approx(10.0 + 0.1 * 40.0, rel=1e-12) and hi == pytest.approx(10.0 + 0.9 * 40.0, rel=1e-12)
    # the curve is the normal cumulative distribution between the two levels
    x = np.linspace(0, 6, 31)
    assert np.allclose(pf.step_model(x, 3.0, s, 10.0, 50.0), 10.0 + 40.0 * stats.norm.cdf(x, 3.0, s), rtol=1e-12)
    assert pf.step_model(np.array([2.9, 3.1]), 3.0, 0.0, 1.0, 2.0).tolist() == [1.0, 2.0]  # s = 0: a sharp step


# ============================================================================ a resolved step
def test_step_recovered_within_3_sigma_over_20_seeds():
    fits = [pf.fit_step_counts(*_profile(seed)) for seed in range(20)]
    assert all(f.status == pf.FITTED and f.drawn for f in fits)
    for name, truth in (("x0_um", X0_UM), ("width_um", WIDTH_UM)):
        p = _pulls(fits, name, truth)
        assert abs(p.mean()) < 1 and 0.5 < p.std(ddof=1) < 2, (name, p.mean(), p.std(ddof=1))
    assert np.abs(_pulls(fits, "x0_um", X0_UM)).max() < 3
    # The sigma of a width grows as the square root of the width (the information on s goes as 1 / s; over 200
    # seeds log sigma against log width has a slope of 0.52), so a width that came out low carries a sigma that is
    # too small: seed 19 gives 1.02 ± 0.15 µm for 1.5, 3.2 of its own sigma but 2.4 of the true scatter of the
    # estimate (0.20 µm over 200 seeds). Within 3 sigma is therefore asked where the sigma does not depend on the
    # estimate, on sqrt(width). A perfect fit fails a 3 sigma limit on 20 seeds once in 20 tries: after a change
    # of the fit, read the 200-seed test below before this one.
    w = np.array([f.width_um for f in fits])
    sw = np.array([f.width_sigma_um for f in fits])
    assert np.abs((np.sqrt(w) - np.sqrt(WIDTH_UM)) / (sw / (2 * np.sqrt(w)))).max() < 3
    assert np.abs(_pulls(fits, "width_um", WIDTH_UM)).max() < 4
    f = fits[0]
    assert f.n_points == 60 and f.dof == 56 and f.spacing_um == pytest.approx(0.2)
    assert f.residual.shape == (60,) and f.chi2 == pytest.approx(float(np.sum(f.residual_sigma ** 2)))
    x, c = _profile(0)
    assert np.allclose(f.residual, c - f.curve(x))  # the residual is that of the curve drawn
    assert f.lo == f.left and f.hi == f.right and f.height > 0
    assert "step at x0 = " in f.words("counts") and "10–90 % width" in f.words("counts")
    rec = f.record()
    assert rec["status"] == pf.FITTED and rec["width_10_90_um"] == f.width_um and len(rec["residual"]) == 60


def test_pulls_of_every_parameter_over_200_seeds():
    # a correct fit with correct uncertainties: pulls of mean 0 and standard deviation 1 (within their own scatter
    # over 200 seeds, the standard deviation a little above 1 for a width, whose sigma shrinks with it)
    fits = [pf.fit_step_counts(*_profile(seed)) for seed in range(200)]
    good = [f for f in fits if f.status == pf.FITTED]
    assert len(good) >= 196
    for name, true in zip(("x0_um", "width_um", "left", "right"), (X0_UM, WIDTH_UM, LEFT, RIGHT)):
        p = _pulls(good, name, true)
        assert abs(p.mean()) < 0.3 and 0.8 < p.std(ddof=1) < 1.3, (name, p.mean(), p.std(ddof=1))
        assert np.mean(np.abs(p) < 3) >= 0.97, name
    chi2r = np.mean([f.chi2_reduced for f in good])
    assert abs(chi2r - 1) < 5 * np.sqrt(2 / (56 * len(good)))
    # With few counts (12 -> 40 per point) the same step is often not 3 sigma away from a sharp one: it is then
    # "not resolved" with a bound, never a width with a sigma that says more than the points do. Every profile
    # still gives its two levels, with correct uncertainties; the widths given hold the truth within 3 sigma.
    fits = [pf.fit_step_counts(*_profile(seed, left=12.0, right=40.0)) for seed in range(200)]
    assert all(f.drawn for f in fits)
    for name, true in (("left", 12.0), ("right", 40.0)):
        p = _pulls(fits, name, true)
        assert abs(p.mean()) < 0.3 and 0.8 < p.std(ddof=1) < 1.3, (name, p.mean(), p.std(ddof=1))
    good = [f for f in fits if f.status == pf.FITTED]
    assert len(good) >= 60  # the step is 7.5 spacings wide: a good part of the profiles do resolve it
    assert np.mean(np.abs(_pulls(good, "width_um", WIDTH_UM)) < 3) >= 0.97
    bounds = [f.width_bound_um for f in fits if f.status == pf.NOT_RESOLVED]
    # a 95 % bound over all the profiles measured, fitted or not
    assert sum(b < WIDTH_UM for b in bounds) <= 0.05 * 200 + 3 * np.sqrt(0.05 * 0.95 * 200)


def test_a_falling_step_is_the_mirror_of_a_rising_one():
    x, c = _profile(3)
    up, down = pf.fit_step_counts(x, c), pf.fit_step_counts(x, c[::-1].copy())
    assert up.status == down.status == pf.FITTED and up.height > 0 > down.height
    assert down.x0_um == pytest.approx(x[0] + x[-1] - up.x0_um, abs=1e-4 * up.x0_sigma_um)
    assert down.width_um == pytest.approx(up.width_um, rel=1e-4)
    assert down.left == pytest.approx(up.right, rel=1e-6) and down.right == pytest.approx(up.left, rel=1e-6)
    assert down.lo == pytest.approx(up.lo, rel=1e-6) and down.hi == pytest.approx(up.hi, rel=1e-6)
    assert down.x0_sigma_um == pytest.approx(up.x0_sigma_um, rel=1e-3)


def test_counts_per_second_give_the_same_step():
    x, c = _profile(4)
    dwell_s = 2.5
    counts, rate = pf.fit_step_counts(x, c), pf.fit_step_counts(x, c, 1 / dwell_s)
    assert rate.x0_um == pytest.approx(counts.x0_um, abs=1e-4 * counts.x0_sigma_um)
    assert rate.width_um == pytest.approx(counts.width_um, rel=1e-4)
    assert rate.left == pytest.approx(counts.left / dwell_s, rel=1e-6)
    assert rate.right_sigma == pytest.approx(counts.right_sigma / dwell_s, rel=1e-4)
    assert rate.chi2 == pytest.approx(counts.chi2, rel=1e-4)
    assert any("counts = value × 2.5" in n for n in rate.notes)


# ============================================================================ what is said instead of numbers
def test_a_step_sharper_than_the_spacing_is_not_resolved():
    truth_um, x0_um = 0.02, 6.13  # a tenth of the point spacing, between the points at 6.0 and 6.2 µm
    fits = [pf.fit_step_counts(*_profile(seed, width_um=truth_um, x0_um=x0_um)) for seed in range(20)]
    unresolved = [f for f in fits if f.status == pf.NOT_RESOLVED]
    assert len(unresolved) == 20  # a sharp step is never given a width
    for f in unresolved:
        assert f.width_um is None and f.width_sigma_um is None and f.x0_sigma_um is None  # a bound, not a width
        assert truth_um <= f.width_bound_um < 3 * f.spacing_um
        assert 5.8 <= f.x0_bounds_um[0] <= f.x0_um <= f.x0_bounds_um[1] <= 6.4
        assert f.checks[0] == "not resolved: a step with no width fits these points as well (point spacing 0.2 µm)"
        assert "not resolved: a step with no width fits these points as well" in f.words()
        assert "width below" in f.words()
        assert f.left == pytest.approx(LEFT, abs=5 * f.left_sigma) and f.right == pytest.approx(RIGHT,
                                                                                               abs=5 * f.right_sigma)
        assert f.record()["width_10_90_upper_bound_um"] == f.width_bound_um and "width_10_90_um" not in f.record()
    # the bound holds for wider steps too, up to the spacing (seeded: at least 95 % by construction)
    for width_um in (0.06, 0.15):
        got = [pf.fit_step_counts(*_profile(seed, width_um=width_um, x0_um=x0_um)) for seed in range(40)]
        bounds = [f.width_bound_um for f in got if f.status == pf.NOT_RESOLVED]
        assert len(bounds) >= 30 and np.mean(np.array(bounds) >= width_um) >= 0.9


def test_one_point_on_the_transition_does_not_give_a_width():
    # A sharp step centred ON a point: that point reads mid-height, and an error function of any width up to the
    # spacing passes through it. One point is one equation for two unknowns (x0, width): no width may be given.
    # (Before the rule of `_sharp_chi2`, 40 % of such profiles got a width of 0.23-0.30 µm for a true 0.02 µm.)
    for left, right in ((LEFT, RIGHT), (2000.0, 6000.0)):
        fits = [pf.fit_step_counts(*_profile(seed, width_um=0.02, x0_um=6.0, left=left, right=right))
                for seed in range(60)]
        assert all(f.status == pf.NOT_RESOLVED for f in fits), {f.status for f in fits}
        assert all(f.width_bound_um >= 0.02 for f in fits)
        # the interval given for x0 is a 1 sigma interval: it holds the true place at least 68 % of the time
        assert np.mean([f.x0_bounds_um[0] <= 6.0 <= f.x0_bounds_um[1] for f in fits]) >= 0.68
    # the same between two points, and a third of the way
    for x0_um in (6.1, 6.03):
        fits = [pf.fit_step_counts(*_profile(seed, width_um=0.02, x0_um=x0_um)) for seed in range(60)]
        assert all(f.status == pf.NOT_RESOLVED for f in fits)
        assert np.mean([f.x0_bounds_um[0] <= x0_um <= f.x0_bounds_um[1] for f in fits]) >= 0.68


def test_a_width_is_given_only_when_it_holds_the_truth():
    # widths from the point spacing up: whatever is called fitted must hold the truth within 3 of its own sigma
    # (97 % of the time for a Gaussian estimate); from three spacings on nearly every profile is fitted
    for width_um, most in ((0.2, False), (0.3, False), (0.4, False), (0.6, True), (1.0, True)):
        for x0_um in (6.0, 6.03, 6.1):
            fits = [pf.fit_step_counts(*_profile(seed, width_um=width_um, x0_um=x0_um, left=200.0, right=600.0))
                    for seed in range(100)]
            assert all(f.status in (pf.FITTED, pf.NOT_RESOLVED) for f in fits)
            good = [f for f in fits if f.status == pf.FITTED]
            if most:
                assert len(good) >= 95, (width_um, x0_um, len(good))
            inside = [abs(f.width_um - width_um) <= 3 * f.width_sigma_um for f in good]
            assert sum(inside) >= len(good) - max(1, round(0.03 * len(good))), (width_um, x0_um, len(good), sum(inside))
            # an upper bound is a 95 % statement over all the profiles measured, fitted or not
            wrong = sum(f.width_bound_um < width_um for f in fits if f.status == pf.NOT_RESOLVED)
            assert wrong <= 0.05 * len(fits) + 3 * np.sqrt(0.05 * 0.95 * len(fits)), (width_um, x0_um, wrong)


def test_sharp_chi2_is_the_best_two_level_fit():
    # against a plain search: every split between two points, and every point taken out (it sits on the step)
    rng = np.random.default_rng(5)
    for _ in range(20):
        n = int(rng.integers(8, 30))
        x = np.arange(n) * 0.2
        y = rng.normal(np.where(x < x[n // 2], 50.0, 90.0), 6.0)
        y[n // 2] = rng.uniform(20.0, 120.0)  # sometimes between the levels, sometimes outside
        w = 1.0 / rng.uniform(4.0, 8.0, n) ** 2

        def dev(idx):
            if not len(idx):
                return 0.0, None
            m = np.sum(w[idx] * y[idx]) / np.sum(w[idx])
            return float(np.sum(w[idx] * (y[idx] - m) ** 2)), m

        best = np.inf
        for j in range(1, n):
            best = min(best, dev(np.arange(j))[0] + dev(np.arange(j, n))[0])
        for k in range(1, n - 1):
            (a, lo), (b, hi) = dev(np.arange(k)), dev(np.arange(k + 1, n))
            out = max(min(lo, hi) - y[k], 0.0, y[k] - max(lo, hi))
            best = min(best, a + b + w[k] * out ** 2)
        assert pf._sharp_chi2(x, y, w) == pytest.approx(best, rel=1e-9)


# ============================================================================ the ratio of two profiles
def test_ratio_sigma_is_the_scatter_of_simulated_ratios():
    # no code in common: Poisson numerators and denominators drawn here, the standard deviation of their ratio
    rng = np.random.default_rng(3)
    for n, d in ((30.0, 200.0), (5.0, 100.0), (1.0, 300.0), (200.0, 50.0), (60.0, 60.0)):
        num, den = rng.poisson(n, 400_000), rng.poisson(d, 400_000)
        assert (den > 0).all()
        # the series is cut after 1 / d^2: under 1 % from 50 counts on; 400 000 draws give the SD to 0.2 %
        assert float(pf.ratio_sigma(np.array([d]), n / d)[0]) == pytest.approx((num / den).std(), rel=0.01)
    assert np.isnan(pf.ratio_sigma(np.array([0.0, 10.0]), 0.3)[0])  # no denominator: no value
    assert pf.ratio_sigma(np.array([10.0]), 0.0, floor=0.01)[0] > 0  # a ratio of 0 still has a sigma
    assert pf.point_ratio([0.0, 3.0, 2.0], [5.0, 6.0, 0.0])[:2].tolist() == [0.0, 0.5]
    assert np.isnan(pf.point_ratio([2.0], [0.0])[0])


def _ratio_profiles(seed, num=(10.0, 30.0), den=300.0, n=60, x0_um=6.1):
    rng = np.random.default_rng(31 * seed + 1)
    x = np.arange(n) * 0.2
    return x, rng.poisson(np.where(x < x0_um, *num)).astype(float), rng.poisson(den, n).astype(float)


def test_ratio_step_levels_are_the_truth_at_few_counts():
    # With weights from the measured ratio the levels came out 12 % low at 10 -> 30 counts per point and 22 % low
    # at 3 -> 12 (points that fell low weighed more, numerators of 0 were dropped). Truth: the ratio of the means.
    for num, den in (((10.0, 30.0), 300.0), ((3.0, 12.0), 300.0), ((30.0, 90.0), 300.0), ((10.0, 30.0), 40.0)):
        fits = [pf.fit_step_ratio(*_ratio_profiles(seed, num, den)) for seed in range(200)]
        assert all(f.drawn and f.n_dropped == 0 for f in fits)
        for name, true in (("left", num[0] / den), ("right", num[1] / den)):
            p = _pulls(fits, name, true)
            assert abs(p.mean()) < 0.3 and 0.8 < p.std(ddof=1) < 1.3, (num, den, name, p.mean(), p.std(ddof=1))
    # numerators of 0 are values; a denominator of 0 is not, and is counted
    x, a, b = _ratio_profiles(1, (1.0, 6.0), 300.0)
    assert (a == 0).sum() > 5
    f = pf.fit_step_ratio(x, a, b)
    assert f.drawn and f.n_points == 60 and f.n_dropped == 0
    b[7] = 0.0
    f = pf.fit_step_ratio(x, a, b)
    assert f.drawn and f.n_points == 59 and f.n_dropped == 1 and any("left out" in n for n in f.notes)
    # few counts in the denominator are said
    f = pf.fit_step_ratio(*_ratio_profiles(2, (10.0, 30.0), 12.0))
    assert not f.drawn or any("fewer than 20 counts in the denominator" in c for c in f.checks)
    assert pf.fit_step_ratio(x, a, np.zeros_like(b)).status == pf.TOO_FEW


def test_flat_ratio_is_flat_within_counting_statistics():
    # the counting sigma of a flat ratio (from the ratio of the summed counts): a flat stretch is flagged at the
    # rate of the test (1 %), numerators of 0 included in the mean
    flagged, ratios, means = 0, [], []
    for seed in range(400):
        rng = np.random.default_rng(77 * seed + 5)
        a, b = rng.poisson(3.0, 60).astype(float), rng.poisson(300.0, 60).astype(float)
        st = pf.stretch_stats(pf.point_ratio(a, b), pf.ratio_sigma(b, a.sum() / b.sum()))
        assert st.n == 60 and st.n_dropped == 0
        flagged += st.p_flat < pf.P_CHECK
        ratios.append(st.ratio ** 2)
        means.append(st.mean)
    assert flagged <= 400 * 0.01 + 3 * np.sqrt(400 * 0.01 * 0.99)
    assert abs(np.mean(ratios) - 1) < 5 * np.sqrt(2 / (59 * 400))
    assert np.mean(means) == pytest.approx(0.01, rel=0.02)  # with the measured ratio as weight it read 6 % high


def test_a_flat_profile_has_no_step():
    x = np.arange(60) * 0.2
    fits = [pf.fit_step_counts(x, np.random.default_rng(1000 + seed).poisson(200.0, 60).astype(float))
            for seed in range(200)]
    f = fits[0]
    assert f.status == pf.NO_STEP and not f.drawn and f.x0_um is None and f.width_um is None
    assert f.words().startswith("no step detected") and f.significance < f.threshold
    with pytest.raises(ValueError):
        f.curve(x)
    # the threshold is 3 sigma shared between the 59 places: a flat profile passes it less often than 3 sigma would
    assert f.threshold == pytest.approx(stats.norm.isf(stats.norm.sf(3.0) / 59))
    false = sum(f.drawn for f in fits)
    assert false <= stats.binom.ppf(0.9999, 200, 2 * stats.norm.sf(pf.STEP_SIGMA)), false


def test_too_few_points_and_points_without_a_value():
    x, c = _profile(5)
    few = pf.fit_step_counts(x[:7], c[:7])
    assert few.status == pf.TOO_FEW and few.words() == "too few points: 7 in the range, 8 needed" and not few.drawn
    y = c.copy()
    y[[4, 50]] = np.nan
    f = pf.fit_step(x, y, np.sqrt(np.maximum(c, 1.0)))
    assert f.status == pf.FITTED and f.n_points == 58 and f.n_dropped == 2
    assert f.notes[0] == "2 point(s) without a value or without a sigma left out"
    with pytest.raises(ValueError):
        pf.fit_step(x[::-1], c, np.sqrt(c))  # distances must increase


def test_a_step_outside_the_range_is_not_converged():
    # the upper part of a wide transition centred before the first point, with counts high enough for its shape to
    # be seen: the best step lies outside the range, or has no level before it. No curve is given
    for seed in range(10):
        f = pf.fit_step_counts(*_profile(seed, x0_um=-0.5, width_um=4.0, left=800.0, right=24000.0))
        assert f.status == pf.NOT_CONVERGED and not f.drawn and f.words().startswith("not converged: ")
        assert "outside the fitted range" in f.reason or "does not hold both levels" in f.reason
    # a step two points from the end of the range: one level is held by two points
    x, c = _profile(0, x0_um=11.5, width_um=0.02)
    f = pf.fit_step_counts(x, c)
    assert f.status == pf.NOT_CONVERGED and "2 point(s) beyond its 10–90 % stretch on one side, 3 needed" in f.reason


def test_a_bump_is_fitted_with_a_check():
    # a profile that is not a step (a layer: up, then down): the misfit is said, in sigma units
    x = np.arange(60) * 0.2
    truth = 100.0 + 150.0 * np.exp(-0.5 * ((x - 6.0) / 1.2) ** 2)
    f = pf.fit_step_counts(x, np.random.default_rng(7).poisson(truth).astype(float))
    assert f.drawn and f.chi2_reduced > 2 and any("does not describe these points" in c for c in f.checks)
    assert stats.chi2.sf(f.chi2, f.dof) < pf.P_CHECK


def test_values_are_written_to_the_digits_of_their_sigma():
    assert pf.with_sigma(5.12345, 0.0312) == ("5.123", "0.031")
    assert pf.with_sigma(240.52, 3.21) == ("240.5", "3.2")
    assert pf.with_sigma(240.52, 32.1) == ("241", "32")
    assert pf.with_sigma(1.0, float("nan"))[1] == "?"


# ============================================================================ statistics of a stretch
def test_stretch_statistics_equal_the_closed_forms():
    rng = np.random.default_rng(8)
    c = rng.poisson(150.0, 40).astype(float)
    st = pf.stretch_stats(c, np.sqrt(c))
    assert st.n == 40 and st.n_dropped == 0
    assert st.mean == pytest.approx(np.mean(c), rel=1e-14)
    assert st.sd == pytest.approx(np.std(c, ddof=1), rel=1e-14)
    assert st.sem == pytest.approx(np.std(c, ddof=1) / np.sqrt(40), rel=1e-14)
    assert st.counting_sigma == pytest.approx(np.sqrt(np.mean(c)), rel=1e-14)  # Poisson: variance = mean
    assert st.ratio == pytest.approx(np.std(c, ddof=1) / np.sqrt(np.mean(c)), rel=1e-14)
    assert st.p_flat == pytest.approx(stats.chi2.sf(39 * np.var(c, ddof=1) / np.mean(c), 39), rel=1e-12)
    assert st.words() == "flat within counting statistics"
    rec = st.record()
    assert rec["n_points"] == 40 and rec["sd_over_counting_sigma"] == st.ratio and rec["result"] == st.words()
    # counts per second: the same ratio and probability
    rate = pf.stretch_stats(c / 2.0, np.sqrt(c) / 2.0)
    assert rate.ratio == pytest.approx(st.ratio, rel=1e-12) and rate.mean == pytest.approx(st.mean / 2.0)
    assert rate.p_flat == pytest.approx(st.p_flat, rel=1e-9)
    # a point without a value is left out and counted; without sigma, no ratio
    y = c.copy()
    y[3] = np.nan
    gap = pf.stretch_stats(y, np.sqrt(c))
    assert gap.n == 39 and gap.n_dropped == 1 and gap.mean == pytest.approx(np.nanmean(y))
    bare = pf.stretch_stats(c)
    assert bare.ratio is None and bare.p_flat is None and bare.words() == "" and bare.sd == st.sd
    assert pf.stretch_stats(c[:1], np.sqrt(c[:1])).words() == "too few points"
    assert pf.stretch_stats(np.array([])).n == 0


def test_flat_stretches_are_called_flat_and_a_step_is_not():
    rng = np.random.default_rng(9)
    flagged = sum(pf.stretch_stats(c, np.sqrt(c)).p_flat < pf.P_CHECK
                  for c in rng.poisson(150.0, (500, 40)).astype(float))
    assert flagged <= stats.binom.ppf(0.9999, 500, pf.P_CHECK), flagged
    ratios = [pf.stretch_stats(c, np.sqrt(c)).ratio ** 2 for c in rng.poisson(150.0, (500, 40)).astype(float)]
    assert abs(np.mean(ratios) - 1) < 5 * np.sqrt(2 / (39 * 500))
    x, c = _profile(0)
    st = pf.stretch_stats(c, np.sqrt(c))
    assert st.p_flat < 1e-6 and st.ratio > 3 and st.words().startswith("varies: ")


# ============================================================================ the profile menu of the line scan
# The synthetic line scan (tools/make_fixture_maps.py, build_line) is a top-hat: the points n // 3 < i < 2 * n // 3
# hold FIXTURE_RATIO times the counts of the others, with nothing between the two levels (Poisson counts).
FIXTURE_RATIO = 1.8

pytest.importorskip("PySide6")
pytest.importorskip("pyqtgraph")
from tests.test_gui_views import _open_maps, app, settle, win  # noqa: E402,F401  (fixtures)


def _line_view(win, app):
    p, _, lan = _open_maps(win, app)
    lv = win.open_node(p, lan, pin=True)
    settle(app)
    return lv, lan


def _result_windows():
    from PySide6.QtWidgets import QApplication
    from edspresso.gui.profiles import ResultWindow
    return [w for w in QApplication.topLevelWidgets() if isinstance(w, ResultWindow) and w.isVisible()]


def _close_result_windows(app):
    for w in _result_windows():
        w.close()
    settle(app)


def _row_position(panel, i):
    """Screen position of the middle of the i-th stacked profile."""
    return panel.gw.mapToGlobal(panel.gw.mapFromScene(panel.plots[i].vb.sceneBoundingRect().center()))


def _action(menu, start):
    return next(a for a in menu.actions() if a.text().startswith(start))


def _zoom(lv, app, lo_um, hi_um):
    lv.profiles_panel.plots[0].vb.setXRange(lo_um, hi_um, padding=0)
    settle(app)
    return (lv.d >= lo_um) & (lv.d <= hi_um)


def _table(dlg):
    t = dlg.table
    return {t.item(r, 0).text(): [t.item(r, c).text() for c in range(t.columnCount())] for r in range(t.rowCount())}


def test_step_fit_from_the_profile_menu(app, win):
    from edspresso.gui import theme
    from edspresso.gui.profiles import ResidualPlot, max_factor
    lv, lan = _line_view(win, app)
    panel, d, n = lv.profiles_panel, lv.d, lv.d.size
    eps = 1e-6
    grid = (d[1] - d[0]) / 25 + eps  # the interval of x0 is read on a grid of spacing / 25, widened by one place
    rise, fall = (d[n // 3], d[n // 3 + 1]), (d[2 * n // 3 - 1], d[2 * n // 3])  # the two edges of the top-hat
    k = 2
    label = lv.series()[k][0]
    menu = lv.profiles_menu(_row_position(panel, k))
    act = _action(menu, "Fit a step (interface)")
    assert act.text() == f"Fit a step (interface): {label}…"  # the profile under the cursor
    assert act.toolTip() and act.toolTip() != act.text()
    assert not _action(menu, "Clear the fit").isEnabled()

    # ---- the whole line holds two edges: the fit takes one and says that one step does not describe the points
    act.trigger()
    settle(app)
    fit = lv.step["fit"]
    assert fit.status == pf.NOT_RESOLVED and fit.n_points == n
    assert any(e[0] - grid <= fit.x0_bounds_um[0] <= fit.x0_bounds_um[1] <= e[1] + grid for e in (rise, fall))
    assert any("does not describe" in c for c in fit.checks)
    (dlg,) = _result_windows()
    assert not dlg.isModal() and label in dlg.windowTitle() and lan.label in dlg.windowTitle()
    assert isinstance(dlg._extra, ResidualPlot)  # the residual is shown
    rows = _table(dlg)
    assert rows["10–90 % width"][1] == f"< {fit.width_bound_um:.2g}"  # a bound, not a width
    assert rows["10–90 % width"][-1].startswith("! not resolved: a step with no width fits these points as well")
    width_row = list(rows).index("10–90 % width")
    assert dlg.table.item(width_row, dlg.table.columnCount() - 1).foreground().color().name() == \
        theme.tone_color("warning").lower()  # the amber of a check, not an error
    chi2_row = next(v for key, v in rows.items() if key.startswith("Reduced chi-square"))
    assert float(chi2_row[1]) == pytest.approx(fit.chi2_reduced, abs=0.005) and chi2_row[-1].startswith("! ")
    assert "does not describe" in dlg.notes.text() and "\t" in dlg.text()
    assert lv.step["words"] in lv.note.text() and f"Step fit of {label}" in lv.note.text()
    ((plot, item),) = panel._overlay_items  # the curve, over its own profile, over the fitted range
    assert plot is panel.plots[k]
    assert (float(item.xData[0]), float(item.xData[-1])) == pytest.approx(fit.x_range_um)
    assert (float(item.yData[0]), float(item.yData[-1])) == pytest.approx((fit.left, fit.right), rel=1e-9)
    _close_result_windows(app)

    # ---- one edge in view, every profile: the sharp step of the fixture, its two levels and their ratio
    inside = _zoom(lv, app, 2.0, 6.0)
    before, after = inside & (d <= rise[0] + eps), inside & (d >= rise[1] - eps)
    reduced = []
    for j, prof in enumerate(lv.profiles):
        f = lv.fit_step(j)
        c = prof.counts
        assert f.status == pf.NOT_RESOLVED and f.n_points == inside.sum(), (prof.label, f.words())
        assert rise[0] - grid <= f.x0_bounds_um[0] <= f.x0_bounds_um[1] <= rise[1] + grid, prof.label
        assert 0 < f.width_bound_um < fit.x_range_um[1] - fit.x_range_um[0]
        # a level of Poisson counts: the mean of its points, sigma sqrt(mean / n). The point next to the step may
        # belong to the level or not (the width is only bounded): within 1 sigma, and n or n - 1 points
        for level, sigma, part in ((f.left, f.left_sigma, before), (f.right, f.right_sigma, after)):
            assert abs(level - c[part].mean()) < sigma, prof.label
            assert np.sqrt(c[part].mean() / part.sum()) * 0.99 <= sigma <= np.sqrt(c[part].mean() / (part.sum() - 1)) \
                * 1.01, prof.label
        ratio = f.right / f.left
        assert abs(ratio - FIXTURE_RATIO) < 4 * ratio * np.hypot(f.left_sigma / f.left, f.right_sigma / f.right)
        reduced.append(f.chi2_reduced)
    # the sigma are on the right scale: reduced chi-square around 1 (17 degrees of freedom each; the windows of the
    # profiles may share channels, so the band is that of a single profile at 3 sigma)
    assert abs(np.mean(reduced) - 1) < 3 * np.sqrt(2 / (inside.sum() - 4)), reduced
    assert len(_result_windows()) == len(lv.profiles)  # each fit keeps its own window
    _close_result_windows(app)

    # ---- the curve follows the unit and the ÷ max scale; the sentence keeps the unit it was fitted in
    _zoom(lv, app, 2.0, 6.0)
    f = lv.fit_step(k)
    lv._set_unit("cps")
    settle(app)
    ((plot, item),) = panel._overlay_items
    dwell_s = lan.line_data.dwell_s
    assert (float(item.yData[0]), float(item.yData[-1])) == pytest.approx((f.left / dwell_s, f.right / dwell_s))
    assert " counts;" in lv.note.text()
    _zoom(lv, app, 2.0, 6.0)
    per_s = lv.fit_step(k)  # fitted in counts per second: the same step
    assert per_s.left == pytest.approx(f.left / dwell_s, rel=1e-9) and per_s.right_sigma == \
        pytest.approx(f.right_sigma / dwell_s, rel=1e-9)
    assert per_s.x0_bounds_um == pytest.approx(f.x0_bounds_um) and " counts/s;" in lv.note.text()
    lv._set_per_max(True)
    settle(app)
    ((plot, item),) = panel._overlay_items
    assert float(item.yData[-1]) == pytest.approx(per_s.right / (lv.profiles[k].counts.max() / dwell_s))
    assert max_factor(panel.lines[k]) == pytest.approx(dwell_s / lv.profiles[k].counts.max())
    lv._set_layout("overlaid")
    settle(app)
    ((plot, item),) = panel._overlay_items
    assert plot is panel.plots[0]
    lv._set_per_max(False)
    lv._set_unit("counts")
    lv._set_layout("stacked")
    settle(app)
    _close_result_windows(app)

    # ---- Clear the fit
    clear = _action(lv.profiles_menu(_row_position(panel, k)), "Clear the fit")
    assert clear.isEnabled()
    clear.trigger()
    settle(app)
    assert lv.step is None and not panel._overlay_items and "Step fit" not in lv.note.text()

    # ---- a flat stretch (inside the plateau): no step, nothing drawn, and the window says why
    _zoom(lv, app, rise[1] + 0.3, fall[0] - 0.3)
    flat = lv.fit_step(k)
    settle(app)
    assert flat.status == pf.NO_STEP and not panel._overlay_items
    (dlg,) = _result_windows()
    assert "no step detected" in dlg.intro.text() and "no step detected" in lv.note.text()
    assert dlg._extra is None and "Position x0" not in _table(dlg)
    _close_result_windows(app)

    # ---- too few points in view
    few = _zoom(lv, app, 5.0, 5.9)
    assert 0 < few.sum() < pf.MIN_POINTS
    short = lv.fit_step(k)
    assert short.status == pf.TOO_FEW and not panel._overlay_items
    (dlg,) = _result_windows()
    assert f"too few points: {few.sum()} in the range, {pf.MIN_POINTS} needed" in dlg.intro.text()
    _close_result_windows(app)

    # ---- a ratio profile is fitted with its own sigma: two profiles of the same top-hat give a flat ratio
    lv._ratio_setter((lv.profiles[0].key, lv.profiles[1].key))()
    settle(app)
    ratio_fit = lv.fit_step(len(lv.profiles))
    assert ratio_fit.status in (pf.NO_STEP, pf.NOT_CONVERGED) and lv.step["label"] == lv.series()[-1][0]
    lv._ratio_setter(None)()  # its profile is gone: so is the fit
    assert lv.step is None
    win.set_scheme("dark")  # open windows follow the theme without an error
    settle(app)
    win.set_scheme("light")
    _close_result_windows(app)


def test_the_profile_under_the_cursor_is_the_one_fitted(app, win):
    import pyqtgraph as pg
    from edspresso.gui.profiles import PICK_PX
    lv, _ = _line_view(win, app)
    panel = lv.profiles_panel
    lv._set_layout("overlaid")
    settle(app)
    vb, i = panel.plots[0].vb, lv.d.size // 2
    ser = lv.series()
    scene_y = np.array([vb.mapViewToScene(pg.Point(float(lv.d[i]), float(y[i]))).y() for _, y, _, _, _ in ser])
    scene_x = vb.mapViewToScene(pg.Point(float(lv.d[i]), 0.0)).x()

    def screen(y_px):
        from PySide6.QtCore import QPointF
        return panel.gw.mapToGlobal(panel.gw.mapFromScene(QPointF(scene_x, float(y_px))))

    # on a curve: that profile (taken where no other curve is nearer than the picking distance)
    alone = [j for j in range(len(ser)) if np.min(np.abs(np.delete(scene_y, j) - scene_y[j])) > PICK_PX]
    assert alone
    for j in alone:
        assert panel.line_at_global(screen(scene_y[j])) == j
        assert _action(lv.profiles_menu(screen(scene_y[j])), "Fit a step").text().endswith(f": {ser[j][0]}…")
    # away from every curve: none, and the menu offers the first profile shown
    edges = np.sort(np.concatenate([scene_y, [vb.sceneBoundingRect().bottom()]]))
    gap = int(np.argmax(np.diff(edges)))
    assert edges[gap + 1] - edges[gap] > 2 * PICK_PX + 2
    away = screen(0.5 * (edges[gap] + edges[gap + 1]))
    assert panel.line_at_global(away) is None
    assert _action(lv.profiles_menu(away), "Fit a step").text().endswith(f": {ser[0][0]}…")


def test_statistics_of_the_stretch_in_view(app, win):
    from edspresso.gui import theme
    lv, lan = _line_view(win, app)
    panel, d, n = lv.profiles_panel, lv.d, lv.d.size
    act = _action(lv.profiles_menu(_row_position(panel, 0)), "Statistics of this stretch")
    assert act.toolTip() and act.toolTip() != act.text()

    def check(dlg, inside, profiles, scale=1.0):
        """Every row against the closed forms computed here from the stored counts."""
        t = dlg.table
        assert all(t.horizontalHeaderItem(c).toolTip() for c in range(t.columnCount()))
        flagged = 0
        for r, prof in enumerate(profiles):
            c = prof.counts[inside] * scale
            m, sd = c.mean(), c.std(ddof=1)
            counting = np.sqrt(prof.counts[inside].mean()) * scale  # Poisson: variance = mean
            cells = [t.item(r, col).text() for col in range(t.columnCount())]
            assert cells[0] == prof.label and int(cells[1]) == inside.sum()
            sem = sd / np.sqrt(c.size)
            assert float(cells[2]) == pytest.approx(m, abs=0.051 * sem)  # written to the digits of its error
            assert float(cells[3]) == pytest.approx(sem, rel=0.06)  # two significant digits
            assert float(cells[4]) == pytest.approx(sd, rel=1e-3)
            assert float(cells[5]) == pytest.approx(counting, rel=1e-3)
            assert float(cells[6]) == pytest.approx(sd / counting, abs=0.0051)
            # the index of dispersion of Poisson counts: (n - 1) variance / mean follows chi-square(n - 1)
            varies = stats.chi2.sf((c.size - 1) * (sd / counting) ** 2, c.size - 1) < pf.P_CHECK
            assert cells[7].startswith("! varies: ") == varies and (varies or cells[7].startswith("flat"))
            if varies:
                assert t.item(r, 7).foreground().color().name() == theme.tone_color("warning").lower()
            flagged += varies
        return flagged

    # ---- inside the plateau of the fixture: flat within counting statistics
    plateau = _zoom(lv, app, d[n // 3 + 1] + 0.3, d[2 * n // 3 - 1] - 0.3)
    act.trigger()
    settle(app)
    (dlg,) = _result_windows()
    assert not dlg.isModal() and lan.label in dlg.windowTitle()
    assert dlg.table.rowCount() == len(lv.series()) == len(lv.profiles)
    assert f"{plateau.sum()} point(s)" in dlg.intro.text() and "\t" in dlg.text()
    flagged = check(dlg, plateau, lv.profiles)
    assert flagged <= stats.binom.ppf(0.9999, len(lv.profiles), pf.P_CHECK), flagged
    _close_result_windows(app)

    # ---- the whole line, in counts per second: the top-hat varies in every profile, by the same ratio as in counts
    lv._set_unit("cps")  # the view shows the whole line again
    settle(app)
    whole = np.ones(n, dtype=bool)
    dlg = lv.stretch_statistics()
    assert check(dlg, whole, lv.profiles, 1.0 / lan.line_data.dwell_s) == len(lv.profiles)
    assert "counts/s" in dlg.intro.text()
    lv._set_unit("counts")
    _close_result_windows(app)

    # ---- a ratio profile: one more row, with its own counting sigma
    a, b = lv.profiles[0], lv.profiles[1]
    lv._ratio_setter((a.key, b.key))()
    settle(app)
    dlg = lv.stretch_statistics()
    t = dlg.table
    assert t.rowCount() == len(lv.profiles) + 1 and t.item(t.rowCount() - 1, 0).text() == f"{a.label} / {b.label}"
    assert (b.counts > 0).all() and (a.counts > 0).all()
    r = a.counts / b.counts
    # counting sigma of a flat ratio: from the ratio of the summed counts and each denominator (the formula of
    # `ratio_sigma`, typed here; it is compared with simulated ratios in its own test)
    pooled = a.counts.sum() / b.counts.sum()
    sigma_rms = np.sqrt(np.mean(pooled / b.counts * ((1 + 3 / b.counts) + pooled * (1 + 6 / b.counts))))
    last = [t.item(t.rowCount() - 1, col).text() for col in range(t.columnCount())]
    assert float(last[2]) == pytest.approx(r.mean(), abs=0.051 * r.std(ddof=1) / np.sqrt(n))
    assert float(last[5]) == pytest.approx(sigma_rms, rel=1e-3)
    assert float(last[6]) == pytest.approx(r.std(ddof=1) / sigma_rms, abs=0.0051)
    # both profiles are the same top-hat: their ratio does not step with them
    assert float(last[6]) < float(t.item(0, 6).text()) and float(last[6]) < float(t.item(1, 6).text())
    assert "a ratio profile has no unit" in dlg.intro.text()
    _close_result_windows(app)
