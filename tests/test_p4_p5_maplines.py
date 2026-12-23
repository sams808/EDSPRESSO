"""P4 maps / P5 line scans: reader, checks, exports.

tests/data/synthetic_maps.edaxh5 (real layout, synthetic counts; tools/make_fixture_maps.py) always runs.
Real-file tests read a project with maps and a line scan (tests/local_paths.json "maps_file" or EDSPRESSO_MAPS_FILE)
and skip when it is absent.
"""

from __future__ import annotations

import csv
import json
import os
from pathlib import Path

import numpy as np
import pytest

from edspresso.core.checks import check_analysis
from edspresso.export.image import read_tiff_pixel_um
from edspresso.export.mapline import export_line, export_map
from edspresso.io.reader import open_project

DATA = Path(__file__).parent / "data"
SYNTH = DATA / "synthetic_maps.edaxh5"
_LOCAL_FILE = Path(__file__).with_name("local_paths.json")
LOCAL = json.loads(_LOCAL_FILE.read_text(encoding="utf-8")) if _LOCAL_FILE.is_file() else {}
REAL = Path(os.environ.get("EDSPRESSO_MAPS_FILE") or LOCAL.get("maps_file") or "maps-file-not-set")
real = pytest.mark.skipif(not REAL.is_file(), reason=f"real map file not found: {REAL}")


@pytest.fixture
def synth():
    p = open_project(SYNTH)
    yield p
    p.close()


def _one(project, pred):
    return next(a for _, _, a in project.iter_analyses() if pred(a))


def test_kinds_and_sizes_from_the_file(synth):
    m_an = _one(synth, lambda a: a.is_map)
    l_an = _one(synth, lambda a: a.is_line)
    assert m_an.kind == "Map" and l_an.kind == "Line scan"
    m = m_an.map_data
    assert (m.n_lines, m.n_points, m.n_channels) == (16, 20, 1500)  # the fixture's own size, not a default
    assert m.spd.shape == (16, 20)
    assert l_an.line_data.spectra.shape == (62, 1536)


def test_element_maps_are_inclusive_windows_of_the_cube(synth):
    m = _one(synth, lambda a: a.is_map).map_data
    ems = m.element_maps
    assert ems
    rec = m.window_maps([(e.start_channel, e.end_channel) for e in ems])
    for e, r in zip(ems, rec):
        assert np.array_equal(e.counts, r), e.label
        assert np.array_equal(r, m.window_map(e.start_channel, e.end_channel))


def test_cube_sum_equals_sum_spectrum_and_region_spectra(synth):
    an = _one(synth, lambda a: a.is_map)
    m = an.map_data
    s = m.sum_spectrum_from_cube()
    assert np.array_equal(s, an.spectrum.counts[:m.n_channels])
    # a region sum is the sum of its pixel spectra
    r = m.region_spectrum(2, 5, 3, 7)
    manual = sum(m.pixel_spectrum(i, j) for i in range(2, 5) for j in range(3, 7))
    assert np.array_equal(r, manual)
    mask = np.zeros((m.n_lines, m.n_points), bool)
    mask[0, 0] = mask[3, 4] = True
    assert np.array_equal(m.region_spectrum(0, m.n_lines, 0, m.n_points, mask),
                          m.pixel_spectrum(0, 0) + m.pixel_spectrum(3, 4))
    with pytest.raises(IndexError):
        m.pixel_spectrum(m.n_lines, 0)
    with pytest.raises(ValueError):
        m.window_map(10, m.n_channels)


def test_nominal_live_time_and_total_counts(synth):
    m = _one(synth, lambda a: a.is_map).map_data
    assert m.nominal_live_time_s == pytest.approx(m.n_lines * m.n_points * m.dwell_us * 1e-6 * m.n_frames, rel=1e-6)
    # CPS = total counts per pixel incl. counts above the cube's last channel: >= the cube total
    assert np.all(m.total_counts >= m.pixel_totals_from_cube())


def test_phase_index_map(synth):
    m = _one(synth, lambda a: a.is_map).map_data
    idx, notes, unmatched = m.phase_index_map()
    assert not notes and not unmatched
    for i, ph in enumerate(m.phases):
        if ph.name != "Unallocated":
            assert int((idx == i).sum()) == ph.n_pixels_stored


def test_line_geometry_and_profiles(synth):
    ln = _one(synth, lambda a: a.is_line).line_data
    assert ln.length_um == pytest.approx(float(ln.distance_um[-1]), abs=1e-3)
    for p in ln.profiles:
        assert np.array_equal(p.counts, ln.window_profile(p.start_channel, p.end_channel))


def test_checks_are_calm(synth):
    for _, _, a in synth.iter_analyses():
        flags = check_analysis(a)
        assert not [f for f in flags if f.level == "error"]
        if a.is_map:
            assert any("nominal" in f.message for f in flags)
            assert not any("exceeds preset" in f.message for f in flags)


def test_live_time_rounding_is_not_flagged():
    """APEX stores 25.000002 s for a 25 s preset (seen in real files): no flag; a real excess still is."""
    from types import SimpleNamespace

    from tests.test_p2_core import make_spec

    def flags(live_s):
        sp = make_spec(np.full(2048, 5), lt=live_s)
        sp.preset_value_s = 25.0
        an = SimpleNamespace(h5path="/x", is_map=False, is_line=False, attrs={}, spectrum=sp, quant=None)
        return [f.message for f in check_analysis(an) if "exceeds preset" in f.message]

    assert flags(float(np.float32(25.000002))) == []
    assert flags(25.0) == []
    assert len(flags(25.5)) == 1


def test_exports(synth, tmp_path):
    m_an = _one(synth, lambda a: a.is_map)
    files = export_map(m_an.map_data, tmp_path, "map", cube_npy=True)
    tifs = [f for f in files if f.suffix == ".tif"]
    assert len(tifs) == len(m_an.map_data.element_maps) + 2
    px = read_tiff_pixel_um(tifs[0])
    assert px == pytest.approx((m_an.map_data.pixel_um_x, m_an.map_data.pixel_um_y), rel=1e-6)
    cube = np.load(next(f for f in files if f.suffix == ".npy"))
    assert cube.shape == (16, 20, 1500) and np.array_equal(cube, m_an.map_data.read_block(0, 16))
    assert {f.suffix for f in files} >= {".pdf", ".svg", ".png", ".json", ".csv"}
    l_an = _one(synth, lambda a: a.is_line)
    files = export_line(l_an.line_data, tmp_path, "line")
    prof = next(f for f in files if f.name == "line_profiles.csv")
    rows = [r for r in csv.reader(prof.open(encoding="utf-8")) if r and not r[0].startswith("#")]
    assert len(rows) == 1 + 62
    first = l_an.line_data.profiles[0]
    assert [int(r[2]) for r in rows[1:]] == first.counts.tolist()


def test_metadata_of_maps_and_lines(synth):
    from edspresso.core.metadata import node_entries
    for _, _, a in synth.iter_analyses():
        e = {x.quantity: x for x in node_entries(a)}
        assert e["Dead-time fraction (derived)"].value is None  # a sum over many dwells has no single dead time
        assert e["Scan duration (derived)"].value is None
        if a.is_line:
            ln = a.line_data
            assert e["Line start, end"].value == pytest.approx((*ln.start_um, *ln.end_um))
            assert e["Points"].value == ln.n_points
        if a.is_map:
            assert e["Pixels (x × y)"].value == (20, 16)


def test_region_and_point_spectra(synth):
    from edspresso.core.mapline import line_point_spectrum, map_region_spectrum
    m_an = _one(synth, lambda a: a.is_map)
    m = m_an.map_data
    sp = map_region_spectrum(m_an, 1, 4, 2, 7)
    assert np.array_equal(sp.counts, m.region_spectrum(1, 4, 2, 7))
    assert sp.n_channels == m.n_channels and np.array_equal(sp.energy_kev, m.energy_kev)
    assert sp.live_time_s == pytest.approx(15 * m.dwell_us * 1e-6 * m.n_frames)
    assert np.isnan(sp.count_rate_kcps) and sp.hv_kv == m_an.spectrum.hv_kv
    assert m_an.spectrum.counts is not sp.counts and "derived" not in m_an.spectrum.header  # the original is untouched
    l_an = _one(synth, lambda a: a.is_line)
    p = line_point_spectrum(l_an, 5)
    assert np.array_equal(p.counts, l_an.line_data.spectra[5]) and p.live_time_s == l_an.line_data.dwell_s
    with pytest.raises(IndexError):
        line_point_spectrum(l_an, l_an.line_data.n_points)


# ------------------------------------------------------------------ real file
@pytest.fixture(scope="module")
def real_maps():
    p = open_project(REAL)
    yield p
    p.close()


@real
def test_real_kinds(real_maps):
    kinds = {}
    for _, _, a in real_maps.iter_analyses():
        kinds[a.kind] = kinds.get(a.kind, 0) + 1
    assert kinds == {"Selected Area": 30, "Map": 11, "Full Area": 1, "Line scan": 1}


@real
def test_real_map_sizes_vary_and_element_maps_match(real_maps):
    sizes = set()
    for _, _, a in real_maps.iter_analyses():
        if a.is_map:
            m = a.map_data
            sizes.add((m.n_points, m.n_lines))
            if m.n_points <= 256:  # the small ones: full recomputation is quick
                rec = m.window_maps([(e.start_channel, e.end_channel) for e in m.element_maps])
                assert all(np.array_equal(e.counts, r) for e, r in zip(m.element_maps, rec))
                assert np.array_equal(m.sum_spectrum_from_cube(), a.spectrum.counts[:m.n_channels])
    assert sizes == {(128, 100), (256, 200), (512, 400), (1024, 800)}


@real
def test_real_percent_quant_is_converted_and_reported(real_maps):
    a = next(a for _, _, a in real_maps.iter_analyses() if a.label == "Area 6 / Live Map 1")
    q = a.quant
    assert float(q.wt_frac.sum()) == pytest.approx(1.0, abs=1e-5)
    assert any("percent" in p for p in q.processing)
    # the APEX report of this map (an independent source); its values live in the local JSON, not in the repository
    chk = LOCAL.get("maps_report_check")
    if not chk:
        pytest.skip("no maps_report_check in tests/local_paths.json")
    from edspresso.core.quant import quant_table
    t = quant_table(q, a.label)
    row = next(r for r in t.rows if r.symbol == chk["symbol"])
    assert 100 * row.at_frac == pytest.approx(chk["at_pct"], abs=0.2)
    assert 100 * row.wt_rel_unc == pytest.approx(chk["error_pct"], abs=0.06)


@real
def test_real_phase_disagreement_is_flagged(real_maps):
    a = next(a for _, _, a in real_maps.iter_analyses() if a.label == "Area 5 / Live Map 1")
    assert any("match no listed phase" in f.message and f.level == "warning" for f in check_analysis(a))


@real
def test_real_line(real_maps):
    a = next(a for _, _, a in real_maps.iter_analyses() if a.is_line)
    ln = a.line_data
    assert ln.length_um == pytest.approx(12.2, abs=1e-3)
    assert ln.n_points == 62
