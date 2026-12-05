from datetime import datetime

import numpy as np
import pytest

from edspresso.io import units
from edspresso.io.elements import atomic_number, symbol


def test_ticks_decode():
    # .NET ticks of 2020-02-29 13:45:07.1234567 (a leap day; computed independently as 100 ns steps since 0001-01-01)
    assert units.ticks_to_datetime(637185807071234567) == datetime(2020, 2, 29, 13, 45, 7, 123456)


def test_ticks_epoch_and_invalid():
    assert units.ticks_to_datetime(10) == datetime(1, 1, 1, 0, 0, 0, 1)
    with pytest.raises(ValueError):
        units.ticks_to_datetime(0)


def test_scaled_integer_fields():
    assert units.kvolt_to_kv(150) == 15.0
    assert units.wd_raw_to_mm(1234) == pytest.approx(12.34)
    assert units.wd_raw_to_mm(1000) == 10.0


def test_energy_axis():
    e = units.energy_axis_kev(4096, 10.0, 0.0)
    assert e.shape == (4096,)
    assert e[0] == 0.0 and e[104] == pytest.approx(1.04) and e[-1] == pytest.approx(40.95)
    assert np.allclose(units.energy_axis_kev(3, 5.0, -20.0), [-0.02, -0.015, -0.01])
    with pytest.raises(ValueError):
        units.energy_axis_kev(10, 0.0)


def test_shell_codes():
    assert [units.shell_name(c) for c in (1, 2, 3, 7)] == ["K", "L", "M", "?7"]
    assert [units.peakid_line_name(c) for c in (100, 200, 300)] == ["K", "L", "M"]


def test_float32_text_is_lossless():
    from edspresso.io.h5util import f32_to_float
    rng = np.random.default_rng(0)
    vals = np.concatenate([rng.normal(0, 1e3, 2000), rng.uniform(0, 1, 2000), [90.125, 0.3456789, 125.25391, 0.0]]).astype(np.float32)
    for v in vals:
        assert np.float32(f32_to_float(v)) == v
    assert f32_to_float(np.float32(94.373)) == 94.373


def test_symbols():
    assert symbol(34) == "Se" and symbol(75) == "Re" and symbol(8) == "O"
    assert atomic_number("se") == 34
