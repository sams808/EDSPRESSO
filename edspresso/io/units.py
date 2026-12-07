"""Unit conversions for raw EDAX fields. Each one is documented in docs/FORMAT.md section 6."""

from __future__ import annotations

from datetime import datetime, timedelta

import numpy as np

_NET_EPOCH = datetime(1, 1, 1)

# What decoded timestamps mean (FORMAT.md 3). Stated by the instrument user on 2026-12-06 and consistent
# with a copy of the reference file (created on the laptop 23 min after the last scan). Shown next to every time.
CLOCK_UNIT = "instrument clock"
CLOCK_NOTE = ("US Pacific wall time of an offline instrument PC, not synchronised (drift about ±5 min, per the "
              "instrument user); time zone not stored in the file, never converted")

# SPCXML.Shells codes (FORMAT.md 5, verified against EDAX peak-ID line codes in the reference file)
_SHELLS = {1: "K", 2: "L", 3: "M"}
# SPC.LineNumberOfPeakIds codes
_PEAKID_LINES = {100: "K", 200: "L", 300: "M"}


def ticks_to_datetime(ticks: int) -> datetime:
    """.NET DateTime.Ticks (100 ns since 0001-01-01) -> naive datetime on the instrument clock.

    The time zone is not stored in the file. Per the instrument user it is US Pacific wall time, drifting
    about ±5 min (FORMAT.md 3, `CLOCK_NOTE`); the result is never converted.
    """
    ticks = int(ticks)
    if ticks <= 0:
        raise ValueError(f"non-positive .NET tick count: {ticks}")
    return _NET_EPOCH + timedelta(microseconds=ticks // 10)


def kvolt_to_kv(kvolt_raw: int) -> float:
    """FOVIPR.KVolt (kV x 10, int16) -> kV."""
    return int(kvolt_raw) / 10.0


def wd_raw_to_mm(wd_raw: int) -> float:
    """FOVIPR.WorkingDistance / SPC.WorkingDistance (mm x 100, int16) -> mm."""
    return int(wd_raw) / 100.0


def energy_axis_kev(n_channels: int, ev_per_channel: float, offset_ev: float = 0.0) -> np.ndarray:
    """Energy of each channel in keV: (offset_ev + i * ev_per_channel) / 1000, i = 0..n-1.

    Channel 0 sits at offset_ev; the last channel at offset_ev + (n-1)*ev_per_channel
    (SPC.EndEnergy = 40.95 keV for 4096 x 10 eV, FORMAT.md 5).
    """
    if n_channels <= 0:
        raise ValueError(f"n_channels must be positive, got {n_channels}")
    if not ev_per_channel > 0:
        raise ValueError(f"ev_per_channel must be positive, got {ev_per_channel}")
    return (float(offset_ev) + np.arange(int(n_channels), dtype=np.float64) * float(ev_per_channel)) / 1000.0


def shell_name(code: int) -> str:
    """SPCXML.Shells / SPC.ZShells code -> 'K' / 'L' / 'M' ('?<code>' if unknown)."""
    return _SHELLS.get(int(code), f"?{int(code)}")


def peakid_line_name(code: int) -> str:
    """SPC.LineNumberOfPeakIds code -> 'K' / 'L' / 'M' ('?<code>' if unknown)."""
    return _PEAKID_LINES.get(int(code), f"?{int(code)}")
