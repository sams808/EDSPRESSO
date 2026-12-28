"""Small counting-statistics helpers shared by the views (closed forms; nothing here reads a file).

- `time_factor`: by how much the live time must grow for a counting uncertainty to reach a target. Counting noise
  only: the relative uncertainty of a net peak falls as 1 / sqrt(time) at constant count rate.
- `largest_difference`: of several measurements of one quantity, the pair that differs most in units of the
  uncertainty of their difference.
- `add_spectra`: the sum of spectra acquired on one energy axis (counts and live times add).
"""

from __future__ import annotations

import dataclasses
import re
from math import sqrt

import numpy as np

from ..io.model import Spectrum

ADDED_NOTE = "added spectra"  # start of the "derived" header note of a sum made by `add_spectra`


def time_factor(rel_unc: float, target_rel_unc: float) -> float:
    """Factor on the live time that brings a relative counting uncertainty `rel_unc` to `target_rel_unc`:
    (rel / target)^2, from sigma_rel proportional to 1 / sqrt(t). NaN when either is not a positive number."""
    if not (np.isfinite(rel_unc) and np.isfinite(target_rel_unc) and rel_unc > 0 and target_rel_unc > 0):
        return float("nan")
    return (rel_unc / target_rel_unc) ** 2


_DATASET = re.compile(r"/(SPC|SPD|LSD)(?=$|[ \[])")  # stored spectrum, map cube, line-scan spectra (docs/FORMAT.md)


def acquisition(source: str) -> tuple[str, str] | None:
    """(acquisition, "whole" or "part") of a spectrum from its source text: the analysis its counts were acquired
    in, and whether it is the stored spectrum of that analysis (.../SPC: for a map or a line scan, the sum of all
    its pixels or points) or a sum over some of its pixels or points (.../SPD..., .../LSD...). None for anything
    else (a sum made by `add_spectra`, a spectrum from elsewhere). A whole and a part of one acquisition share
    counts; two parts may."""
    m = _DATASET.search(str(source))
    return (source[:m.start()], "whole" if m.group(1) == "SPC" else "part") if m else None


def shares_counts(source_a: str, source_b: str) -> bool:
    """True when one spectrum is the whole of an acquisition and the other a part of it: the part's counts are in
    the whole, so the two are not independent measurements."""
    a, b = acquisition(source_a), acquisition(source_b)
    return a is not None and b is not None and a[0] == b[0] and {a[1], b[1]} == {"whole", "part"}


def sum_parts(source: str) -> list[str] | None:
    """Sources of the spectra a sum made by `add_spectra` holds, read from its source text (a sum of sums is opened
    up; each with its file in front, as the spectrum added had it). None when `source` is not such a sum; [] when
    the text cannot be taken apart (a name with an unbalanced square bracket)."""
    text = str(source)
    key = f"{ADDED_NOTE} ["
    i = text.find(key)
    if i < 0 or not text.endswith("]") or not (i == 0 or text[:i].endswith("::")):
        return None
    front, body = text[:i], text[i + len(key):-1]
    parts, depth, start, k = [], 0, 0, 0
    while k < len(body):
        if body[k] == "[":
            depth += 1
        elif body[k] == "]":
            depth -= 1
            if depth < 0:
                return []
        elif depth == 0 and body.startswith(" + ", k):
            parts.append(body[start:k])
            start = k = k + 3
            continue
        k += 1
    if depth != 0:
        return []
    parts.append(body[start:])
    out: list[str] = []
    for p in parts:
        inner = sum_parts(front + p)
        if inner == []:
            return []
        out += [front + p] if inner is None else inner
    return out


def shared_with(sources) -> list[int | None]:
    """Which of the spectra shown together repeat counts of another one. Per spectrum: None when it stands as a
    measurement of its own, else the index of a spectrum that stays and holds some of the same counts. A sum made by
    `add_spectra` holds the counts of each spectrum added (`sum_parts`); the stored spectrum of a map or a line scan
    holds those of each of its regions or points (`shares_counts`). The simplest ones stay: a region before its
    whole, a spectrum before a sum that holds it, a small sum before a larger one. Two regions of one map both stay,
    also when their source texts are equal: the text does not say whether they overlap, and two masks of the same
    number of pixels read alike. A sum whose text cannot be taken apart stays only when it is alone."""
    sources = [str(s) for s in sources]
    leaves = [sum_parts(s) for s in sources]

    def rank(i):
        acq = acquisition(sources[i])
        return (leaves[i] is not None, len(leaves[i] or ()), acq is not None and acq[1] == "whole", i)

    def repeats(i, j):
        if leaves[i] == [] or leaves[j] == []:
            return True
        if leaves[i] is None and leaves[j] is None:  # two spectra as stored or selected
            acq = acquisition(sources[i])
            return shares_counts(sources[i], sources[j]) or (
                sources[i] == sources[j] and not (acq is not None and acq[1] == "part"))
        return any(a == b or shares_counts(a, b) for a in (leaves[i] or [sources[i]])
                   for b in (leaves[j] or [sources[j]]))

    out: list[int | None] = [None] * len(sources)
    stay: list[int] = []
    for i in sorted(range(len(sources)), key=rank):
        j = next((j for j in stay if repeats(i, j)), None)
        if j is None:
            stay.append(i)
        else:
            out[i] = j
    return out


def largest_difference(values, sigmas, skip=None) -> tuple[float, int, int] | None:
    """(difference in sigma units, i, j) of the pair of measurements that differs most: |v_i - v_j| over
    sqrt(s_i^2 + s_j^2), the 1-sigma of the difference of two independent measurements. Entries with a non-finite
    value or a sigma that is not positive are left out, and the pairs for which skip(i, j) is true (measurements
    that are not independent); None when no pair remains."""
    v, s = np.asarray(values, dtype=float), np.asarray(sigmas, dtype=float)
    ok = [k for k in range(v.size) if np.isfinite(v[k]) and np.isfinite(s[k]) and s[k] > 0]
    best = None
    for a in range(len(ok)):
        for b in range(a + 1, len(ok)):
            i, j = ok[a], ok[b]
            if skip is not None and skip(i, j):
                continue
            d = abs(v[i] - v[j]) / sqrt(s[i] ** 2 + s[j] ** 2)
            if best is None or d > best[0]:
                best = (float(d), i, j)
    return best


def add_spectra(spectra: list[Spectrum], label: str) -> Spectrum:
    """Sum of spectra: counts added channel by channel (int64), live times added. They must share one energy axis,
    one beam energy and one detector resolution, each with a live time, and no two may come from one map or line
    scan (the whole and a part hold the same counts; two parts may) (ValueError otherwise, saying which and why):
    adding spectra on different axes would need resampling, which this app never does, and a sum of two peak
    widths has no single width. The header and geometry are those of the first spectrum (take-off angles that
    differ are said in the note); the recorded count rate and dead time of one acquisition do not apply to a sum
    (NaN, None); EDAX's element list is the union of the lists."""
    if len(spectra) < 2:
        raise ValueError("at least two spectra are needed for a sum")
    first = spectra[0]
    for sp in spectra:
        if not (np.isfinite(sp.live_time_s) and sp.live_time_s > 0):
            raise ValueError(f"'{sp.label}' has no live time recorded: its counts cannot be added to counts per "
                             f"second of the others")
    seen: dict[str, str] = {}
    for sp in spectra:
        acq = acquisition(sp.source)
        if acq is not None and acq[0] in seen:
            raise ValueError(f"'{sp.label}' and '{seen[acq[0]]}' come from one map or line scan: they may hold the "
                             f"same counts. Select one region that covers both instead")
        if acq is not None:
            seen[acq[0]] = sp.label
    for sp in spectra[1:]:
        if sp.resolution_ev != first.resolution_ev:
            raise ValueError(f"'{sp.label}' was acquired at a detector resolution of {sp.resolution_ev:g} eV, "
                             f"'{first.label}' at {first.resolution_ev:g} eV: their peaks have different widths")
        if sp.counts.shape != first.counts.shape or sp.ev_per_channel != first.ev_per_channel \
                or sp.offset_ev != first.offset_ev or not np.array_equal(sp.energy_kev, first.energy_kev):
            raise ValueError(f"'{sp.label}' is not on the energy axis of '{first.label}' "
                             f"({sp.counts.size} channels of {sp.ev_per_channel:g} eV from {sp.offset_ev:g} eV, "
                             f"against {first.counts.size} of {first.ev_per_channel:g} eV from {first.offset_ev:g} eV)")
        if sp.hv_kv != first.hv_kv:
            raise ValueError(f"'{sp.label}' was acquired at {sp.hv_kv:g} kV, '{first.label}' at {first.hv_kv:g} kV")
    counts = np.sum([np.asarray(sp.counts, dtype=np.int64) for sp in spectra], axis=0)
    live_time_s = float(sum(sp.live_time_s for sp in spectra))
    note = f"{ADDED_NOTE} ({len(spectra)}): " + "; ".join(sp.label for sp in spectra)
    nominal = sum("nominal" in str(sp.header.get("derived", "")) for sp in spectra)
    if nominal:
        note += f"; live time nominal for {nominal} of them (summed from pixels or points)"
    angles = sorted({float(sp.takeoff_deg) for sp in spectra})
    if len(angles) > 1:
        note += (f"; take-off angles from {angles[0]:g} to {angles[-1]:g} degrees: that of the first, "
                 f"{first.takeoff_deg:g}, is kept")
    # one file: the source keeps "file::" in front, so the sum is still a spectrum of that file (calibration of the
    # Composition tab, kept name and colour); several files: no file in front
    files = {sp.source.split("::", 1)[0] for sp in spectra if "::" in sp.source}
    if len(files) == 1 and all("::" in sp.source for sp in spectra):
        source = f"{files.pop()}::{ADDED_NOTE} [" + " + ".join(sp.source.split("::", 1)[1] for sp in spectra) + "]"
    else:
        source = f"{ADDED_NOTE} [" + " + ".join(sp.source for sp in spectra) + "]"
    return dataclasses.replace(
        first, counts=counts, live_time_s=live_time_s, count_rate_kcps=float("nan"), dead_time_recorded=None,
        z_identified=sorted({z for sp in spectra for z in sp.z_identified}), peak_ids=[],
        header={**first.header, "derived": note}, label=label, source=source)
