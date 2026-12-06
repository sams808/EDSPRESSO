"""Cross-checks for maps (SamplingRegionType 5), line scans (2), spots and selected areas.

Read-only. Tests the hypotheses written in docs/FORMAT.md sections 7-9 on a real file:

- SPD cube: shape, dtype, saturation of the 1-byte channel counts, sum over pixels vs the stored
  SPC sum spectrum, per-pixel totals vs CPS, ROI .dat maps vs channel-window sums of SPD
  (inclusive / exclusive end), uniformity of counts per row (complete frames or not).
- PHASEOVERLAYDAT colour values vs PHASES Ratios @Color and @NumberOfPoints.
- LSD line spectra: sum vs SPC, ROI profiles vs window sums, CSV ElementCounts vs ROIs,
  REGION endpoints (fractions of the field) vs CSV Distance.
- REGION records and SamplingRegionType of every analysis.

Usage:
    py -3.11 tools/survey_maps_lines.py PATH.edaxh5 [--maps N]   (N = how many maps to load fully; default all)
"""

from __future__ import annotations

import argparse
import sys
from collections import Counter
from pathlib import Path

import h5py
import numpy as np


def rec(ds):
    r = ds[0]
    return {n: r[n] for n in ds.dtype.names}


def a0(obj, key, default=None):
    v = obj.attrs.get(key)
    if v is None:
        return default
    v = np.asarray(v).reshape(-1)
    return v[0] if v.size == 1 else v


def argb(v: int) -> str:
    return f"0x{(int(v) & 0xFFFFFFFF):08X}"


def window_check(cube_sum_fn, roi_ds, start, end, label):
    """Compare a stored ROI array to the inclusive and exclusive channel-window sums."""
    stored = roi_ds[()].astype(np.int64)
    inc = cube_sum_fn(start, end + 1)
    exc = cube_sum_fn(start, end)
    d_inc = int(np.abs(stored - inc).max())
    d_exc = int(np.abs(stored - exc).max())
    print(f"      {label:<6} ch {start}-{end}: stored sum {stored.sum():>9}  |stored-incl|max {d_inc:>5}  "
          f"|stored-excl|max {d_exc:>5}")
    return d_inc, d_exc


def survey_map(g, an_name, field_g):
    print(f"\n  MAP {g.name}")
    for k in ("SamplingRegionType", "IsScanSuccessful", "ScanEndTime", "TimeStamp", "Description"):
        print(f"    @{k} = {a0(g, k)}")
    spd = g["SPD"]
    attrs = {k: a0(spd, k) for k in spd.attrs if k != "Filler"}
    print(f"    SPD dataset shape {spd.shape} dtype {spd.dtype} chunks {spd.chunks}")
    print(f"    SPD attrs {attrs}")
    cube = spd[()]  # (lines, points, channels) uint8 after h5py expands the array dtype
    print(f"    cube {cube.shape} {cube.dtype} max {cube.max()}  n(==255) {(cube == 255).sum()}  "
          f"n(>=250) {(cube >= 250).sum()}  total {int(cube.sum(dtype=np.int64))}")
    spc = rec(g["SPC"])
    counts = np.asarray(spc["SpectrumCounts"], dtype=np.int64)
    s = cube.sum(axis=(0, 1), dtype=np.int64)
    n = s.shape[0]
    print(f"    SPC sum spectrum: total {counts.sum()}  nonzero last ch {np.flatnonzero(counts).max()}  "
          f"channels>={n} total {counts[n:].sum()}")
    print(f"    sum(SPD over pixels) vs SPC[:{n}]: max |diff| {int(np.abs(s - counts[:n]).max())}  "
          f"(SPD total {s.sum()}, SPC total {counts.sum()})")
    print(f"    SPC LiveTime {float(spc['LiveTime'])}  CountRate {float(spc['CountRate'])}  "
          f"PresetValue {float(spc['PresetValue'])}  evPch {float(spc['evPch'])}")
    px_total = cube.sum(axis=2, dtype=np.int64)
    cps = g["CPS"][()]
    print(f"    CPS {cps.shape} min {cps.min()} max {cps.max()}  |CPS - per-pixel SPD total| max "
          f"{float(np.abs(cps - px_total).max())}  CPS attrs NumberOfFrames={a0(g['CPS'], 'NumberOfFrames')}")
    rows = px_total.mean(axis=1)
    q = len(rows) // 4
    print(f"    mean counts/pixel by quarter of rows: {[round(float(rows[i*q:(i+1)*q].mean()), 2) for i in range(4)]}")
    print(f"    mean counts/pixel first 5 rows {np.round(rows[:5], 1).tolist()} last 5 rows {np.round(rows[-5:], 1).tolist()}")
    # ROI maps
    rg = g["ROIs"]
    print(f"    ROIs @RoiNames {list(a0(rg, 'RoiNames'))}")

    def cube_sum(a, b):
        return cube[:, :, a:b].sum(axis=2, dtype=np.int64)

    res = []
    for key in rg:
        if not key.endswith(".dat"):
            continue
        ds = rg[key]
        res.append(window_check(cube_sum, ds, int(a0(ds, "RoiStartChan")), int(a0(ds, "RoiEndChan")), key[:-4]))
    # map image
    mi = g["MAPIMAGE"][()]
    mp = rec(g["MAPIMAGEIPR"])
    fov = field_g["FOVIMAGE"].shape
    print(f"    MAPIMAGE {mi.shape} {mi.dtype} min {mi.min()} max {mi.max()} n255 {(mi == 255).sum()}; "
          f"FOVIMAGE {fov}; ratio {fov[1] / mi.shape[1]:.4f} x {fov[0] / mi.shape[0]:.4f}")
    fp = rec(field_g["FOVIPR"])
    print(f"    MAPIMAGEIPR um/px {float(mp['MicronsPerPixelX']):.6f} x {float(mp['MicronsPerPixelY']):.6f}; "
          f"FOVIPR um/px {float(fp['MicronsPerPixelX']):.6f} x {float(fp['MicronsPerPixelY']):.6f}; "
          f"field um {float(fp['MicronsPerPixelX']) * fov[1]:.4f} x {float(fp['MicronsPerPixelY']) * fov[0]:.4f}; "
          f"map um {float(mp['MicronsPerPixelX']) * mi.shape[1]:.4f} x {float(mp['MicronsPerPixelY']) * mi.shape[0]:.4f}")
    # phases
    if "PHASES" in g:
        pg = g["PHASES"]
        pod = g["PHASEOVERLAYDAT"][()]
        cnt = Counter(int(v) for v in np.unique(pod))
        vals, nums = np.unique(pod, return_counts=True)
        print(f"    PHASES @PhaseNames {list(a0(pg, 'PhaseNames'))}")
        print(f"    PHASEOVERLAYDAT values: {[(argb(v), int(c)) for v, c in zip(vals, nums)]}")
        for key in pg:
            if key.endswith(".Ratios"):
                ds = pg[key]
                spc_p = rec(pg[key[:-7] + ".spc"])
                print(f"      {key}: @Color {argb(int(a0(ds, 'Color')))} @NumberOfPoints {a0(ds, 'NumberOfPoints')} "
                      f"spc total {int(np.sum(spc_p['SpectrumCounts']))} LiveTime {float(spc_p['LiveTime'])}")
        poi = g["PHASEOVERLAYIMG"][()]
        print(f"    PHASEOVERLAYIMG distinct values {len(np.unique(poi))} (first {[argb(v) for v in np.unique(poi)[:4]]})")
    del cube


def survey_line(g, field_g):
    print(f"\n  LINE {g.name}")
    for k in ("SamplingRegionType", "IsScanSuccessful", "ScanEndTime", "TimeStamp", "Description"):
        print(f"    @{k} = {a0(g, k)}")
    lsd = g["LSD"]
    data = lsd[()]
    print(f"    LSD shape {lsd.shape} dtype {lsd.dtype} -> {data.shape} {data.dtype} max {data.max()} total {int(data.sum())}")
    spectra = data.reshape(-1, data.shape[-1]).astype(np.int64)
    spc = rec(g["SPC"])
    counts = np.asarray(spc["SpectrumCounts"], dtype=np.int64)
    n = spectra.shape[1]
    s = spectra.sum(axis=0)
    diff = s - counts[:n]
    print(f"    sum(LSD) vs SPC[:{n}]: max |diff| {int(np.abs(diff).max())} total diff {int(diff.sum())} "
          f"at channels {np.flatnonzero(diff)[:12].tolist()}; SPC beyond {n}: {counts[n:].sum()}")
    print(f"    SPC LiveTime {float(spc['LiveTime'])} PresetValue {float(spc['PresetValue'])} CountRate {float(spc['CountRate'])}")
    reg = rec(g["REGION"])
    print(f"    REGION {reg}")
    csv = g["CSV"]
    c = csv[()]
    labels = [str(x).strip() for x in a0(csv, "ElementLabels")]
    print(f"    CSV attrs FieldSize {a0(csv, 'FieldSize')} DwellTime {a0(csv, 'DwellTime')} Points {a0(csv, 'Points')}")
    print(f"    CSV Distance first/last {c['Distance'][:3].tolist()} ... {c['Distance'][-2:].tolist()}; "
          f"steps {np.unique(np.round(np.diff(c['Distance']), 4)).tolist()}")
    fw, fh = (float(x) for x in str(a0(csv, "FieldSize")).split("x"))
    dx = (reg["X2"] - reg["X1"]) * fw
    dy = (reg["Y2"] - reg["Y1"]) * fh
    print(f"    REGION as fractions of {fw} x {fh} um: dx {dx:.4f} dy {dy:.4f} length {np.hypot(dx, dy):.4f} um "
          f"(CSV last distance {float(c['Distance'][-1]):.4f}); (NPoints-1)*Step = {(reg['NPoints'] - 1) * reg['Step']:.4f}")
    rg = g["ROIs"]

    def line_sum(a, b):
        return spectra[:, a:b].sum(axis=1)

    for key in rg:
        ds = rg[key]
        window_check(line_sum, ds, int(a0(ds, "RoiStartChannel")), int(a0(ds, "RoiEndChannel")), key)
    ec = c["ElementCounts"]
    for i, lab in enumerate(labels):
        key = lab if lab in rg else None
        if key is None:
            alt = lab.replace(" ", "")
            key = next((k for k in rg if k.replace(" ", "") == alt), None)
        if key is not None:
            same = np.array_equal(ec[:, i], rg[key][()])
            print(f"      CSV ElementCounts[:, {i}] ({lab}) == ROIs/{key}: {same}")
        else:
            print(f"      CSV ElementCounts[:, {i}] ({lab}): no ROI dataset; nonzero {np.count_nonzero(ec[:, i])}")
    print(f"    CSV ElementCounts columns beyond labels nonzero: {np.count_nonzero(ec[:, len(labels):])}")
    li = g["LINEIMAGE"][()]
    fi = field_g["FOVIMAGE"][()]
    print(f"    LINEIMAGE {li.shape} vs FOVIMAGE {fi.shape}: identical {np.array_equal(li, fi)}; "
          f"pixels differing {int((li != fi).sum())}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("path", type=Path)
    ap.add_argument("--maps", type=int, default=None)
    args = ap.parse_args()
    path = args.path.resolve()
    print(f"input: {path}")
    with h5py.File(path, "r") as f:
        analyses = []

        def visit(name, obj):
            if isinstance(obj, h5py.Group) and a0(obj, "GroupType") == 3:
                analyses.append(obj)

        f.visititems(visit)
        print("\nSamplingRegionType by analysis name:")
        by = Counter()
        for g in analyses:
            kind = " ".join(w for w in a0(g, "Name").split() if not w.isdigit())
            by[(kind, int(a0(g, "SamplingRegionType")), a0(g, "Description"))] += 1
        for (kind, t, d), n in sorted(by.items()):
            print(f"  {kind:<16} SamplingRegionType {t}  Description {d!r}  x{n}")
        print("\nREGION records (spots, selected areas, full areas):")
        for g in analyses:
            if "REGION" in g and "LSD" not in g:
                r = rec(g["REGION"])
                print(f"  {g.name}: {r}")
        nmap = 0
        for g in analyses:
            field_g = g.parent
            if "SPD" in g:
                if args.maps is not None and nmap >= args.maps:
                    continue
                survey_map(g, g.name, field_g)
                nmap += 1
            elif "LSD" in g:
                survey_line(g, field_g)
    return 0


if __name__ == "__main__":
    sys.exit(main())
