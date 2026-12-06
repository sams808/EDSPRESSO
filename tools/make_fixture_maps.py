"""Build tests/data/synthetic_maps.edaxh5 from a real file with maps and line scans.

Keeps the real layout, dtypes, compound records and attributes of one field with a Live Map and one with a LineScan,
but replaces every measured array with synthetic values (seeded Poisson counts) and shrinks the map to 16 x 20
pixels so the fixture stays small. Derived datasets are recomputed from the synthetic cube so the file is
self-consistent exactly like a real one (FORMAT.md 8-9): ROI maps = inclusive window sums, CPS = per-pixel totals,
SPC.SpectrumCounts = cube sum, LSD sum = SPC, CSV.ElementCounts = ROI profiles, phase spectra = sums of their
pixels. Compound records keep their layout and acquisition settings, but no measured or identifying value leaves the
real file: quant results (weight fractions, net intensities, errors, uncertainties; the stored sum convention, 1 or
100, is kept), phase ratios, project / specimen / user names and record ids are replaced by synthetic values
(`scrub`). The real file is opened read-only.

Usage:
    py -3.11 tools/make_fixture_maps.py REAL.edaxh5 [OUT] [--map "Area 4/Live Map 2"] [--line "Area 5/LineScan 1"]
"""

from __future__ import annotations

import argparse
from pathlib import Path

import h5py
import numpy as np

ROWS, COLS = 16, 20
RNG = np.random.default_rng(20261206)


def copy_attrs(src, dst):
    for k, v in src.attrs.items():
        dst.attrs[k] = v


def set_attr(obj, key, value):
    old = obj.attrs[key]
    obj.attrs[key] = np.asarray([value], dtype=np.asarray(old).dtype)


# Measured values inside compound records: replaced by `scrub` wherever they occur
QUANT_FIELDS = ("WeightFraction", "WeightFractions", "NetIntensities", "IntensityErrors", "Uncertainities")
SYNTH_IDS = iter(f"00000000-0000-4000-8000-{i:012d}" for i in range(1, 10000))


def scrub(rec):
    """Synthetic quant values in a record (in place): fractions with the stored sum convention kept, positive
    intensities, small relative errors. Only the entries the record actually uses (non-zero) are filled."""
    names = rec.dtype.names or ()
    for f in QUANT_FIELDS:
        if f not in names:
            continue
        v = rec[f][0]
        used = np.flatnonzero(v)
        if used.size == 0:
            continue
        if f.startswith("WeightFraction"):
            total = 100.0 if float(v.sum()) > 2.0 else 1.0  # percent or fraction, as stored (FORMAT.md 5)
            w = RNG.uniform(1.0, 10.0, used.size)
            v[used] = total * w / w.sum()
        elif f == "NetIntensities":
            v[used] = RNG.uniform(50.0, 5000.0, used.size)
        else:
            v[used] = RNG.uniform(0.005, 0.2, used.size)
        rec[f][0] = v
    return rec


def write_record(dst_group, name, src_ds, **changes):
    rec = src_ds[()].copy()
    for k, v in changes.items():
        rec[k][0] = v
    scrub(rec)
    ds = dst_group.create_dataset(name, data=rec)
    copy_attrs(src_ds, ds)
    return ds


def anonymise(group, name):
    """Synthetic name, user and ids on a project / specimen / field group."""
    a = group.attrs
    a["Name"] = np.array([name], dtype=object)
    for k in ("Id", "LastActiveSpecimenId"):
        if k in a:
            a[k] = np.array([next(SYNTH_IDS)], dtype=object)
    if "UserFirstName" in a:
        a["UserFirstName"] = np.array(["Test"], dtype=object)
        a["UserLastName"] = np.array(["Fixture"], dtype=object)


def synthetic_spectrum(n_channels, peaks, scale):
    """Expected counts per channel: a falling background plus Gaussian peaks (channel, width, height)."""
    ch = np.arange(n_channels)
    mu = scale * (0.3 + 2.0 * np.exp(-ch / 300.0)) * (ch > 10)
    for c, w, h in peaks:
        mu = mu + scale * h * np.exp(-0.5 * ((ch - c) / w) ** 2)
    return mu


def build_field(src_field, dst_spec, name):
    g = dst_spec.create_group(name)
    copy_attrs(src_field, g)
    img = src_field["FOVIMAGE"]
    yy, xx = np.mgrid[0:img.shape[0], 0:img.shape[1]]
    synth = ((xx * 200 // img.shape[1]) + (yy * 50 // img.shape[0]) + 3).astype(np.uint8)
    ds = g.create_dataset("FOVIMAGE", data=synth, chunks=img.chunks, compression="gzip")
    copy_attrs(img, ds)
    for k in ("FOVIMAGECOLLECTIONPARAMS", "FOVIPR", "HOSTPARAMS"):
        write_record(g, k, src_field[k])
    return g


def build_map(src, dst_field):
    name = src.name.rsplit("/", 1)[-1]
    g = dst_field.create_group(name)
    copy_attrs(src, g)
    spd = src["SPD"]
    n_ch = spd.dtype.shape[0]
    peaks = []
    for key in src["ROIs"]:
        if key.endswith(".dat"):
            a = src["ROIs"][key].attrs
            s, e = int(a["RoiStartChan"][0]), int(a["RoiEndChan"][0])
            peaks.append(((s + e) / 2, max(1.0, (e - s) / 4), RNG.uniform(1, 6)))
    yy, xx = np.mgrid[0:ROWS, 0:COLS]
    blob = ((yy - 8) ** 2 + (xx - 12) ** 2 < 25)
    mu = synthetic_spectrum(n_ch, peaks, 0.02)
    cube = RNG.poisson(mu[None, None, :] * (1 + 0.5 * blob[:, :, None]), size=(ROWS, COLS, n_ch))
    cube = np.minimum(cube, 255).astype(np.uint8)
    ds = g.create_dataset("SPD", shape=(ROWS, COLS), dtype=spd.dtype, chunks=(ROWS, COLS), compression="gzip")
    ds[...] = cube
    copy_attrs(spd, ds)
    for key, val in (("NumberOfLines", ROWS), ("NumberOfPoints", COLS), ("NumberOfSpectra", ROWS * COLS)):
        set_attr(ds, key, val)
    above = RNG.poisson(0.01, size=(ROWS, COLS)).astype(np.int64)  # counts above the cube, as in real maps
    total = cube.sum(axis=2, dtype=np.int64) + above
    cps = g.create_dataset("CPS", data=total.astype(np.float64))
    copy_attrs(src["CPS"], cps)
    spc_counts = np.zeros(src["SPC"].dtype["SpectrumCounts"].shape, dtype=np.int32)
    spc_counts[:n_ch] = cube.sum(axis=(0, 1), dtype=np.int64)
    spc_counts[n_ch] = int(above.sum())
    dwell = float(spd.attrs["PresetDwell"][0])
    frames = int(spd.attrs["NumberOfFrames"][0])
    write_record(g, "SPC", src["SPC"], SpectrumCounts=spc_counts, LiveTime=np.float32(ROWS * COLS * dwell * 1e-6 * frames))
    for k in ("SPCXML", "HOSTPARAMS", "MAPIMAGECOLLECTIONPARAMS", "MAPIMAGEIPR", "ELEMENTOVRLAYIMGCOLLECTIONPARAMS",
              "PHASEOVERLAYIPR", "PHASEOVRLAYIMGCOLLECTIONPARAMS"):
        if k in src:
            write_record(g, k, src[k])
    mi = g.create_dataset("MAPIMAGE", data=(60 + 120 * blob).astype(np.uint8))
    copy_attrs(src["MAPIMAGE"], mi)
    rg = g.create_group("ROIs")
    copy_attrs(src["ROIs"], rg)
    for key in src["ROIs"]:
        s_ds = src["ROIs"][key]
        if key.endswith(".dat"):
            s, e = int(s_ds.attrs["RoiStartChan"][0]), int(s_ds.attrs["RoiEndChan"][0])
            d = rg.create_dataset(key, data=cube[:, :, s:e + 1].sum(axis=2, dtype=np.int64).astype(np.int32))
            copy_attrs(s_ds, d)
            for kk, vv in (("NumberOfLines", ROWS), ("NumberOfPoints", COLS)):
                set_attr(d, kk, vv)
        else:
            write_record(rg, key, s_ds)
    # phases: two listed phases + unallocated; the overlay uses their colours (white = unallocated)
    pg = g.create_group("PHASES")
    copy_attrs(src["PHASES"], pg)
    names = [str(n) for n in src["PHASES"].attrs["PhaseNames"]]
    colors = {n: int(src["PHASES"][f"{n}.Ratios"].attrs["Color"][0]) for n in names}
    listed = [n for n in names if n != "Unallocated"]
    overlay = np.full((ROWS, COLS), -1, dtype=np.int32)  # 0xFFFFFFFF
    overlay[blob] = colors[listed[0]]
    if len(listed) > 1:
        overlay[(~blob) & (xx < 6)] = colors[listed[1]]
    for n in names:
        sel = (overlay == colors[n]) if n != "Unallocated" else (overlay == -1)
        for suffix in (".Ratios", ".xml"):
            s_ds = src["PHASES"][n + suffix]
            data = s_ds[()]
            if suffix == ".Ratios" and data.dtype.names and "Percantage" in data.dtype.names:
                data = data.copy()
                total = float(data["Percantage"].sum())  # the stored scale (fractions in the verified file)
                w = RNG.uniform(1.0, 10.0, data.shape[0])
                data["Percantage"] = total * w / w.sum()
            elif data.dtype.names:
                data = scrub(data.copy())  # phase quant records (.xml) carry the same fields as SPCXML
            d = pg.create_dataset(n + suffix, data=data)
            copy_attrs(s_ds, d)
        p_counts = np.zeros(src["SPC"].dtype["SpectrumCounts"].shape, dtype=np.int32)
        p_counts[:n_ch] = cube[sel].sum(axis=0, dtype=np.int64)  # synthetic phase sum spectrum
        write_record(pg, n + ".spc", src["PHASES"][n + ".spc"], SpectrumCounts=p_counts)
        set_attr(pg[n + ".Ratios"], "NumberOfPoints", int(sel.sum()))
    pod = g.create_dataset("PHASEOVERLAYDAT", data=overlay)
    copy_attrs(src["PHASEOVERLAYDAT"], pod)
    for kk, vv in (("NumberOfLines", ROWS), ("NumberOfPoints", COLS)):
        set_attr(pod, kk, vv)
    poi = g.create_dataset("PHASEOVERLAYIMG", data=overlay)
    copy_attrs(src["PHASEOVERLAYIMG"], poi)


def build_line(src, dst_field):
    name = src.name.rsplit("/", 1)[-1]
    g = dst_field.create_group(name)
    copy_attrs(src, g)
    lsd = src["LSD"]
    n_pts, n_ch = lsd.shape[1], lsd.dtype.shape[0]
    peaks = [((int(src["ROIs"][k].attrs["RoiStartChannel"][0]) + int(src["ROIs"][k].attrs["RoiEndChannel"][0])) / 2,
              2.0, RNG.uniform(5, 40)) for k in src["ROIs"]]
    mu = synthetic_spectrum(n_ch, peaks, 1.0)
    step = (np.arange(n_pts) > n_pts // 3) & (np.arange(n_pts) < 2 * n_pts // 3)
    spectra = RNG.poisson(mu[None, :] * (1 + 0.8 * step[:, None]), size=(n_pts, n_ch)).astype(np.int32)
    ds = g.create_dataset("LSD", shape=(1, n_pts), dtype=lsd.dtype, compression="gzip")
    ds[0] = spectra
    copy_attrs(lsd, ds)
    spc_counts = np.zeros(src["SPC"].dtype["SpectrumCounts"].shape, dtype=np.int32)
    spc_counts[:n_ch] = spectra.sum(axis=0)
    write_record(g, "SPC", src["SPC"], SpectrumCounts=spc_counts)
    for k in ("SPCXML", "HOSTPARAMS", "REGION", "IPR", "LINEMAPIMAGECOLLECTIONPARAMS"):
        write_record(g, k, src[k])
    li = g.create_dataset("LINEIMAGE", data=dst_field["FOVIMAGE"][()], compression="gzip")
    copy_attrs(src["LINEIMAGE"], li)
    rg = g.create_group("ROIs")
    copy_attrs(src["ROIs"], rg)
    profiles = {}
    for key in src["ROIs"]:
        s_ds = src["ROIs"][key]
        s, e = int(s_ds.attrs["RoiStartChannel"][0]), int(s_ds.attrs["RoiEndChannel"][0])
        profiles[key] = spectra[:, s:e + 1].sum(axis=1).astype(np.int32)
        d = rg.create_dataset(key, data=profiles[key])
        copy_attrs(s_ds, d)
    csv_src = src["CSV"]
    rec = csv_src[()].copy()
    labels = [str(x).strip() for x in csv_src.attrs["ElementLabels"]]
    for i, lab in enumerate(labels):
        rec["ElementCounts"][:, i] = profiles.get(lab, RNG.poisson(5, size=n_pts))
    d = g.create_dataset("CSV", data=rec)
    copy_attrs(csv_src, d)


def compact(src_path: Path, dst_path: Path) -> None:
    """Copy every object into a fresh file. HDF5 never reclaims the space of an overwritten attribute: the real names
    and ids replaced by `anonymise` would otherwise stay in the file's free space as raw bytes."""
    with h5py.File(src_path, "r") as src, h5py.File(dst_path, "w") as dst:
        for k, v in src.attrs.items():
            dst.attrs[k] = v
        for k in src:
            src.copy(src[k], dst, name=k)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("real", type=Path)
    ap.add_argument("out", type=Path, nargs="?", default=Path(__file__).resolve().parents[1] / "tests" / "data" /
                    "synthetic_maps.edaxh5")
    ap.add_argument("--map", default="Area 4/Live Map 2")
    ap.add_argument("--line", default="Area 5/LineScan 1")
    args = ap.parse_args()
    draft = args.out.with_name(args.out.stem + ".draft.edaxh5")
    with h5py.File(args.real.resolve(), "r") as rf, h5py.File(draft, "w") as wf:
        proj_src = next(v for v in rf.values() if isinstance(v, h5py.Group))
        spec_src = next(v for v in proj_src.values() if isinstance(v, h5py.Group))
        proj = wf.create_group("SynthMaps")
        copy_attrs(proj_src, proj)
        anonymise(proj, "SynthMaps")
        spec = proj.create_group("spec")
        copy_attrs(spec_src, spec)
        anonymise(spec, "spec")
        for which, builder in ((args.map, build_map), (args.line, build_line)):
            fname, aname = which.split("/")
            fld = spec[fname] if fname in spec else build_field(spec_src[fname], spec, fname)
            builder(spec_src[fname][aname], fld)
            anonymise(fld, fname)
            fld[aname].attrs["Id"] = np.array([next(SYNTH_IDS)], dtype=object)
    compact(draft, args.out)
    draft.unlink()
    print(f"wrote {args.out} ({args.out.stat().st_size} bytes) from {args.real.resolve()} (opened read-only)")


if __name__ == "__main__":
    main()
