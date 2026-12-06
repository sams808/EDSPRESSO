"""Build tests/data/synthetic.edaxh5: the real file's HDF5 layout and compound dtypes, synthetic content.

The compound dtypes (field names, order, offsets) are copied byte-for-byte from a real APEX file so the
reader is exercised on the true layout, including both SPCXML field orders. Every measured value
(spectrum counts, image pixels, quant results, identified elements, names, ids) is replaced by
synthetic values, so no measurement data leaves the instrument file.

The two source fields are found by layout, not by name: one whose SPCXML has the common field order and one with
the alternative order (FORMAT.md 6). The result is copied object by object into a fresh file and its raw bytes
are checked for every name of the source file (HDF5 keeps overwritten attribute bytes otherwise).

Usage: py tools/make_fixture.py REAL.edaxh5 [OUT.edaxh5]
"""

from __future__ import annotations

import shutil
import sys
from pathlib import Path

import h5py
import numpy as np

REPO = Path(__file__).resolve().parents[1]

# Synthetic composition (not a measurement): Z, shell code, wt fraction, peak-ID line code, peak energy keV.
# Peak energies are placeholders used only to place synthetic Gaussians; they are not used as reference data.
SYNTH = [(8, 1, 0.48, 100, 0.525), (11, 1, 0.12, 100, 1.041), (14, 1, 0.35, 100, 1.740), (34, 2, 0.05, 200, 1.379)]
TICKS0 = 639290362835242015  # 2026-10-31 09:38:03.524 (.NET ticks)


def synth_spectrum(n: int, ev: float, seed: int) -> np.ndarray:
    e = np.arange(n) * ev / 1000
    rng = np.random.default_rng(seed)
    bg = 400 * np.exp(-e / 3.0) * (e > 0.1) * (e < 15)
    peaks = sum(a * np.exp(-0.5 * ((e - pe) / 0.045) ** 2) for (_, _, _, _, pe), a in zip(SYNTH, (9e4, 3e4, 8e4, 6e3)))
    return rng.poisson(bg + peaks).astype(np.int32)


def synth_image(shape, seed: int) -> np.ndarray:
    yy, xx = np.mgrid[0:shape[0], 0:shape[1]]
    img = 100 + 80 * np.sin(xx / (60.0 + 10 * seed)) * np.cos(yy / 45.0)
    return np.clip(img, 0, 255).astype(np.uint8)


def copy_attrs(src, dst, overrides: dict) -> None:
    for k in src.attrs.keys():
        dst.attrs[k] = src.attrs[k]
    for k, v in overrides.items():
        dst.attrs[k] = v


def record_like(ds: h5py.Dataset) -> np.ndarray:
    """Copy of a real record (same dtype/layout) to be overwritten field by field."""
    return ds[()].copy()


def fill_spc(rec, counts, seed_lt):
    r = rec[0]
    r["SpectrumCounts"] = counts
    r["LiveTime"] = np.float32(90.0 + seed_lt)
    r["CountRate"] = np.float32(counts.sum() / (90.0 + seed_lt) / 1000)
    r["MaxPeak"] = counts.max()
    r["MaxPeakChannelNumber"] = int(counts.argmax())
    r["CollectDateTime"] = TICKS0 + int(60e7) * (1 + seed_lt)
    for f in ("ZAtoms", "ZShells", "AtomicNumberOfPeakIds", "LineNumberOfPeakIds", "EnergyOfPeakIds", "WeightFraction"):
        r[f] = 0
    n = len(SYNTH)
    r["NumberofZElements"] = n
    r["NumOfPeakIdElements"] = n
    r["ZAtoms"][:n] = [s[0] for s in SYNTH]
    r["ZShells"][:n] = [s[1] for s in SYNTH]
    r["WeightFraction"][:n] = [s[2] for s in SYNTH]
    order = np.argsort([s[4] for s in SYNTH])
    r["AtomicNumberOfPeakIds"][:n] = [SYNTH[i][0] for i in order]
    r["LineNumberOfPeakIds"][:n] = [SYNTH[i][3] for i in order]
    r["EnergyOfPeakIds"][:n] = [SYNTH[i][4] for i in order]
    rec[0] = r


def fill_xml(rec):
    r = rec[0]
    n = len(SYNTH)
    for f in ("Atoms", "Shells", "NetIntensities", "IntensityErrors", "WeightFractions", "Uncertainities"):
        r[f] = 0
    r["NumberofPeakStrips"] = n
    r["Atoms"][:n] = [s[0] for s in SYNTH]
    r["Shells"][:n] = [s[1] for s in SYNTH]
    r["WeightFractions"][:n] = [s[2] for s in SYNTH]
    r["NetIntensities"][:n] = [9000.0, 3000.0, 8000.0, 500.0]
    r["IntensityErrors"][:n] = [0.001, 0.002, 0.001, 0.01]
    r["Uncertainities"][:n] = [0.09, 0.07, 0.03, 0.08]
    rec[0] = r


def _pick_fields(spec) -> tuple[str, str]:
    """(a field with the common SPCXML order, a field with the alternative order)."""
    common = alt = None
    for name, g in spec.items():
        if not isinstance(g, h5py.Group) or "Full Area 1" not in g or "SPCXML" not in g["Full Area 1"]:
            continue
        first = g["Full Area 1"]["SPCXML"].dtype.names[0]
        if first == "SpectrumLabel" and common is None:
            common = name
        elif first != "SpectrumLabel" and alt is None:
            alt = name
    if common is None or alt is None:
        raise SystemExit("the source file needs one field of each SPCXML field order (FORMAT.md 6)")
    return common, alt


def _source_names(src) -> set[bytes]:
    names = set()
    src.visit(lambda n: names.update(part.encode() for part in n.split("/") if len(part) > 3))
    return names - {b"Full Area 1", b"FOVIMAGE", b"FOVIPR", b"HOSTPARAMS", b"REGION", b"SPCXML",
                    b"FOVIMAGECOLLECTIONPARAMS"}


def fresh_copy(path: Path, forbidden: set[bytes]) -> None:
    """Rewrite the file object by object (no stale bytes) and fail if any forbidden name is still in its bytes."""
    tmp = path.with_suffix(".fresh.h5")
    with h5py.File(path, "r") as a, h5py.File(tmp, "w") as b:
        for k, v in a.attrs.items():
            b.attrs[k] = v
        for k in a:
            a.copy(a[k], b, name=k)
    raw = tmp.read_bytes()
    left = sorted(n.decode("latin-1") for n in forbidden if n in raw)
    if left:
        tmp.unlink()
        raise SystemExit(f"names of the source file still in the fixture bytes: {left}")
    shutil.move(tmp, path)


def main(real: Path, out: Path) -> int:
    real = real.resolve()
    print(f"input: {real}")
    with h5py.File(real, "r") as src, h5py.File(out, "w") as dst:
        forbidden = _source_names(src)
        sp = src[next(iter(src))]
        p = dst.create_group("Synth")
        copy_attrs(sp, p, {"Name": np.array(["Synth"], dtype=object), "UserFirstName": np.array(["Test"], dtype=object),
                           "UserLastName": np.array(["Fixture"], dtype=object), "TimeStamp": np.array([TICKS0], dtype=np.int64)})
        ss = sp[next(k for k in sp if isinstance(sp[k], h5py.Group))]
        s = p.create_group("spec")
        copy_attrs(ss, s, {"Name": np.array(["spec"], dtype=object)})
        # FieldA uses the common SPCXML order, FieldB the alternative order
        common, alt = _pick_fields(ss)
        for i, (fname, real_field) in enumerate([("FieldA", common), ("FieldB", alt)]):
            rf = ss[real_field]
            g = s.create_group(fname)
            copy_attrs(rf, g, {"Name": np.array([fname], dtype=object),
                               "TimeStamp": np.array([TICKS0 + int(30e7) * (i + 1)], dtype=np.int64)})
            img = synth_image(rf["FOVIMAGE"].shape, seed=i)
            d = g.create_dataset("FOVIMAGE", data=img, chunks=img.shape, compression="gzip", compression_opts=9)
            copy_attrs(rf["FOVIMAGE"], d, {})
            for name in ("FOVIMAGECOLLECTIONPARAMS", "FOVIPR", "HOSTPARAMS"):
                g.create_dataset(name, data=record_like(rf[name]))
            ra = rf["Full Area 1"]
            a = g.create_group("Full Area 1")
            copy_attrs(ra, a, {"ScanEndTime": np.array([TICKS0 + int(60e7) * (i + 1) + int(1250e6)], dtype=np.int64)})
            for name in ("HOSTPARAMS", "REGION"):
                a.create_dataset(name, data=record_like(ra[name]))
            spc = record_like(ra["SPC"])
            fill_spc(spc, synth_spectrum(4096, 10.0, seed=i), i)
            a.create_dataset("SPC", data=spc)
            copy_attrs(ra["SPC"], a["SPC"], {})
            xml = record_like(ra["SPCXML"])
            fill_xml(xml)
            a.create_dataset("SPCXML", data=xml)
        # an object the reader does not know, to exercise the raw escape hatch
        unk = s["FieldA"].create_dataset("UNKNOWN_THING", data=np.arange(5, dtype=np.int16))
        unk.attrs["Note"] = np.array(["synthetic unknown dataset"], dtype=object)
    fresh_copy(out, forbidden)
    print(f"wrote {out} ({out.stat().st_size} bytes); raw bytes checked for {len(forbidden)} source names")
    return 0


if __name__ == "__main__":
    real = Path(sys.argv[1])
    out = Path(sys.argv[2]) if len(sys.argv) > 2 else REPO / "tests" / "data" / "synthetic.edaxh5"
    out.parent.mkdir(parents=True, exist_ok=True)
    sys.exit(main(real, out))
