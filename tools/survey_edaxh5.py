"""Cross-group survey of an .edaxh5 file: tests the format hypotheses in docs/FORMAT.md.

Read-only. Prints, per field/analysis, the key metadata values side by side, the
compound dtype field order per group (to check whether it varies), decoded .NET
timestamps, and the raw bytes behind the string fields that read back as one
character.

Usage:
    py -3.11 tools/survey_edaxh5.py PATH.edaxh5
"""

from __future__ import annotations

import sys
from collections import defaultdict
from datetime import datetime, timedelta
from pathlib import Path

import h5py
import numpy as np

NET_EPOCH = datetime(1, 1, 1)


def ticks_to_dt(ticks: int) -> datetime:
    # .NET DateTime.Ticks: 100 ns intervals since 0001-01-01 00:00 (Kind not stored here)
    return NET_EPOCH + timedelta(microseconds=int(ticks) // 10)


def attr(obj, key):
    v = obj.attrs.get(key)
    if isinstance(v, np.ndarray) and v.size == 1:
        v = v[0]
    return v


def rec(ds):
    data = ds[()]
    return data[0] if ds.shape == (1,) else data


def raw_field_bytes(ds, name) -> bytes:
    """Bytes of one compound field exactly as stored (no numpy null-stripping)."""
    data = ds[()]
    raw = data.view(np.uint8).reshape(-1)[: ds.dtype.itemsize]
    off = ds.dtype.fields[name][1]
    size = ds.dtype.fields[name][0].itemsize
    return bytes(raw[off: off + size])


def main(path: Path) -> int:
    path = path.resolve()
    print(f"input: {path}")
    orders = defaultdict(set)  # dataset name -> set of field-order tuples
    rows = []
    with h5py.File(path, "r") as f:
        def visit(name, obj):
            if isinstance(obj, h5py.Dataset) and obj.dtype.names:
                orders[name.split("/")[-1]].add(obj.dtype.names)
        f.visititems(visit)

        for pname, proj in f.items():
            print(f"project {pname!r} GroupType={attr(proj, 'GroupType')} TimeStamp={ticks_to_dt(attr(proj, 'TimeStamp'))}")
            for sname, spec in proj.items():
                if not isinstance(spec, h5py.Group):
                    continue
                print(f"  specimen {sname!r} GroupType={attr(spec, 'GroupType')} Thickness={attr(spec, 'Thickness')} QuantMethod={attr(spec, 'QuantMethod')}")
                for fname, field in spec.items():
                    if not isinstance(field, h5py.Group):
                        print(f"    (non-group child {fname})")
                        continue
                    fc = rec(field["FOVIMAGECOLLECTIONPARAMS"])
                    ipr = rec(field["FOVIPR"])
                    fh = rec(field["HOSTPARAMS"])
                    print(f"    field {fname!r} GT={attr(field, 'GroupType')} ts={ticks_to_dt(attr(field, 'TimeStamp'))} "
                          f"children={list(field.keys())}")
                    print(f"      FOV {field['FOVIMAGE'].shape} {field['FOVIMAGE'].dtype} det={fc['DetectorLabel']} "
                          f"mmW×H={fc['mmFieldWidth']:.6f}×{fc['mmFieldHeight']:.6f} scanExt={fc['ScanExtentX']:.3f}×{fc['ScanExtentY']:.3f} "
                          f"frames={fc['Frames']} reads={fc['Reads']}")
                    umx, umy = float(ipr['MicronsPerPixelX']), float(ipr['MicronsPerPixelY'])
                    print(f"      IPR um/px={umx:.6f}/{umy:.6f} (mmW*1000/1024={fc['mmFieldWidth']*1000/fc['ResolutionX']:.6f}, "
                          f"mmH*1000/800={fc['mmFieldHeight']*1000/fc['ResolutionY']:.6f}) KVolt={ipr['KVolt']} WD={ipr['WorkingDistance']} "
                          f"TakeOff={ipr['TakeOff']} Mag={ipr['Magnification']} TiltCorr={ipr['TiltCorrected']}")
                    print(f"      field HOST stage=({fh['StageXPosition']}, {fh['StageYPosition']}, {fh['StageZPosition']}) rot={fh['Rotation']} "
                          f"tilt={fh['Tilt']} mag={fh['Magnification']} kV={fh['KV']} WD={fh['WD']} spot={fh['SpotSize']} I={fh['BeamCurrent']}")
                    for aname, an in field.items():
                        if not isinstance(an, h5py.Group):
                            continue
                        spc_ds = an["SPC"]
                        spc = rec(spc_ds)
                        xml = rec(an["SPCXML"])
                        reg = rec(an["REGION"]) if "REGION" in an else {}
                        ah = rec(an["HOSTPARAMS"])
                        n = int(spc['NumberofZElements'])
                        za = spc['ZAtoms'][:n].tolist()
                        zs = spc['ZShells'][:n].tolist()
                        nx = int(xml['NumberofPeakStrips'])
                        print(f"      analysis {aname!r} GT={attr(an, 'GroupType')} SRT={attr(an, 'SamplingRegionType')} "
                              f"ok={attr(an, 'IsScanSuccessful')} end={ticks_to_dt(attr(an, 'ScanEndTime'))} "
                              f"collect={ticks_to_dt(spc['CollectDateTime'])} children={list(an.keys())}")
                        # REGION fields differ by analysis kind (FORMAT.md 7): print them by name
                        reg_txt = (", ".join(f"{k}={reg[k]}" for k in reg.dtype.names)
                                   if len(reg) and reg.dtype.names else "absent")
                        print(f"        REGION({reg_txt}) "
                              f"analysis HOST stage=({ah['StageXPosition']}, {ah['StageYPosition']}) mag={ah['Magnification']} kV={ah['KV']} WD={ah['WD']}")
                        counts = spc['SpectrumCounts']
                        npts = int(spc['NumberOfPoints'])
                        print(f"        SPC npts={npts} evPch={spc['evPch']} evPerChannel={spc['evPerChannel']} eVOffset={spc['eVOffset']} "
                              f"E={spc['StartEnergy']}..{spc['EndEnergy']} LT={spc['LiveTime']} preset={spc['PresetValue']} "
                              f"CR={spc['CountRate']} DT={spc['DeadTime']} kV={spc['KV']} WD={spc['WorkingDistance']} "
                              f"TOA={spc['TakeOffAngle']} elev={spc['ElevationAngle']}/{spc['ElevationAngleActual']} "
                              f"res={spc['DetectorResoultion']} detType={spc['DetectorType']}")
                        print(f"        counts sum={int(counts.sum())} max={int(counts.max())}@ch{int(counts.argmax())} "
                              f"MaxPeak={spc['MaxPeak']}@ch{spc['MaxPeakChannelNumber']} neg={int((counts < 0).sum())} "
                              f"sum/LT={counts.sum()/spc['LiveTime']:.1f} cps  last nonzero ch={int(np.nonzero(counts)[0].max())}")
                        print(f"        ZAtoms={za} ZShells={zs}")
                        print(f"        PeakIds Z={spc['AtomicNumberOfPeakIds'][:int(spc['NumOfPeakIdElements'])].tolist()} "
                              f"line={spc['LineNumberOfPeakIds'][:int(spc['NumOfPeakIdElements'])].tolist()} "
                              f"E={np.round(spc['EnergyOfPeakIds'][:int(spc['NumOfPeakIdElements'])], 3).tolist()}")
                        print(f"        SPC.WeightFraction={np.round(spc['WeightFraction'][:n], 5).tolist()} sum={spc['WeightFraction'][:n].sum():.6f}")
                        print(f"        XML Atoms={xml['Atoms'][:nx].tolist()} Shells={xml['Shells'][:nx].tolist()} QM={xml['QuantMethod']}")
                        print(f"        XML WF={np.round(xml['WeightFractions'][:nx], 5).tolist()} sum={xml['WeightFractions'][:nx].sum():.6f}")
                        print(f"        XML Net={np.round(xml['NetIntensities'][:nx], 1).tolist()}")
                        print(f"        XML IntErr={np.round(xml['IntensityErrors'][:nx], 5).tolist()}")
                        print(f"        XML Unc={np.round(xml['Uncertainities'][:nx], 5).tolist()}")
                        nb = int(xml['NumberOfBackGroundRegions'])
                        print(f"        XML bg regions={nb} start={np.round(xml['StartEnergy'][:nb], 3).tolist()} end={np.round(xml['EndEnergy'][:nb], 3).tolist()} "
                              f"SPC.BackgroundChannels={spc['BackgroundChannels'][:int(spc['NumberOfBackgroundPoints'])].tolist()}")
                        for fld in ("FileName", "SpectrumLabel", "FileNameV32", "ImageFileName"):
                            print(f"        raw SPC.{fld}[:24]={raw_field_bytes(spc_ds, fld)[:24]!r}")
                        for fld in ("SpectrumLabel", "ColorName"):
                            print(f"        raw SPCXML.{fld}[:24]={raw_field_bytes(an['SPCXML'], fld)[:24]!r}")
                        rows.append((fname, aname, float(spc['LiveTime'])))

    print("\ncompound dtype field orders per dataset name:")
    for name, variants in sorted(orders.items()):
        print(f"  {name}: {len(variants)} distinct order(s)")
        if len(variants) > 1:
            base = list(variants)[0]
            for v in variants:
                diff = [i for i, (a, b) in enumerate(zip(base, v)) if a != b]
                print(f"    first difference at index {diff[:1]} -> {v[diff[0]] if diff else '-'} (len {len(v)}); set equal: {set(v) == set(base)}")
    return 0


if __name__ == "__main__":
    sys.exit(main(Path(sys.argv[1])))
