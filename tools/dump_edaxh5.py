"""Dump the structure of an EDAX APEX .edaxh5 file (HDF5) without bulk data.

Prints every group and dataset with its attributes. For compound datasets it
prints each field's name, dtype and shape. Scalars and short arrays are shown as
values; long arrays only as shape/dtype/min/max (never printed in full).

The file is opened read-only.

Usage:
    py -3.11 tools/dump_edaxh5.py PATH.edaxh5 [--max-items 16] [--summary-bytes 4000000]
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import h5py
import numpy as np


def fmt_value(value, max_items: int) -> str:
    """Short text for a scalar / small array / bytes value."""
    if isinstance(value, bytes):
        return repr(value)
    if isinstance(value, np.ndarray):
        if value.dtype.kind in "SVO" or value.size <= max_items:
            return f"{value.dtype} {value.shape} = {np.array2string(value.ravel()[:max_items], threshold=max_items, max_line_width=200)}"
        if value.dtype.kind in "iuf":
            flat = value.ravel()
            finite = flat[np.isfinite(flat)] if value.dtype.kind == "f" else flat
            if finite.size:
                return (f"{value.dtype} {value.shape} min={finite.min()} max={finite.max()} "
                        f"sum={finite.sum()} nonzero={np.count_nonzero(flat)} first={flat[:6].tolist()}")
            return f"{value.dtype} {value.shape} (no finite values)"
        return f"{value.dtype} {value.shape}"
    if isinstance(value, np.generic):
        return f"{value.dtype} = {value!r}"
    return repr(value)


def dump_attrs(obj, indent: str, max_items: int) -> None:
    for key in obj.attrs.keys():
        try:
            val = obj.attrs[key]
        except Exception as exc:  # unreadable attribute type: report, don't hide
            print(f"{indent}@{key}: <unreadable: {exc}>")
            continue
        print(f"{indent}@{key}: {fmt_value(val, max_items)}")


def dump_dataset(ds: h5py.Dataset, indent: str, max_items: int, summary_bytes: int) -> None:
    nbytes = ds.size * ds.dtype.itemsize
    print(f"{indent}[dataset] dtype={ds.dtype if ds.dtype.names is None else 'compound'} "
          f"shape={ds.shape} nbytes={nbytes} chunks={ds.chunks} compression={ds.compression}")
    dump_attrs(ds, indent + "  ", max_items)
    if ds.dtype.names is not None:
        print(f"{indent}  compound fields ({len(ds.dtype.names)}), file order:")
        data = ds[()] if nbytes <= summary_bytes else None
        for name in ds.dtype.names:
            fdt, offset = ds.dtype.fields[name][:2]
            line = f"{indent}    .{name}: {fdt} (offset {offset})"
            if data is not None:
                fval = data[name]
                if isinstance(fval, np.ndarray) and ds.shape in ((), (1,)):
                    fval = fval.reshape(fval.shape[len(ds.shape):]) if ds.shape == (1,) else fval
                    if fval.shape == ():
                        fval = fval[()]
                line += f" -> {fmt_value(fval, max_items)}"
            print(line)
    elif nbytes <= summary_bytes:
        print(f"{indent}  value: {fmt_value(ds[()], max_items)}")
    else:
        print(f"{indent}  (not read: {nbytes} bytes > --summary-bytes)")


def walk(group: h5py.Group, indent: str, max_items: int, summary_bytes: int) -> None:
    for key in group.keys():
        link = group.get(key, getlink=True)
        if isinstance(link, (h5py.SoftLink, h5py.ExternalLink)):
            print(f"{indent}{key} -> link {link}")
            continue
        obj = group[key]
        if isinstance(obj, h5py.Group):
            print(f"{indent}{key}/ [group]")
            dump_attrs(obj, indent + "  ", max_items)
            walk(obj, indent + "  ", max_items, summary_bytes)
        else:
            print(f"{indent}{key}")
            dump_dataset(obj, indent + "  ", max_items, summary_bytes)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("path", type=Path)
    ap.add_argument("--max-items", type=int, default=16, help="print arrays up to this many elements in full")
    ap.add_argument("--summary-bytes", type=int, default=4_000_000,
                    help="datasets larger than this are not read at all (shape/dtype only)")
    args = ap.parse_args(argv)

    path = args.path.resolve()
    print(f"input: {path}")
    print(f"size: {path.stat().st_size} bytes")
    with h5py.File(path, "r") as f:
        print(f"h5py {h5py.__version__}, HDF5 {h5py.version.hdf5_version}, libver={f.libver}, userblock={f.userblock_size}")
        print("/ [root]")
        dump_attrs(f, "  ", args.max_items)
        walk(f, "  ", args.max_items, args.summary_bytes)
    return 0


if __name__ == "__main__":
    sys.exit(main())
