"""Low-level HDF5 helpers: attribute/compound decoding and the raw-node escape hatch."""

from __future__ import annotations

import logging
from dataclasses import dataclass, field
from typing import Any

import h5py
import numpy as np

log = logging.getLogger("edspresso.io")


def f32_to_float(v) -> float:
    """float32 -> the shortest decimal that round-trips the stored float32 (94.373, not 94.37300109863281).

    Lossless with respect to the file: float32(result) == v exactly.
    """
    return float(np.format_float_positional(np.float32(v), unique=True, trim="-"))


def unwrap(value: Any) -> Any:
    """1-element arrays -> scalar; numpy scalars -> Python scalars; bytes kept as bytes."""
    if isinstance(value, np.ndarray):
        if value.shape == (1,) or value.shape == ():
            value = value.reshape(-1)[0]
        else:
            return value
    if isinstance(value, np.generic):
        return value.item()
    return value


def read_attrs(obj: h5py.HLObject) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for key in obj.attrs.keys():
        try:
            out[key] = unwrap(obj.attrs[key])
        except Exception as exc:  # report unreadable attribute types instead of hiding them
            out[key] = f"<unreadable attribute: {exc}>"
            log.warning("unreadable attribute %s@%s: %s", obj.name, key, exc)
    return out


def read_record(ds: h5py.Dataset) -> dict[str, Any]:
    """Read a (1,) or scalar compound dataset into {field_name: value}, by field NAME.

    Scalars become Python scalars, subarrays stay numpy arrays, fixed strings stay bytes.
    """
    if ds.dtype.names is None:
        raise TypeError(f"{ds.name} is not a compound dataset (dtype {ds.dtype})")
    data = ds[()]
    if ds.shape == (1,):
        data = data[0]
    elif ds.shape != ():
        raise ValueError(f"{ds.name}: expected a single compound record, got shape {ds.shape}")
    rec = {}
    for name in ds.dtype.names:
        v = data[name]
        if isinstance(v, np.bytes_):
            rec[name] = bytes(v)
        elif isinstance(v, np.float32):
            rec[name] = f32_to_float(v)
        elif isinstance(v, np.generic):
            rec[name] = v.item()
        else:  # subarray field
            rec[name] = v
    log.info("read %s: compound record, %d fields, %d bytes", ds.name, len(ds.dtype.names), ds.dtype.itemsize)
    return rec


def read_records(ds: h5py.Dataset) -> list[dict[str, Any]]:
    """Every record of a compound dataset of shape (), (1,) or (n,), as {field_name: value} by field NAME."""
    if ds.dtype.names is None:
        raise TypeError(f"{ds.name} is not a compound dataset (dtype {ds.dtype})")
    if ds.shape in ((), (1,)):
        return [read_record(ds)]
    data = ds[()]
    out = []
    for row in np.atleast_1d(data).reshape(-1):
        rec = {}
        for name in ds.dtype.names:
            v = row[name]
            if isinstance(v, np.bytes_):
                rec[name] = bytes(v)
            elif isinstance(v, np.float32):
                rec[name] = f32_to_float(v)
            elif isinstance(v, np.generic):
                rec[name] = v.item()
            else:
                rec[name] = v
        out.append(rec)
    log.info("read %s: %d compound records", ds.name, len(out))
    return out


@dataclass
class RawNode:
    """Description of any HDF5 object, used for the 'raw' views and for unknown content."""

    path: str
    kind: str  # "group" | "dataset" | "link"
    attrs: dict[str, Any] = field(default_factory=dict)
    shape: tuple[int, ...] | None = None
    dtype: str | None = None
    fields: list[tuple[str, str]] | None = None  # compound (name, dtype) in file order
    children: list[str] = field(default_factory=list)


def describe(f: h5py.File, path: str) -> RawNode:
    link = f.get(path, getlink=True)
    if isinstance(link, (h5py.SoftLink, h5py.ExternalLink)):
        return RawNode(path=path, kind="link", attrs={"target": str(link)})
    obj = f[path]
    if isinstance(obj, h5py.Group):
        return RawNode(path=path, kind="group", attrs=read_attrs(obj), children=list(obj.keys()))
    fields = None
    if obj.dtype.names:
        fields = [(n, str(obj.dtype.fields[n][0])) for n in obj.dtype.names]
    return RawNode(path=path, kind="dataset", attrs=read_attrs(obj), shape=tuple(obj.shape),
                   dtype="compound" if fields else str(obj.dtype), fields=fields)
