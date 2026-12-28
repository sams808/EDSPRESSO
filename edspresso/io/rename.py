"""The one write this package makes to an .edaxh5 file: the name of a specimen, a field or an analysis.

A rename writes the attribute Name of the item's group, with the HDF5 type and shape the attribute has, and nothing
else: group keys (HDF5 paths), datasets and every other attribute stay as they are. The first time, the name as
stored is copied to the attribute EDSPRESSO_OriginalName of the same group (same type); later renames leave that
copy alone, and giving the item its original name again writes the copy back and removes it. How APEX reads a file
renamed this way is not verified (docs/FORMAT.md 2.1).

The application keeps a file open read-only. For a write that handle is closed, the file is opened "r+", written,
closed, and opened read-only again whatever happened; every object of the tree then reads through the new handle.
The result is read back from the file, and the file's objects (paths, dataset shapes and types) and the attributes
of every object are compared before and after. No dataset is read or written. The write is made in place, with no
copy of the file: a write cut short (power, disk, network) can damage an HDF5 file.
"""

from __future__ import annotations

import logging

import h5py
import numpy as np

from .h5util import read_attrs
from .model import ORIGINAL_NAME_ATTR, Field, Node, Project, name_text

log = logging.getLogger("edspresso.io")
NAME_ATTR = "Name"
NOT_WRITABLE = "The file could not be written (read-only, or open in another program)"


class NotWritten(Exception):
    """The file holds what it held: the name was not written. The text says why, in words for the user."""


class Unexpected(Exception):
    """After a write the file is not what the rename should have left. The text lists the differences."""


class Lost(Exception):
    """The file could not be opened again after the write attempt: the tree has no handle to read through and
    must be closed. The text says so, in words for the user."""


def _string_type(aid: h5py.h5a.AttrID) -> tuple | None:
    """(variable length, size in bytes, character set, padding, shape) of a string attribute; None for any other."""
    tid = aid.get_type()
    if tid.get_class() != h5py.h5t.STRING:
        return None
    vlen = tid.is_variable_str()
    return vlen, None if vlen else tid.get_size(), tid.get_cset(), tid.get_strpad(), aid.shape


def _name_type(g: h5py.Group) -> tuple | None:
    """The string type of the group's Name attribute; None when the group has no Name holding one string."""
    if NAME_ATTR not in g.attrs:
        return None
    kind = _string_type(h5py.h5a.open(g.id, NAME_ATTR.encode()))
    return kind if kind is not None and int(np.prod(kind[4])) == 1 else None


def unstorable(project: Project, node: Node, name: str) -> str:
    """Why the item's Name attribute cannot hold this name, in words for the user ("" when it can). Names are
    variable-length UTF-8 strings in every file seen (docs/FORMAT.md 1): the limits are those of other types. The
    original name always goes back: it is written as it is stored."""
    kind = _name_type(project._file[node.h5path])
    if kind is None or name == node.original_name:
        return ""
    vlen, size, cset, strpad, _ = kind
    if cset == h5py.h5t.CSET_ASCII and not name.isascii():
        return "Names in this file are stored as plain ASCII text: accents and special characters cannot be used."
    if not vlen:
        room = size - 1 if strpad == h5py.h5t.STR_NULLTERM else size  # a null-terminated string ends with its NUL
        need = len(name.encode("utf-8"))
        if need > room:
            return (f"Names in this file hold at most {room} bytes (a plain letter or digit takes one): this one "
                    f"needs {need}. Choose a shorter name.")
    return ""


def _put(g: h5py.Group, text: str) -> None:
    """Write the text into the existing Name attribute (H5Awrite): the attribute keeps its type and its shape.
    `unstorable` says beforehand whether the text fits."""
    aid = h5py.h5a.open(g.id, NAME_ATTR.encode())
    tid = aid.get_type()
    if tid.is_variable_str():
        g.attrs.modify(NAME_ATTR, text)
        return
    size = tid.get_size()
    raw = text.encode("utf-8")
    buf = np.empty(aid.shape, dtype=f"S{size}")  # numpy pads with NUL bytes
    buf[...] = raw.ljust(size, b" ") if tid.get_strpad() == h5py.h5t.STR_SPACEPAD else raw
    aid.write(buf, mtype=tid)  # the file's own type as the memory type: the bytes go in as they are


def _stored(aid: h5py.h5a.AttrID) -> tuple[np.ndarray, h5py.h5t.TypeID | None]:
    """The value of a string attribute as it is stored, and the memory type that reads and writes it unchanged
    (None: h5py's conversion of variable-length strings; else the file's own type, the bytes as they are)."""
    tid = aid.get_type()
    if tid.is_variable_str():
        buf = np.empty(aid.shape, dtype=aid.dtype)
        aid.read(buf)
        return buf, None
    buf = np.empty(aid.shape, dtype=f"S{tid.get_size()}")
    aid.read(buf, mtype=tid)
    return buf, tid


def _keep_original(g: h5py.Group) -> None:
    """Copy the Name attribute as stored (same type, same shape, same value) to EDSPRESSO_OriginalName."""
    src = h5py.h5a.open(g.id, NAME_ATTR.encode())
    buf, mtype = _stored(src)  # read first: nothing is made when the name cannot be read
    h5py.h5a.create(g.id, ORIGINAL_NAME_ATTR.encode(), src.get_type(), src.get_space()).write(buf, mtype=mtype)


def _put_original(g: h5py.Group, text: str) -> None:
    """Write the original name back into Name: the stored value itself when the two attributes have one type and
    shape (they do when `_keep_original` made the copy), else its text."""
    src = h5py.h5a.open(g.id, ORIGINAL_NAME_ATTR.encode())
    dst = h5py.h5a.open(g.id, NAME_ATTR.encode())
    if src.get_type().equal(dst.get_type()) and src.shape == dst.shape:
        buf, mtype = _stored(src)
        dst.write(buf, mtype=mtype)
    else:
        _put(g, text)


def _apply(g: h5py.Group, name: str, restore: bool) -> None:
    if restore:
        _put_original(g, name)
        del g.attrs[ORIGINAL_NAME_ATTR]
        return
    first = ORIGINAL_NAME_ATTR not in g.attrs
    try:
        if first:
            _keep_original(g)
        _put(g, name)
    except Exception:
        if first and ORIGINAL_NAME_ATTR in g.attrs:  # leave the group with what it held
            del g.attrs[ORIGINAL_NAME_ATTR]
        raise


def _names(g: h5py.Group) -> tuple[str | None, str | None]:
    """(Name, EDSPRESSO_OriginalName) of a group as text, None for an absent one."""
    attrs = read_attrs(g)
    return tuple(None if attrs.get(k) is None else name_text(attrs[k]) for k in (NAME_ATTR, ORIGINAL_NAME_ATTR))


def _snapshot(f: h5py.File, g: h5py.Group) -> dict[str, object]:
    """What a rename must leave alone: every object of the file by path (a dataset with its shape and type; no
    data are read), every attribute of every object (type, shape, value) except the group's Name and
    EDSPRESSO_OriginalName, and the type of that Name. The attributes of all objects, not of the group alone: the
    variable-length strings of a file share its heap blocks."""
    out: dict[str, object] = {f"type of {g.name}@{NAME_ATTR}": _name_type(g)}

    def note(path, obj):
        if path != "/":
            out[path] = (f"dataset {obj.shape} {obj.dtype}" if isinstance(obj, h5py.Dataset)
                         else type(obj).__name__.lower())
        for key in obj.attrs:
            if path == g.name and key in (NAME_ATTR, ORIGINAL_NAME_ATTR):
                continue
            try:
                aid = h5py.h5a.open(obj.id, key.encode("utf-8"))
                v = np.asarray(obj.attrs[key])
                out[f"{path}@{key}"] = (str(aid.dtype), aid.shape, _string_type(aid),
                                        repr(v.tolist()) if v.dtype == object else v.tobytes())
            except Exception as exc:  # noqa: BLE001  a type h5py cannot read: compared by the kind of error
                out[f"{path}@{key}"] = f"unreadable ({type(exc).__name__})"

    note("/", f)
    f.visititems(lambda path, obj: note(f"/{path}", obj))
    return out


def _holders(project: Project) -> list:
    """Every object of the tree that reads the file through its own reference to the handle: the nodes, and the
    maps already read (`Analysis.map_data`, which streams its cube from the file)."""
    out: list = [project]
    for s in project.specimens:
        out.append(s)
        for fld in s.fields:
            out.append(fld)
            for a in fld.analyses:
                out.append(a)
                m = a.__dict__.get("map_data")  # the cached value: no read here
                if m is not None:
                    out.append(m)
    return out


def show_name(node: Node, name: str) -> None:
    """Give an item of the tree the name it is shown with. A spectrum's label starts with its field's name: the
    analyses of a field follow (a spectrum read earlier keeps the label it was made with: gui/names.relabel)."""
    node.name = name
    if isinstance(node, Field):
        for a in node.analyses:
            a.field_name = name


def write_name(project: Project, node: Node, name: str) -> None:
    """Write a specimen's, field's or analysis's name into the file (module docstring); the item's original name
    (edge blanks aside) is written back as it was stored and removes EDSPRESSO_OriginalName. The item then has the
    attributes read again from the file (`node.attrs`, hence `stored_name` and `original_name`) and is shown with
    the name the file holds. Raises NotWritten when the file holds what it held (the item keeps the name it is
    shown with), Unexpected when the file differs from what the rename should have left or cannot be read back,
    Lost when it cannot be opened again (the tree can then read nothing: close the project).

    Call it from the thread that owns the tree, with no other thread reading the file: the handle is replaced."""
    path, h5path = project.path, node.h5path
    old = project._file
    g = old[h5path]
    if _name_type(g) is None:
        raise NotWritten("This item has no name of its own in the file" if NAME_ATTR not in g.attrs
                         else "The name of this item is not a single text in the file")
    was = _names(g)
    restore = was[1] is not None and name.strip() == was[1].strip()
    if restore:
        name = was[1]
    if name == was[0] and not restore:  # the file holds this name already
        show_name(node, name)
        return
    want = (name, None if restore else was[0] if was[1] is None else was[1])
    try:
        before = _snapshot(old, g)
    except Exception as exc:  # noqa: BLE001  nothing was touched yet: no write without the check
        log.warning("%s: not checked before the rename of %s (%s: %s): not written", path, h5path,
                    type(exc).__name__, exc)
        raise NotWritten("The file could not be checked before the rename") from exc
    holders = _holders(project)
    failure: Exception | None = None
    try:
        old.close()
        try:
            f = h5py.File(path, "r+")
        except OSError as exc:
            log.info("%s: not opened for writing (%s); %s keeps the name %r", path, exc, h5path, was[0])
            raise NotWritten(NOT_WRITABLE) from exc
        try:
            _apply(f[h5path], name, restore)
            f.flush()
        except Exception as exc:  # noqa: BLE001  whatever h5py raises: the file is read back and compared below
            failure = exc
        finally:
            try:
                f.close()
            except Exception as exc:  # noqa: BLE001
                failure = failure or exc
    finally:
        try:
            new = h5py.File(path, "r")  # read-only again, whatever happened
        except Exception as exc:  # noqa: BLE001  the file is gone, or held by another program
            log.error("%s: not opened again after the rename of %s, %r -> %r (%s: %s)%s", path, h5path, was[0],
                      name, type(exc).__name__, exc,
                      f"; the write: {type(failure).__name__}: {failure}" if failure else "")
            raise Lost(f"{path.name} could not be opened again after the rename ({exc})") from exc
        for h in holders:
            h._file = new
    try:
        g = new[h5path]
        attrs = read_attrs(g)
        now = _names(g)
        after = _snapshot(new, g)
    except Exception as exc:  # noqa: BLE001  opened for writing, and not readable as before
        log.error("%s: %s not read back after its rename %r -> %r (%s: %s)%s", path, h5path, was[0], name,
                  type(exc).__name__, exc, f"; the write: {type(failure).__name__}: {failure}" if failure else "")
        raise Unexpected(f"{h5path} could not be read back ({type(exc).__name__}: {exc})") from exc
    node.attrs.clear()
    node.attrs.update(attrs)
    diffs = [f"{k}: {before.get(k, 'absent')} -> {after.get(k, 'absent')}"
             for k in sorted(before.keys() | after.keys()) if before.get(k) != after.get(k)]
    if now not in (want, was):
        diffs.insert(0, f"{h5path}: Name and {ORIGINAL_NAME_ATTR} are {now}, expected {want}")
    if diffs:
        log.error("%s: rename of %s (%r -> %r) left unexpected differences%s: %s", path, h5path, was[0], name,
                  f" after {type(failure).__name__}: {failure}" if failure else "", "; ".join(diffs))
        show_name(node, node.stored_name)
        raise Unexpected("; ".join(diffs[:5]) + (f"; and {len(diffs) - 5} more" if len(diffs) > 5 else ""))
    if now != want:  # the write failed, and the file holds what it held
        log.warning("%s: %s not renamed, the write failed (%s: %s); the name stays %r", path, h5path,
                    type(failure).__name__, failure, was[0])
        raise NotWritten("The name could not be written into the file")
    if failure is not None:
        log.warning("%s: %s while writing; the file was read back as expected", path, failure)
    show_name(node, name)
    log.info("%s: %s renamed in the file: %r -> %r (%s)", path, h5path, was[0], name,
             "its original name: EDSPRESSO_OriginalName removed" if restore
             else f"original name {want[1]!r} kept in EDSPRESSO_OriginalName")
