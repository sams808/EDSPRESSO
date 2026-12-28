"""Rename (Project panel > Rename, F2) writes the Name attribute of a specimen, field or analysis into the file and
nothing else. Every test works on a copy in tmp_path and reads the result again with h5py, numpy and hashlib alone
(no app code): the name and its HDF5 type, the original name kept in EDSPRESSO_OriginalName, every dataset and every
other attribute against the fixture, the group keys. The new name reaches the panel, the tabs, the spectra already
shown or summed and every export, and a file that cannot be written keeps the name in the app only."""

import hashlib
import json
import logging
import os
import shutil
import stat
import sys
import threading
import traceback
from pathlib import Path

import h5py
import numpy as np
import pytest

pytest.importorskip("PySide6")
pytest.importorskip("pyqtgraph")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PySide6.QtCore import QCoreApplication, QEvent  # noqa: E402
from PySide6.QtWidgets import QApplication, QInputDialog, QMessageBox  # noqa: E402

DATA = Path(__file__).parent / "data"
SPECTRA = DATA / "synthetic.edaxh5"
MAPS = DATA / "synthetic_maps.edaxh5"
ORIGINAL = "EDSPRESSO_OriginalName"  # written out on purpose: the attribute name is part of the files renamed so far
NAME_ROWS = ("Name", "Original name", "Name given in the app")  # of the metadata table and its JSON export
NOT_WRITTEN = ("The file could not be written (read-only, or open in another program): the name is kept in this app "
               "only.")
T = h5py.h5t


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


def settle(app):
    for _ in range(4):
        app.processEvents()
        QCoreApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)


@pytest.fixture
def boxes(monkeypatch):
    """The message boxes shown, as (kind, text): none can block a test."""
    shown = []
    monkeypatch.setattr(QMessageBox, "information", lambda *a, **k: shown.append(("information", a[2])))
    monkeypatch.setattr(QMessageBox, "warning", lambda *a, **k: shown.append(("warning", a[2])))
    return shown


@pytest.fixture
def win(app, monkeypatch, boxes):
    errors = []
    monkeypatch.setattr(sys, "excepthook", lambda *exc: errors.append(exc))
    from edspresso.gui.main_window import MainWindow
    from edspresso.gui.widgets import settings
    w = MainWindow()
    w.resize(1500, 940)
    w.show()
    settle(app)
    yield w
    w.close()
    w.deleteLater()
    settle(app)
    st = settings()  # the test files of the other modules must open with their own names
    st.remove("names")
    st.sync()
    assert not errors, ["".join(traceback.format_exception(*e)) for e in errors]


# ---------------------------------------------------------------- the file, read without the app
def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _attr_type(obj, key: str) -> tuple:
    """The HDF5 type and shape of an attribute, from the low-level API."""
    aid = h5py.h5a.open(obj.id, key.encode("utf-8"))
    t = aid.get_type()
    if t.get_class() != T.STRING:
        return str(aid.dtype), aid.shape
    vlen = t.is_variable_str()
    return "string", vlen, None if vlen else t.get_size(), t.get_cset(), t.get_strpad(), aid.shape


def _type(path: Path, h5path: str, key: str = "Name") -> tuple:
    with h5py.File(path, "r") as f:
        return _attr_type(f[h5path], key)


def _text(path: Path, h5path: str, key: str = "Name") -> str | None:
    """A string attribute of a group as text, None when the group has none of that name."""
    with h5py.File(path, "r") as f:
        if key not in f[h5path].attrs:
            return None
        v = f[h5path].attrs[key]
        v = v.reshape(-1)[0] if hasattr(v, "reshape") else v
        return v.decode("utf-8") if isinstance(v, bytes) else str(v)


def _raw(path: Path, h5path: str, key: str = "Name") -> bytes:
    """The bytes of a fixed-length string attribute as they lie in the file (padding included)."""
    with h5py.File(path, "r") as f:
        aid = h5py.h5a.open(f[h5path].id, key.encode("utf-8"))
        buf = np.empty(aid.shape, dtype=f"S{aid.get_type().get_size()}")
        aid.read(buf, mtype=aid.get_type())
        return buf.tobytes()


def _contents(path: Path) -> tuple[dict, dict]:
    """Everything a file holds: {object path: "group" or (shape, type, sha256 of the data)} and
    {(object path, attribute): (HDF5 type, value)}."""
    objects, attrs = {}, {}

    def note(name, obj):
        if isinstance(obj, h5py.Dataset):
            data = obj[()]
            raw = repr(data.tolist()).encode("utf-8") if obj.dtype.hasobject else np.ascontiguousarray(data).tobytes()
            objects[name] = (obj.shape, str(obj.dtype), hashlib.sha256(raw).hexdigest())
        else:
            objects[name] = "group"
        for key in obj.attrs:
            v = np.asarray(obj.attrs[key])
            attrs[(name, key)] = (_attr_type(obj, key), v.tolist() if v.dtype == object else v.tobytes())

    with h5py.File(path, "r") as f:
        note("/", f)
        f.visititems(lambda name, obj: note("/" + name, obj))
    return objects, attrs


def _differences(path: Path, reference: Path) -> tuple[set, set]:
    """The objects (group keys, dataset shapes, types, data) and the attributes that differ between two files."""
    (o1, a1), (o2, a2) = _contents(path), _contents(reference)
    return ({k for k in o1.keys() | o2.keys() if o1.get(k) != o2.get(k)},
            {k for k in a1.keys() | a2.keys() if a1.get(k) != a2.get(k)})


def _names_of(*h5paths: str) -> set:
    return {(p, key) for p in h5paths for key in ("Name", ORIGINAL)}


def _copy(src: Path, tmp_path: Path) -> Path:
    return Path(shutil.copyfile(src, tmp_path / src.name))


def _kept_in_app() -> list[str]:
    from edspresso.gui.widgets import settings
    return [k for k in settings().allKeys() if k.startswith("names/")]


def _open(win, app, path):
    win.open_file(path)
    settle(app)
    return win.projects[-1]


def _item_texts(win) -> list[str]:
    return [it.text(0) for it in win.navigator.items()]


# ---------------------------------------------------------------- what is written
def test_a_rename_writes_the_name_into_the_file_and_nothing_else(app, win, tmp_path, monkeypatch, caplog, boxes):
    from edspresso.io import open_project
    copy = _copy(SPECTRA, tmp_path)
    p = _open(win, app, copy)
    fld = next(f for _, f in p.iter_fields())
    an = fld.analyses[0]
    first, first_an = _text(copy, fld.h5path), _text(copy, an.h5path)
    assert (fld.name, an.name, fld.original_name) == (first, first_an, None)
    with caplog.at_level(logging.INFO, logger="edspresso.io"):
        assert win.rename_node(p, fld, "  Glass A ") == ""
        said = win.statusBar().currentMessage()
        assert said == f"renamed in the file: “{first}” is now “Glass A” (original name kept)"
        assert win.rename_node(p, fld, "Glass B") == ""
        said = win.statusBar().currentMessage()
        assert said == f"renamed in the file: “Glass A” is now “Glass B” (original name “{first}” kept)"
        assert win.rename_node(p, an, "Matrix") == ""
    settle(app)
    # the file: the names, the first name kept after two renames, the same HDF5 type, the group under its own key
    assert (_text(copy, fld.h5path), _text(copy, fld.h5path, ORIGINAL)) == ("Glass B", first)
    assert (_text(copy, an.h5path), _text(copy, an.h5path, ORIGINAL)) == ("Matrix", first_an)
    for h5path in (fld.h5path, an.h5path):
        assert _type(copy, h5path) == _type(SPECTRA, h5path) == _type(copy, h5path, ORIGINAL)
    assert fld.h5path.rsplit("/", 1)[-1] == first and an.h5path.rsplit("/", 1)[-1] == first_an
    # every group key, every dataset (shape, type, bytes) and every other attribute as in the fixture
    assert _differences(copy, SPECTRA) == (set(), _names_of(fld.h5path, an.h5path))
    # every write is logged: file, HDF5 path, old and new name
    logged = [r.getMessage() for r in caplog.records if "renamed in the file" in r.getMessage()]
    assert len(logged) == 3 and all(str(copy.resolve()) in m for m in logged)
    assert fld.h5path in logged[0] and repr(first) in logged[0] and "'Glass A'" in logged[0]
    assert "'Glass A'" in logged[1] and "'Glass B'" in logged[1] and an.h5path in logged[2] and "'Matrix'" in logged[2]
    # the app: nothing kept in its settings, no box
    assert (fld.name, fld.stored_name, fld.original_name) == ("Glass B", "Glass B", first)
    assert an.label == "Glass B / Matrix" and not _kept_in_app() and not boxes
    item = win.navigator.item_of(p, fld)
    assert item.text(0) == "Glass B" and f"original name: {first}" in item.toolTip(0)
    assert "name in the file" not in item.toolTip(0)

    # another program with no settings of this app at all: the reader alone
    win.close_file(p)
    settle(app)
    with open_project(copy) as alone:
        assert alone.find(fld.h5path).name == "Glass B" and alone.find(an.h5path).label == "Glass B / Matrix"
        assert alone.find(an.h5path).spectrum.label == "Glass B / Matrix"
    # the app with a fresh, empty settings folder
    fresh = tmp_path / "fresh settings"
    with monkeypatch.context() as m:
        m.setenv("EDSPRESSO_CONFIG_DIR", str(fresh))
        p2 = _open(win, app, copy)
        fld2, an2 = p2.find(fld.h5path), p2.find(an.h5path)
        assert (fld2.name, an2.name, an2.label) == ("Glass B", "Matrix", "Glass B / Matrix")
        assert {"Glass B", "Matrix"} <= set(_item_texts(win)) and first not in _item_texts(win)
        assert not (fresh / "gui.ini").is_file() or "names" not in (fresh / "gui.ini").read_text(encoding="utf-8")
        # Original name: Name as it was, the extra attribute gone
        for node in (fld2, an2):
            acts = {x.text(): x for x in win.navigator_menu(win.navigator.item_of(p2, node)).actions()}
            assert acts["Original name"].isEnabled() and node.original_name in acts["Original name"].toolTip()
            acts["Original name"].trigger()
        settle(app)
        assert win.statusBar().currentMessage() == f"original name again in the file: “{first_an}”"
        assert (fld2.name, fld2.original_name, an2.label) == (first, None, f"{first} / {first_an}")
    assert (_text(copy, fld.h5path), _text(copy, fld.h5path, ORIGINAL)) == (first, None)
    assert (_text(copy, an.h5path), _text(copy, an.h5path, ORIGINAL)) == (first_an, None)
    assert _differences(copy, SPECTRA) == (set(), set())  # names, types and every attribute as in the fixture


def _typed_file(path: Path, cases: dict) -> Path:
    """One field per case, its Name attribute made with the low-level API: {key: (variable length, size, character
    set, padding, shape)}. The first case is the type of the names in the files APEX writes."""
    with h5py.File(path, "w") as f:
        def group(parent, key, gt):
            g = parent.create_group(key)
            g.attrs["GroupType"] = np.array([gt], dtype=np.int32)
            return g
        spec = group(group(f, "Proj", 0), "Sample", 1)
        for key, (vlen, size, cset, strpad, shape) in cases.items():
            g = group(spec, key, 2)
            g.attrs["Id"] = np.array([7], dtype=np.int32)
            tid = T.C_S1.copy()
            tid.set_size(T.VARIABLE if vlen else size)
            tid.set_cset(cset)
            tid.set_strpad(strpad)
            space = h5py.h5s.create_simple(shape) if shape else h5py.h5s.create(h5py.h5s.SCALAR)
            aid = h5py.h5a.create(g.id, b"Name", tid, space)
            if vlen:
                buf = np.empty(shape, dtype=h5py.string_dtype("utf-8" if cset == T.CSET_UTF8 else "ascii"))
                buf[...] = key
                aid.write(buf)
            else:
                buf = np.empty(shape, dtype=f"S{size}")
                buf[...] = key.encode("ascii").ljust(size, b" " if strpad == T.STR_SPACEPAD else b"\x00")
                aid.write(buf, mtype=tid)
    return path


def test_the_name_keeps_the_type_it_has_in_the_file_and_a_name_that_does_not_fit_is_refused(app, win, tmp_path):
    cases = {  # key: (variable length, size, character set, padding, shape)
        "as APEX": (True, 0, T.CSET_UTF8, T.STR_SPACEPAD, (1,)),
        "ascii": (True, 0, T.CSET_ASCII, T.STR_NULLTERM, (1,)),
        "fixed": (False, 16, T.CSET_ASCII, T.STR_NULLPAD, (1,)),
        "fixed scalar": (False, 16, T.CSET_ASCII, T.STR_NULLTERM, ()),
        "fixed utf8": (False, 16, T.CSET_UTF8, T.STR_SPACEPAD, (1,)),
    }
    path = _typed_file(tmp_path / "typed.edaxh5", cases)
    reference = _typed_file(tmp_path / "reference.edaxh5", cases)
    p = _open(win, app, path)
    fields = {f.h5path.rsplit("/", 1)[-1]: f for _, f in p.iter_fields()}
    assert {f.name for f in fields.values()} == set(cases)  # fixed-length names are read as text, not as bytes
    # refused, with the limit, and the file untouched
    before = _sha256(path)
    assert "ASCII" in win.rename_node(p, fields["ascii"], "Verre é")
    assert "at most 16 bytes" in win.rename_node(p, fields["fixed"], "x" * 17)
    assert "at most 15 bytes" in win.rename_node(p, fields["fixed scalar"], "x" * 16)  # room for the final NUL
    why = win.rename_node(p, fields["fixed utf8"], "é" * 9)  # two bytes each in UTF-8
    assert "at most 16 bytes" in why and "needs 18" in why
    assert "ASCII" in win.rename_node(p, fields["fixed"], "Verre é")
    assert _sha256(path) == before and {f.name for f in fields.values()} == set(cases)
    # written: same type, same shape, the original name kept with that type too
    new = {"as APEX": "Verre é 2 % – long enough to need more room than the first name",
           "ascii": "Glass B", "fixed": "x" * 16, "fixed scalar": "x" * 15, "fixed utf8": "é" * 8}
    for key, name in new.items():
        assert win.rename_node(p, fields[key], name) == "", key
        h5path = fields[key].h5path
        assert (_text(path, h5path), _text(path, h5path, ORIGINAL)) == (name, key), key
        assert _type(path, h5path) == _type(reference, h5path) == _type(path, h5path, ORIGINAL), key
        assert fields[key].name == name and fields[key].original_name == key
    assert _raw(path, fields["fixed"].h5path) == b"x" * 16
    assert _raw(path, fields["fixed scalar"].h5path) == b"x" * 15 + b"\x00"
    assert _raw(path, fields["fixed utf8"].h5path) == ("é" * 8).encode("utf-8")
    assert win.rename_node(p, fields["fixed utf8"], "short") == ""
    assert _raw(path, fields["fixed utf8"].h5path) == b"short".ljust(16, b" ")  # padded as the type says
    assert _raw(path, fields["fixed utf8"].h5path, ORIGINAL) == b"fixed utf8".ljust(16, b" ")
    assert _differences(path, reference) == (set(), _names_of(*(f.h5path for f in fields.values())))
    for f in fields.values():
        assert win.rename_node(p, f, None) == ""
    assert _differences(path, reference) == (set(), set())


def test_data_not_read_before_a_rename_are_read_after_it(tmp_path):
    """Pure reader, no window: nothing is cached before the write; the handle is replaced by it."""
    from edspresso.io import open_project
    from edspresso.io.rename import write_name
    copy = _copy(MAPS, tmp_path)
    with open_project(copy) as p:
        s, fld, man = next((s, f, a) for s, f, a in p.iter_analyses() if a.is_map)
        line = next(a for _, _, a in p.iter_analyses() if a.is_line)
        m_before = man.map_data  # read before: it streams its cube from the file afterwards too
        handle = p._file
        for node in (fld, man, line):  # a cached value lies in the instance under the property's name
            assert not {"spectrum", "quant", "images", "image", "line_data", "host", "region"} & set(vars(node))
        write_name(p, fld, "Glass A")
        write_name(p, man, "Map of the grain")
        assert not handle.id.valid and p._file.mode == "r" and all(
            n._file is p._file for n in (s, fld, man, line, m_before))
        with h5py.File(copy, "r") as f:
            spc = f[man.h5path + "/SPC"][0]
            assert np.array_equal(man.spectrum.counts, spc["SpectrumCounts"])
            assert np.array_equal(fld.image.data, f[fld.h5path + "/FOVIMAGE"][()])
            assert np.array_equal(line.line_data.spectra, f[line.h5path + "/LSD"][()][0])
            cube = f[man.h5path + "/SPD"][()]
            assert man.map_data is m_before and np.array_equal(m_before.read_block(0, cube.shape[0]), cube)
            assert np.array_equal(m_before.region_spectrum(1, 4, 2, 6), cube[1:4, 2:6].sum(axis=(0, 1), dtype=np.int64))
        assert man.spectrum.label == "Glass A / Map of the grain"
    assert _differences(copy, MAPS) == (set(), _names_of(fld.h5path, man.h5path))


def test_an_unexpected_change_of_the_file_is_reported(app, win, tmp_path, monkeypatch, boxes, caplog):
    """The check around a write must fail when it should: a rename that touches something else is an error."""
    from edspresso.io import rename as R
    copy = _copy(SPECTRA, tmp_path)
    p = _open(win, app, copy)
    fld, other = [f for _, f in p.iter_fields()][:2]
    first = _text(copy, fld.h5path)
    real = R._put

    def also_an_attribute(g, text):
        real(g, text)
        g.attrs.modify("NoOfSlices", g.attrs["NoOfSlices"] + 1)

    monkeypatch.setattr(R, "_put", also_an_attribute)
    with caplog.at_level(logging.ERROR, logger="edspresso.io"):
        assert win.rename_node(p, fld, "Glass A") == ""
    assert boxes and boxes[-1][0] == "warning" and "not as expected" in boxes[-1][1] and "NoOfSlices" in boxes[-1][1]
    assert any("unexpected differences" in r.getMessage() and "NoOfSlices" in r.getMessage() for r in caplog.records)
    # the tree says what the file holds
    assert fld.name == _text(copy, fld.h5path) == "Glass A" and fld.original_name == first

    def also_a_dataset(g, text):
        real(g, text)
        g.create_dataset("EXTRA", data=np.arange(3))

    monkeypatch.setattr(R, "_put", also_a_dataset)
    with pytest.raises(R.Unexpected, match="EXTRA"):
        R.write_name(p, other, "Glass B")
    assert p._file.mode == "r" and other.image is not None and other.analyses[0].spectrum is not None


def test_a_write_that_fails_leaves_the_names_and_says_so(app, win, tmp_path, monkeypatch, boxes):
    from edspresso.io import rename as R
    copy = _copy(SPECTRA, tmp_path)
    p = _open(win, app, copy)
    fld, other = [f for _, f in p.iter_fields()][:2]
    an = fld.analyses[0]
    first = _text(copy, fld.h5path)

    def fails(g, text):
        raise OSError("no space left on the disk")

    with monkeypatch.context() as m:  # the copy of the original name is made, then the write of the name fails
        m.setattr(R, "_put", fails)
        assert win.rename_node(p, fld, "Glass A") == ""
    said = "The name could not be written into the file: the name is kept in this app only."
    assert boxes == [("information", said)] and win.statusBar().currentMessage() == said
    assert (fld.name, fld.stored_name, fld.original_name) == ("Glass A", first, None) and len(_kept_in_app()) == 1
    assert (_text(copy, fld.h5path), _text(copy, fld.h5path, ORIGINAL)) == (first, None)
    assert _differences(copy, SPECTRA) == (set(), set())  # what the file holds is what it held
    assert an.label == f"Glass A / {an.name}" and p._file.mode == "r" and fld.image is not None

    # the file cannot be read back after the write: an error, not a silence
    calls = []
    real_snapshot = R._snapshot

    def second_fails(f, g):
        calls.append(g.name)
        if len(calls) == 2:
            raise RuntimeError("damaged header")
        return real_snapshot(f, g)

    with monkeypatch.context() as m:
        m.setattr(R, "_snapshot", second_fails)
        assert win.rename_node(p, other, "Glass B") == ""
    assert boxes[-1][0] == "warning" and "could not be read back" in boxes[-1][1] and "damaged header" in boxes[-1][1]
    assert _text(copy, other.h5path) == "Glass B" and p._file.mode == "r"

    # the file cannot be opened again after the write: said, with what to do
    real_file, armed = h5py.File, []

    def no_reading(name, mode="r", *args, **kwargs):
        if mode == "r" and armed:
            raise OSError("the drive is gone")
        return real_file(name, mode, *args, **kwargs)

    with monkeypatch.context() as m:
        m.setattr(R.h5py, "File", no_reading)
        armed.append(True)
        assert win.rename_node(p, an, "Matrix") == ""
        armed.clear()
    settle(app)
    assert boxes[-1][0] == "warning" and "the drive is gone" in boxes[-1][1]
    assert boxes[-1][1].startswith("synthetic.edaxh5 could not be opened again after the rename")
    assert "It has been closed here" in boxes[-1][1]
    assert p not in win.projects and all(v.project is not p for v in win.views())  # nothing of it is left to read
    assert _text(copy, an.h5path) == "Matrix"  # the write itself was made
    p2 = _open(win, app, copy)
    assert p2.find(an.h5path).name == "Matrix" and p2.find(an.h5path).spectrum is not None


def test_the_original_name_goes_back_exactly_as_it_was_stored(app, win, tmp_path):
    def with_blanks(path):
        with h5py.File(_two_specimen_file(path), "r+") as f:
            f["Proj/Sample 1/Area 1/Spot 2"].attrs.modify("Name", " Spot 2  ")
        return path

    path, reference = with_blanks(tmp_path / "two.edaxh5"), with_blanks(tmp_path / "reference.edaxh5")
    p = _open(win, app, path)
    b = p.specimens[0].fields[0].analyses[1]
    assert b.name == " Spot 2  "
    assert win.rename_node(p, b, "Grain") == "" and _text(path, b.h5path, ORIGINAL) == " Spot 2  "
    assert win.rename_node(p, b, None) == ""  # Original name
    assert (b.name, b.original_name, _text(path, b.h5path), _text(path, b.h5path, ORIGINAL)) == (
        " Spot 2  ", None, " Spot 2  ", None)
    assert win.rename_node(p, b, "Grain") == "" and win.rename_node(p, b, "Spot 2") == ""  # typed by hand
    assert (b.name, _text(path, b.h5path), _text(path, b.h5path, ORIGINAL)) == (" Spot 2  ", " Spot 2  ", None)
    assert _differences(path, reference) == (set(), set()) and not _kept_in_app()


# ---------------------------------------------------------------- when the file cannot be written
def test_a_read_only_file_keeps_the_name_in_the_app_only(app, win, tmp_path, boxes):
    from edspresso.core.metadata import node_entries
    copy = _copy(SPECTRA, tmp_path)
    os.chmod(copy, stat.S_IREAD)
    try:
        if os.access(copy, os.W_OK):
            pytest.skip("this user can write a read-only file")
        before = _sha256(copy)
        p = _open(win, app, copy)
        fld = next(f for _, f in p.iter_fields())
        an = fld.analyses[0]
        first, first_an = _text(copy, fld.h5path), _text(copy, an.h5path)
        assert win.rename_node(p, fld, "Glass A") == ""
        settle(app)
        assert boxes == [("information", NOT_WRITTEN)] and win.statusBar().currentMessage() == NOT_WRITTEN
        assert (fld.name, fld.stored_name, fld.original_name) == ("Glass A", first, None)
        item = win.navigator.item_of(p, fld)
        assert item.text(0) == "Glass A" and f"name in the file: {first}" in item.toolTip(0)
        assert an.label == f"Glass A / {first_an}" and an.spectrum.label == an.label
        names = {e.quantity: e.value for e in node_entries(fld) if e.quantity in NAME_ROWS}
        assert names == {"Name": first, "Name given in the app": "Glass A"}
        assert _sha256(copy) == before and len(_kept_in_app()) == 1
        # the handle was closed and opened again for the attempt: what was not read yet is read now
        for cached in ("spectrum", "quant"):
            an.__dict__.pop(cached, None)
        for cached in ("images", "image"):
            fld.__dict__.pop(cached, None)
        with h5py.File(copy, "r") as f:
            assert np.array_equal(an.spectrum.counts, f[an.h5path + "/SPC"][0]["SpectrumCounts"])
            assert np.array_equal(fld.image.data, f[fld.h5path + "/FOVIMAGE"][()])
        # said in a box once for the file, then in the status bar
        assert win.rename_node(p, an, "Matrix") == ""
        assert len(boxes) == 1 and win.statusBar().currentMessage() == NOT_WRITTEN and an.label == "Glass A / Matrix"
        # the file's own name again needs no write
        assert win.rename_node(p, an, None) == ""
        assert an.name == first_an and win.statusBar().currentMessage() == f"name from the file again: “{first_an}”"
        assert _sha256(copy) == before and len(_kept_in_app()) == 1
        # found again in the next session, from the settings
        win.close_file(p)
        settle(app)
        p2 = _open(win, app, copy)
        fld2 = p2.find(fld.h5path)
        assert (fld2.name, fld2.stored_name) == ("Glass A", first) and "Glass A" in _item_texts(win)
        assert _sha256(copy) == before
        # the file can be written again: renaming to the same name writes it, and the settings let go of it
        os.chmod(copy, stat.S_IREAD | stat.S_IWRITE)
        assert win.rename_node(p2, fld2, "Glass A") == ""
        assert win.statusBar().currentMessage() == f"now in the file: “Glass A” (original name “{first}” kept)"
        assert (_text(copy, fld.h5path), _text(copy, fld.h5path, ORIGINAL)) == ("Glass A", first)
        assert (fld2.name, fld2.stored_name, fld2.original_name) == ("Glass A", "Glass A", first)
        assert not _kept_in_app() and len(boxes) == 1
        assert _differences(copy, SPECTRA) == (set(), _names_of(fld.h5path))
    finally:
        os.chmod(copy, stat.S_IREAD | stat.S_IWRITE)


def _two_specimen_file(path: Path) -> Path:
    """A project tree as APEX names it by default: two specimens, each with a field 'Area 1' of two spots (groups
    and Name attributes only: no image, no spectrum)."""
    with h5py.File(path, "w") as f:
        def group(parent, key, gt):
            g = parent.create_group(key)
            g.attrs["GroupType"] = np.array([gt], dtype=np.int32)
            g.attrs["Name"] = key
            return g
        proj = group(f, "Proj", 0)
        for s in ("Sample 1", "Sample 2"):
            fld = group(group(proj, s, 1), "Area 1", 2)
            for a in ("Spot 1", "Spot 2"):
                group(fld, a, 3).attrs["SamplingRegionType"] = np.array([1], dtype=np.int32)
    return path


def test_an_item_without_a_name_attribute_is_renamed_in_the_app_only(app, win, tmp_path, boxes):
    path = _two_specimen_file(tmp_path / "two.edaxh5")
    with h5py.File(path, "r+") as f:
        del f["Proj/Sample 1/Area 1/Spot 1"].attrs["Name"]
        del f["Proj/Sample 2"].attrs["Name"]
        f["Proj/Sample 2"].attrs["Name"] = np.array(["Sample", "2"], dtype=h5py.string_dtype())  # not one string
    before = _sha256(path)
    p = _open(win, app, path)
    a, b = p.specimens[0].fields[0].analyses
    assert a.name == "Spot 1"  # the key of its group
    assert win.rename_node(p, a, "Grain") == ""
    assert boxes == [("information", "This item has no name of its own in the file: the name is kept in this app "
                                     "only.")]
    assert a.name == "Grain" and a.label == "Area 1 / Grain" and len(_kept_in_app()) == 1
    assert _text(path, a.h5path) is None and _sha256(path) == before  # no attribute made
    assert win.rename_node(p, p.specimens[1], "Batch 2") == ""
    assert p.specimens[1].name == "Batch 2" and len(_kept_in_app()) == 2 and _sha256(path) == before
    assert "not a single text in the file: the name is kept in this app only." in win.statusBar().currentMessage()
    assert win.rename_node(p, b, "Matrix") == ""  # its neighbour has a name: written
    assert (_text(path, b.h5path), _text(path, b.h5path, ORIGINAL)) == ("Matrix", "Spot 2") and len(boxes) == 1


def test_no_rename_while_a_job_still_reads_the_file(app, win, tmp_path, monkeypatch):
    copy = _copy(SPECTRA, tmp_path)
    p = _open(win, app, copy)
    fld = next(f for _, f in p.iter_fields())
    first, before = _text(copy, fld.h5path), _sha256(copy)
    win.jobs.wait(30)
    release, done = threading.Event(), []
    win.jobs.submit("reader", "reading", lambda progress, cancelled: release.wait(20), done.append)
    try:
        assert win.jobs.quiet(0.2) is False
        win.jobs.cancel("reader")  # a cancelled job's worker may still be reading
        assert win.jobs.quiet(0.2) is False
        win.jobs.cancel_all(0.05)  # the Cancel button of the status bar: it does not wait for the workers
        assert win.jobs.quiet(0.2) is False
        quiet = win.jobs.quiet
        with monkeypatch.context() as m:  # the window waits 5 s by default
            m.setattr(win.jobs, "quiet", lambda: quiet(0.2))
            why = win.rename_node(p, fld, "Glass A")
        assert "still reading" in why and fld.name == first and _sha256(copy) == before
    finally:
        release.set()
    assert win.jobs.quiet(10) is True
    assert win.rename_node(p, fld, "Glass A") == "" and _text(copy, fld.h5path) == "Glass A"


# ---------------------------------------------------------------- the views follow
def test_a_field_rename_reaches_panel_tabs_spectra_and_exports(app, win, tmp_path):
    from edspresso.export.metadata import write_analysis_json
    from edspresso.export.spectrum import write_spectrum_csv
    copy = _copy(MAPS, tmp_path)
    p = _open(win, app, copy)
    s, fld, man = next((s, f, a) for s, f, a in p.iter_analyses() if a.is_map)
    stored_field, stored_an = _text(copy, fld.h5path), _text(copy, man.h5path)
    assert fld.name == stored_field and man.name == stored_an
    mv = win.open_node(p, man, pin=True)
    win.jobs.wait(30)
    settle(app)
    mv.select_box(2, 6, 3, 9, wait=True)  # a spectrum summed before the rename
    region = mv.sel_spec
    where = region.label.split(", ", 1)[1]
    assert region.label == f"{stored_field} / {stored_an}, {where}"

    assert win.rename_node(p, fld, "  Glass A ") == ""
    settle(app)
    assert fld.name == "Glass A" and fld.original_name == stored_field
    assert (_text(copy, fld.h5path), _text(copy, fld.h5path, ORIGINAL)) == ("Glass A", stored_field)
    assert "Glass A" in _item_texts(win) and stored_field not in _item_texts(win)
    assert man.label == f"Glass A / {stored_an}"
    assert man.spectrum.label == man.label  # the stored spectrum, read before the rename
    assert region.label == f"Glass A / {stored_an}, {where}"  # the summed one
    assert mv.sel_what == where  # its place on the map is still read from the label
    i = win.docs.indexOf(mv)
    assert win.docs.tabBar().tabText(i) == man.label
    assert mv.figure_request().suggested_name.startswith("Glass A__")
    # exports: the label line of the CSV and the JSON sidecar, read back from disk
    csv_path = write_spectrum_csv(region, tmp_path / "region.csv")
    assert f"# label: Glass A / {stored_an}, {where}" in csv_path.read_text(encoding="utf-8")
    rec = json.loads(write_analysis_json(p, s, fld, man, tmp_path).read_text(encoding="utf-8"))
    names = {e["quantity"]: (e["value"], e["source"]) for e in rec["decoded"]["field"] if e["quantity"] in NAME_ROWS}
    assert names == {"Name": ("Glass A", "@Name"),
                     "Original name": (stored_field, f"@{ORIGINAL} (kept in the file by EDSPRESSO)")}
    assert [e["value"] for e in rec["decoded"]["analysis"] if e["quantity"] in NAME_ROWS] == [stored_an]
    assert (rec["raw"]["field"]["attrs"]["Name"], rec["raw"]["field"]["attrs"][ORIGINAL]) == ("Glass A", stored_field)
    # the map view opened before the rename still sums its cube from the file
    mv.select_box(1, 5, 2, 7, wait=True)
    with h5py.File(copy, "r") as f:
        direct = f[man.h5path + "/SPD"][1:5, 2:7].sum(axis=(0, 1), dtype=np.int64)
    assert np.array_equal(mv.sel_spec.counts, direct) and mv.sel_spec.label.startswith(f"Glass A / {stored_an}, ")
    # the file: nothing but the field's name
    assert _differences(copy, MAPS) == (set(), _names_of(fld.h5path)) and not _kept_in_app()

    # found again when the file is reopened: it is in the file
    win.close_file(p)
    settle(app)
    p2 = _open(win, app, copy)
    fld2 = p2.find(fld.h5path)
    man2 = p2.find(man.h5path)
    assert fld2.name == "Glass A" and man2.label == f"Glass A / {stored_an}" and man2.spectrum.label == man2.label
    assert "Glass A" in _item_texts(win)
    # and its original name again
    assert win.rename_node(p2, fld2, None) == ""
    assert fld2.name == stored_field and man2.label == f"{stored_field} / {stored_an}"
    assert man2.spectrum.label == man2.label and stored_field in _item_texts(win)
    win.close_file(p2)
    settle(app)
    p3 = _open(win, app, copy)
    assert p3.find(fld.h5path).name == stored_field
    assert _differences(copy, MAPS) == (set(), set())


def test_an_analysis_rename_follows_in_spectra_tabs_but_a_spectrum_s_own_name_stays(app, win, tmp_path):
    copy = _copy(SPECTRA, tmp_path)
    p = _open(win, app, copy)
    a, b = [x for _, _, x in p.iter_analyses() if x.spectrum is not None][:2]
    v = win.open_node(p, [a, b], pin=True)
    win.compare([a.spectrum, b.spectrum])
    cmp_view = win.current_view()
    settle(app)
    v.rename_entry(0, "Mine")  # the user's name of this spectrum in this tab
    old_b = b.label
    assert win.rename_node(p, b, "Spot on the crystal") == ""
    assert win.rename_node(p, a, "Matrix") == ""
    settle(app)
    assert (_text(copy, a.h5path), _text(copy, b.h5path)) == ("Matrix", "Spot on the crystal")
    assert b.label == old_b.rsplit(" / ", 1)[0] + " / Spot on the crystal"
    assert [e.label for e in v.entries] == ["Mine", b.label]
    assert [c.label for c in v.plot.curves()] == ["Mine", b.label]
    assert v.series.item(1, 0).text() == b.label
    assert [e.label for e in cmp_view.entries] == [a.label, b.label]  # that tab had the default names: both follow
    assert v.figure_request() is not None
    v.rename_entry(0, None)
    assert v.entries[0].label == a.label and a.label.endswith(" / Matrix")
    single = win.open_node(p, b, pin=True)
    assert single.title() == "Spot on the crystal"


def test_names_that_would_collide_or_break_a_label_are_refused(app, win, tmp_path):
    path = _two_specimen_file(tmp_path / "two.edaxh5")
    reference = _two_specimen_file(tmp_path / "reference.edaxh5")
    p = _open(win, app, path)
    s1, s2 = p.specimens
    f1, f2 = s1.fields[0], s2.fields[0]
    a, b = f1.analyses
    assert [s1.name, f1.name, f2.name, a.name, b.name] == ["Sample 1", "Area 1", "Area 1", "Spot 1", "Spot 2"]
    assert {"Sample 1", "Sample 2"} <= set(_item_texts(win))  # several specimens: each has its row
    why = win.rename_node(p, a, "SPOT_2")  # the same file name as its neighbour's on Windows and macOS
    assert why and "Spot 2" in why and a.name == "Spot 1"
    for bad in ("Glass A, polished", "left / right"):
        assert win.rename_node(p, a, bad) and a.name == "Spot 1"
    assert _differences(path, reference) == (set(), set())  # a refused name writes nothing
    assert win.rename_node(p, a, "Na2O/SiO2 = 0.5,annealed") == ""  # no separator of a label in it
    assert a.name == "Na2O/SiO2 = 0.5,annealed" and a.label == "Area 1 / Na2O/SiO2 = 0.5,annealed"
    assert win.rename_node(p, f2.analyses[0], "Spot 2")  # refused in its own field ...
    assert win.rename_node(p, f2.analyses[1], "Na2O/SiO2 = 0.5,annealed") == ""  # ... not across fields
    # the two fields the file names alike can be told apart; then the first name is taken
    assert win.rename_node(p, f1, "Glass A") == "" and [x.label for x in f1.analyses][1] == "Glass A / Spot 2"
    assert win.rename_node(p, f2, "glass a") and f2.name == "Area 1"
    assert win.rename_node(p, f2, "Glass B") == ""
    assert win.rename_node(p, s1, "Batch 12") == "" and win.rename_node(p, s2, "Batch 12")
    assert {"Batch 12", "Sample 2", "Glass A", "Glass B"} <= set(_item_texts(win))
    assert win.rename_node(p, a, "") == "" and a.name == "Spot 1"  # empty: its original name
    # the file: the names given, the first ones kept, scalar string attributes still scalar, every key as it was
    assert (_text(path, a.h5path), _text(path, a.h5path, ORIGINAL)) == ("Spot 1", None)
    assert (_text(path, s1.h5path), _text(path, s1.h5path, ORIGINAL)) == ("Batch 12", "Sample 1")
    assert [_text(path, n.h5path) for n in (f1, f2, s2)] == ["Glass A", "Glass B", "Sample 2"]
    renamed = (s1.h5path, f1.h5path, f2.h5path, f2.analyses[1].h5path)
    for h5path in renamed:
        assert _type(path, h5path) == _type(reference, h5path) == _type(path, h5path, ORIGINAL)
    assert _differences(path, reference) == (set(), _names_of(*renamed))
    assert f1.h5path == "/Proj/Sample 1/Area 1" and f2.h5path == "/Proj/Sample 2/Area 1"
    # a field renamed in the file still has its group's key: the labels follow its name when the file is reopened
    win.close_file(p)
    settle(app)
    p2 = _open(win, app, path)
    assert [x.label for x in p2.find(f1.h5path).analyses] == ["Glass A / Spot 1", "Glass A / Spot 2"]


def test_rename_from_the_panel_menu_and_f2(app, win, tmp_path, monkeypatch, boxes):
    copy = _copy(SPECTRA, tmp_path)
    p = _open(win, app, copy)
    fld = next(f for _, f in p.iter_fields())
    first = _text(copy, fld.h5path)
    item = win.navigator.item_of(p, fld)
    acts = {x.text(): x for x in win.navigator_menu(item).actions()}
    assert "Rename…\tF2" in acts and not acts["Original name"].isEnabled()
    assert "Not available" in acts["Original name"].toolTip() and "the file" in acts["Rename…\tF2"].toolTip()
    assert "Rename…\tF2" not in [x.text() for x in win.navigator_menu(win.navigator.item_of(p, p)).actions()]
    asked = []
    answers = iter([("bad / name", True), ("Glass B", True)])  # the first one is refused and asked again
    monkeypatch.setattr(QInputDialog, "getText",
                        lambda *a, **k: (asked.append((a[2], k.get("text"))), next(answers))[1])
    win.navigator.select(p, fld, open_now=False)
    assert win.navigator.rename_action.shortcut().toString() == "F2"
    win.navigator.rename_action.trigger()
    settle(app)
    assert [text for _, text in asked] == [first, "bad / name"] and [kind for kind, _ in boxes] == ["information"]
    assert "written into the file" in asked[0][0] and f"“{first}”" in asked[0][0]  # the dialog says what it does
    assert fld.name == "Glass B" and item.text(0) == "Glass B" and _text(copy, fld.h5path) == "Glass B"
    assert f"original name: {first}" in item.toolTip(0)
    back = {x.text(): x for x in win.navigator_menu(item).actions()}["Original name"]
    assert back.isEnabled() and first in back.toolTip()
    back.trigger()
    assert fld.name == first and item.text(0) == first and "original name" not in item.toolTip(0)
    assert (_text(copy, fld.h5path), _text(copy, fld.h5path, ORIGINAL)) == (first, None)


def test_field_view_outlines_and_whole_file_exports_follow(app, win, tmp_path):
    from edspresso import batch
    from edspresso.export.metadata import export_metadata
    copy = _copy(MAPS, tmp_path)
    p = _open(win, app, copy)
    fld = next(f for _, f, a in p.iter_analyses() if a.is_line)
    line = next(a for a in fld.analyses if a.is_line)
    fv = win.open_node(p, fld, pin=True)
    lv = win.open_node(p, line, pin=True)
    win.jobs.wait(30)
    settle(app)
    assert win.rename_node(p, line, "Traverse") == ""
    assert win.rename_node(p, fld, "Glass C") == ""
    settle(app)
    assert (_text(copy, line.h5path), _text(copy, fld.h5path)) == ("Traverse", "Glass C")
    assert "Traverse" in fv.by_name and "Traverse" in {s.analysis for s in fv.shapes}
    assert fv.title() == "Glass C" and fv.canvas.tiles["image"].spec.title.startswith("Glass C")
    assert lv.title() == "Glass C / Traverse"
    if fld.image is not None:
        assert lv.canvas.tiles["image"].spec.title.startswith("Glass C")
    # every whole-file export of the field lands in one folder, named after the field as shown
    out = tmp_path / "out"
    files = (batch.export_spectra(p, out, overlay=False) + batch.export_maps_and_lines(p, out)
             + export_metadata(p, out))
    mine = [f for f in files if "Traverse" in f.name]
    assert mine and {f.parent.name for f in mine} == {"Glass_C"}
    assert all(f.name.startswith("Glass_C__Traverse") for f in mine)
    assert (out / "Glass_C" / "Glass_C__Traverse.csv").is_file()
    assert _differences(copy, MAPS) == (set(), _names_of(line.h5path, fld.h5path))
