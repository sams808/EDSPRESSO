"""Names the user gives to the specimens, fields and analyses of a file (Project panel: Rename…, F2).

A rename is written into the .edaxh5 file by `io/rename.py`: the attribute Name of the item's group, and nothing
else; the first time, the name as stored is kept in the attribute EDSPRESSO_OriginalName (`Node.original_name`),
and the item's original name puts it back. When the file cannot be written (read-only, open in another program,
item without a Name attribute) it is left as it was and the name is kept in gui.ini (config folder) instead, one
key per item, names/<sha1 of "<file path>::<HDF5 path>">, put back on the tree when the file is opened again.
`Node.name` is the name shown (tabs, legends, export titles and file names follow it), `Node.stored_name` the one
in the file; the metadata exports record both, and the original name.
"""

from __future__ import annotations

import hashlib
import logging
from dataclasses import dataclass

from ..export.paths import safe_name
from ..io import rename as file_rename
from ..io.model import Analysis, Field, Project, Specimen
from .widgets import settings

log = logging.getLogger("edspresso.gui")
# '<field> / <analysis>, <region>': a spectrum's label is cut at these to show its parts
SEPARATORS = (" / ", ", ")


@dataclass
class Renamed:
    changes: list[tuple[str, str, str]]  # (source prefix, old label, new label) of the analyses relabelled
    message: str  # what was done, for the status bar
    in_file: bool = True  # False: the file could not be written, the name is kept in the app only
    error: str = ""  # the file differs from what the rename should have left (io/rename.Unexpected)


def _key(project: Project, node) -> str:
    return "names/" + hashlib.sha1(f"{project.path}::{node.h5path}".encode("utf-8")).hexdigest()[:20]


def apply(project: Project) -> int:
    """Put the names kept in the app (the file could not be written then) back on a file just opened; returns how
    many."""
    st = settings()
    n = 0
    for s in project.specimens:
        for node in (s, *s.fields, *(a for f in s.fields for a in f.analyses)):
            given = st.value(_key(project, node))
            if given and str(given) != node.stored_name:
                file_rename.show_name(node, str(given))
                n += 1
    if n:
        log.info("%s: %d name(s) kept in the app put back (not in the file)", project.path, n)
    return n


def _same_level(project: Project, node) -> list:
    """The items whose exports share a folder or a file-name stem with this one's."""
    if isinstance(node, Specimen):
        return list(project.specimens)
    if isinstance(node, Field):  # one export folder per field name, whatever the specimen
        return [f for _, f in project.iter_fields()]
    return next((list(f.analyses) for _, f in project.iter_fields() if any(a is node for a in f.analyses)), [])


def problem(project: Project, node, name: str) -> str:
    """Why the item cannot take this name, in words for the user ("" when it can)."""
    for sep in SEPARATORS:
        if sep in name:
            return (f"A name cannot hold “{sep}” (with its space): it separates the parts of a spectrum's name, "
                    f"field / analysis, region.")
    stem = safe_name(name).casefold()
    other = next((n for n in _same_level(project, node) if n is not node and safe_name(n.name).casefold() == stem),
                 None)
    if other is not None:
        return (f"“{other.name}” has this name already (or one that gives the same file name): their exports would "
                f"overwrite each other. Choose another name.")
    return file_rename.unstorable(project, node, name)


def rename(project: Project, node, name: str | None) -> Renamed:
    """Rename a specimen, a field or an analysis (None or empty: its original name again): in the file, or in the
    app only when the file cannot be written. `Renamed.changes` lists every analysis whose label changed: `relabel`
    carries it to the spectra made from them earlier. Call it with no background job reading the file."""
    name = (name or "").strip() or node.original_name or node.stored_name
    affected = [node] if isinstance(node, Analysis) else list(node.analyses) if isinstance(node, Field) else []
    before = [a.label for a in affected]
    shown, in_file_before = node.name, node.stored_name
    why_not = error = ""
    try:
        file_rename.write_name(project, node, name)
        name = node.stored_name  # as written: an original name goes back as it was stored, edge blanks included
    except file_rename.NotWritten as exc:
        why_not = str(exc)
    except file_rename.Unexpected as exc:
        error = str(exc)
        name = node.stored_name  # what the file holds now
    in_file = name == node.stored_name  # read again from the file by write_name
    st = settings()
    if in_file:
        st.remove(_key(project, node))
    else:
        st.setValue(_key(project, node), name)
        log.info("%s: %s named %r in the app only (name in the file: %r)", project.path, node.h5path, name,
                 node.stored_name)
    kept = node.original_name
    message = (f"{why_not}: the name is kept in this app only." if not in_file
               else f"name from the file again: “{name}”" if name == in_file_before
               else f"original name again in the file: “{name}”" if kept is None
               else f"now in the file: “{name}” (original name “{kept}” kept)" if name == shown
               else f"renamed in the file: “{shown}” is now “{name}” (original name "
                    + ("kept)" if kept == shown else f"“{kept}” kept)"))
    file_rename.show_name(node, name)
    changes = [(f"{project.path}::{a.h5path}/", old, a.label) for a, old in zip(affected, before) if a.label != old]
    for a in affected:
        sp = a.__dict__.get("spectrum")  # the stored spectrum when it was read already (cached): no file read here
        if sp is not None:
            relabel(sp, changes)
    return Renamed(changes, message, in_file, error)


def relabel(spectrum, changes: list[tuple[str, str, str]]) -> bool:
    """Carry a rename to a spectrum read or summed before it (its label starts with its analysis's label); True when
    the label changed. The source tells which analysis a spectrum comes from, never its label."""
    for prefix, old, new in changes:
        if str(spectrum.source).startswith(prefix) and (spectrum.label == old or spectrum.label.startswith(old + ", ")):
            spectrum.label = new + spectrum.label[len(old):]
            return True
    return False
