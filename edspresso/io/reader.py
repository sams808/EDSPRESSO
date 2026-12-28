"""open_project(path) -> Project. Read-only; logs the resolved path and what it found.

The only write to a file is a rename of one of its items: io/rename.py."""

from __future__ import annotations

import logging
from pathlib import Path

import h5py

from .h5util import read_attrs
from .model import Analysis, Field, Project, Specimen, name_text

log = logging.getLogger("edspresso.io")

GT_PROJECT, GT_SPECIMEN, GT_FIELD, GT_ANALYSIS = 0, 1, 2, 3


def _gt(obj) -> int | None:
    if not isinstance(obj, h5py.Group) or "GroupType" not in obj.attrs:
        return None
    return int(obj.attrs["GroupType"].reshape(-1)[0])


def _children(group: h5py.Group, want_gt: int, known: tuple[str, ...] = ()):
    """Split children into groups of GroupType `want_gt` and everything else (extras)."""
    matched, extras = [], []
    for key in group.keys():
        link = group.get(key, getlink=True)
        if isinstance(link, (h5py.SoftLink, h5py.ExternalLink)):
            extras.append(f"{group.name}/{key}")
            continue
        obj = group[key]
        if _gt(obj) == want_gt:
            matched.append(obj)
        elif key not in known:
            extras.append(obj.name)
    return matched, extras


def open_project(path: str | Path) -> Project:
    path = Path(path).resolve()
    if not path.is_file():
        raise FileNotFoundError(path)
    f = h5py.File(path, "r")  # read-only, always
    log.info("opened %s (%d bytes) read-only", path, path.stat().st_size)
    try:
        projects, root_extras = _children(f, GT_PROJECT)
        if not projects:
            raise ValueError(f"{path}: no group with GroupType 0 (project) at the root; not an APEX .edaxh5?")
        if len(projects) > 1:
            log.warning("%s: %d project groups at the root; using %s, others listed as extras",
                        path, len(projects), projects[0].name)
            root_extras += [p.name for p in projects[1:]]
        pg = projects[0]
        specs, p_extras = _children(pg, GT_SPECIMEN)
        pa = read_attrs(pg)
        project = Project(name=name_text(pa.get("Name", pg.name.strip("/"))),
                          h5path=pg.name, attrs=pa, _file=f, extras=p_extras,
                          path=path, root_extras=root_extras)
        for sg in specs:
            fields, s_extras = _children(sg, GT_FIELD)
            spec = Specimen(name=name_text(read_attrs(sg).get("Name", sg.name.rsplit("/", 1)[-1])), h5path=sg.name,
                            attrs=read_attrs(sg), _file=f, extras=s_extras)
            for fg in fields:
                ans, f_extras = _children(fg, GT_ANALYSIS, Field.KNOWN)
                fa = read_attrs(fg)
                f_key = fg.name.rsplit("/", 1)[-1]
                fld = Field(name=name_text(fa.get("Name", f_key)), h5path=fg.name, attrs=fa,
                            _file=f, extras=f_extras)
                for ag in ans:
                    aa = read_attrs(ag)
                    a_extras = [ag[k].name for k in ag.keys() if k not in Analysis.KNOWN]
                    fld.analyses.append(Analysis(name=name_text(aa.get("Name", ag.name.rsplit("/", 1)[-1])),
                                                 h5path=ag.name, attrs=aa, _file=f, extras=a_extras,
                                                 # a field renamed in the file keeps its group key: labels follow Name
                                                 field_name=None if fld.name == f_key else fld.name))
                spec.fields.append(fld)
            project.specimens.append(spec)
    except Exception:
        f.close()
        raise
    n_f = sum(len(s.fields) for s in project.specimens)
    n_a = sum(len(fl.analyses) for s in project.specimens for fl in s.fields)
    log.info("project %r: %d specimen(s), %d field(s), %d analysis(es), APEX %s",
             project.name, len(project.specimens), n_f, n_a, project.product_version)
    extras = project.root_extras + project.extras + [e for s in project.specimens for e in s.extras] + \
        [e for _, fl in project.iter_fields() for e in fl.extras] + \
        [e for _, _, a in project.iter_analyses() for e in a.extras]
    if extras:
        log.warning("unrecognised HDF5 objects (shown in the raw view): %s", extras)
    return project
