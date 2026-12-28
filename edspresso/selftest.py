"""Self-test of an installation: `edspresso --selftest [--platform offscreen|native] [--out FILE.json] [--no-gui]`.

Runs in the installed or frozen application itself, so a module, Qt plugin, compiled extension (xraylib) or data
file missing from a build shows up here and not on a colleague's computer. Every dynamically loaded path is
exercised: matplotlib picks its PDF / SVG backends by name inside savefig(), so every figure format is written.

The bundled samples `edspresso/data/selftest.edaxh5` and `selftest_maps.edaxh5` (real APEX layout and dtypes,
synthetic values; copies of tests/data/synthetic.edaxh5 and synthetic_maps.edaxh5, the second with a spectrum map and a
line scan) are opened read-only where they lie, inside the application, and their checksums are compared before and
after. Every output goes to a temporary folder (a space and an accent in its name on purpose), and the
config folder points there too: the user's settings and the application folder are never written.

Every check is named, timed and isolated: a failure is recorded with its traceback and the run goes on. The JSON
report holds ok, checks [{name, ok, seconds, detail}], platform, machine, qt_platform, cwd, python, versions and the
build provenance (edspresso/_build.json of a frozen build). Exit code 0 when every check passed, 1 otherwise.
"""

from __future__ import annotations

import contextlib
import hashlib
import io
import json
import os
import platform as _platform
import shutil
import sys
import tempfile
import time
import traceback
from pathlib import Path

SAMPLE = "selftest.edaxh5"
SAMPLE_MAPS = "selftest_maps.edaxh5"  # a spectrum map and a line scan


class _Runner:
    def __init__(self):
        self.results: list[dict] = []

    def check(self, name: str, fn):
        t0 = time.perf_counter()
        try:
            detail = fn()
            self.results.append({"name": name, "ok": True, "seconds": round(time.perf_counter() - t0, 3),
                                 "detail": "" if detail is None else str(detail)[:500]})
            _say(f"  ok    {name}  {'' if detail is None else str(detail)[:140]}")
            return detail
        except Exception as err:  # noqa: BLE001  every failure is recorded, none stops the run
            self.results.append({"name": name, "ok": False, "seconds": round(time.perf_counter() - t0, 3),
                                 "detail": f"{type(err).__name__}: {err}"[:500], "traceback": traceback.format_exc()})
            _say(f"  FAIL  {name}  {type(err).__name__}: {err}")
            return None

    @property
    def ok(self) -> bool:
        return all(r["ok"] for r in self.results)


def _say(text: str) -> None:
    """Progress line; a console that cannot encode a character (or no console at all) never stops the run."""
    if sys.stdout is None:
        return
    try:
        print(text, flush=True)
    except (UnicodeEncodeError, OSError, ValueError):
        with contextlib.suppress(OSError, ValueError):
            print(text.encode("ascii", "replace").decode("ascii"), flush=True)


def _sha256(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _tilde(text: str) -> str:
    """The home folder written as '~' (the report may be pasted into an e-mail or an issue)."""
    home = str(Path.home())
    if len(home.strip("\\/")) < 3:
        return text
    for h in sorted({home, home.replace("\\", "/")}, key=len, reverse=True):
        if os.path.normcase(text[:len(h)]) == os.path.normcase(h) and (len(text) == len(h) or text[len(h)] in "\\/"):
            return "~" + text[len(h):]
    return text


def _system_font_dir() -> str | None:
    """The system font folder, for Qt's offscreen platform (it has no font database of its own)."""
    if sys.platform == "win32":
        cands = [Path(os.environ.get("WINDIR", r"C:\Windows")) / "Fonts"]
    elif sys.platform == "darwin":
        cands = [Path("/System/Library/Fonts"), Path("/Library/Fonts")]
    else:
        cands = [Path("/usr/share/fonts/truetype/dejavu"), Path("/usr/share/fonts/dejavu"), Path("/usr/share/fonts/TTF")]
    for c in cands:
        try:
            if c.is_dir() and any(c.glob("*.tt[fc]")):
                return str(c)
        except OSError:
            continue
    return None


def build_info() -> dict:
    """edspresso/_build.json of a frozen build (version, git describe, commit, library versions); {} from source."""
    import edspresso
    try:
        return json.loads((Path(edspresso.__file__).resolve().parent / "_build.json").read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}


def _versions() -> dict:
    out = {}
    for mod in ("numpy", "scipy", "h5py", "matplotlib", "PySide6", "tifffile", "openpyxl", "xraylib"):
        try:
            m = __import__(mod)
            out[mod] = str(getattr(m, "__version__", "?"))
        except Exception as err:  # noqa: BLE001
            out[mod] = f"missing ({type(err).__name__})"
    with contextlib.suppress(Exception):
        from PySide6.QtCore import qVersion
        out["Qt"] = qVersion()
    return out


def run(out: Path | None = None, platform: str = "offscreen", gui: bool = True) -> int:
    """Run every check. Returns 0 when all passed, 1 otherwise; writes the JSON report to `out` when given."""
    from . import APP_NAME, __version__
    try:  # a hard crash (segmentation fault in a native library) then prints the Python stack of every thread
        import faulthandler
        if sys.stderr is not None:
            faulthandler.enable(all_threads=True)
    except (RuntimeError, OSError, ValueError, AttributeError):  # no usable stderr (windowed build): nothing to print to
        pass
    cwd = os.getcwd()  # '/' when macOS LaunchServices (Finder, `open`) started the app
    base = Path(tempfile.mkdtemp(prefix="edspresso selftest é ")).resolve()
    borrowed = {k: os.environ.get(k) for k in ("EDSPRESSO_CONFIG_DIR", "QT_QPA_PLATFORM", "QT_QPA_FONTDIR")}
    os.environ["EDSPRESSO_CONFIG_DIR"] = str(base / "config")
    from PySide6.QtWidgets import QApplication
    app_existed = QApplication.instance() is not None
    if not app_existed:  # the platform is chosen when the application is made
        if platform == "native":
            os.environ.pop("QT_QPA_PLATFORM", None)
        else:
            os.environ["QT_QPA_PLATFORM"] = "offscreen"
            fonts = _system_font_dir()
            if fonts and not os.environ.get("QT_QPA_FONTDIR"):
                os.environ["QT_QPA_FONTDIR"] = fonts
    r = _Runner()
    ctx: dict = {"base": base, "app_existed": app_existed, "platform": platform}
    build = build_info()
    _say(f"{APP_NAME} {__version__}{' (build ' + build['describe'] + ')' if build.get('describe') else ''} self-test "
         f"in {base}")
    import logging
    quiet = logging.NullHandler()  # the sample's deliberate oddities (an unknown dataset) are not news on the console
    logging.getLogger("edspresso").addHandler(quiet)
    try:
        _core_checks(r, ctx)
        if gui:
            _gui_checks(r, ctx)
    finally:
        logging.getLogger("edspresso").removeHandler(quiet)
        p = ctx.pop("project", None)
        if p is not None:
            with contextlib.suppress(Exception):
                p.close()
    summary = {
        "app": APP_NAME, "version": __version__, "ok": r.ok, "frozen": bool(getattr(sys, "frozen", False)),
        "python": sys.version.split()[0], "platform": _platform.platform(), "sys_platform": sys.platform,
        "machine": _platform.machine(), "qt_platform": ctx.get("qt_platform", ""), "requested_platform": platform,
        "cwd": _tilde(cwd), "folder": _tilde(str(base)), "executable": _tilde(sys.executable),
        "versions": _versions(), "build": build, "checks": r.results,
    }
    n_ok = sum(c["ok"] for c in r.results)
    _say(f"self-test {'PASSED' if r.ok else 'FAILED'}: {n_ok}/{len(r.results)} checks")
    for c in r.results:
        if not c["ok"]:
            _say(f"  failed: {c['name']}: {c['detail']}")
    if out is not None:
        out = Path(out)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(json.dumps(summary, indent=1, ensure_ascii=False), encoding="utf-8")
        _say(f"report written to {out}")
    for _ in range(3):
        shutil.rmtree(base, ignore_errors=True)
        if not base.exists():
            break
        time.sleep(0.3)
    for k, v in borrowed.items():  # an in-process run (the tests) gives the environment back
        if v is None:
            os.environ.pop(k, None)
        else:
            os.environ[k] = v
    return 0 if r.ok else 1


# ============================================================================ core (no Qt window)
def _core_checks(r: _Runner, ctx: dict) -> None:
    base: Path = ctx["base"]

    def imports():
        import h5py
        import matplotlib
        import numpy
        import openpyxl
        import PySide6
        import scipy
        import tifffile
        import xraylib
        import matplotlib.backends.backend_agg  # noqa: F401
        import matplotlib.backends.backend_pdf  # noqa: F401
        import matplotlib.backends.backend_svg  # noqa: F401
        import matplotlib.backends.backend_qtagg  # noqa: F401
        return (f"numpy {numpy.__version__}, scipy {scipy.__version__}, h5py {h5py.__version__} (HDF5 "
                f"{h5py.version.hdf5_version}), matplotlib {matplotlib.__version__}, PySide6 {PySide6.__version__}, "
                f"tifffile {tifffile.__version__}, openpyxl {openpyxl.__version__}, xraylib {xraylib.__version__}")
    r.check("imports a build must carry", imports)

    def package_data():
        from .config import package_data as pd
        from .core.quant import load_valences
        from .plot.style import load_rc
        names = ["edspresso.mplstyle", "oxide_valences.json", SAMPLE, SAMPLE_MAPS]
        missing = [n for n in names if not pd(n).is_file()]
        assert not missing, f"missing from the installation: {missing}"
        rc, files = load_rc()
        vals, vfiles = load_valences()
        assert rc.get("savefig.dpi") == 600, rc.get("savefig.dpi")
        ctx["sample"] = pd(SAMPLE)
        ctx["sha_before"] = _sha256(ctx["sample"])
        ctx["sample_maps"] = pd(SAMPLE_MAPS)
        ctx["sha_maps_before"] = _sha256(ctx["sample_maps"])
        return f"{len(names)} files; plot style {len(rc)} keys; {len(vals)} oxide valences"
    r.check("package data (plot style, oxide valences, sample file)", package_data)

    def xray_lines():
        # reference values (keV) to compare the bundled xraylib against, so a broken data table is caught:
        # Si Kα1 1.73998, Cu Kα1 8.04778, Fe K edge 7.112 (X-ray Data Booklet, LBNL, table 1-2 and 1-1)
        from .core import lines
        si = lines.line_by_label(14, "Kα")
        cu = lines.line_by_label(29, "Kα")
        fe = lines.line_by_label(26, "Kα")
        assert si is not None and abs(si.energy_kev - 1.740) < 0.002, si
        assert cu is not None and abs(cu.energy_kev - 8.048) < 0.002, cu
        assert fe is not None and abs(fe.edge_kev - 7.112) < 0.003, fe
        w = lines.atomic_weight(14)
        assert abs(w - 28.0855) < 0.01, w
        near = lines.nearest_lines(1.74, 20.0, 0.01)
        assert any(ln.z == 14 for ln, _d in near), near
        return (f"Si Kα {si.energy_kev:.4f}, Cu Kα {cu.energy_kev:.4f}, Fe K edge {fe.edge_kev:.4f} keV, "
                f"Si {w:.4f} g/mol; {lines.SOURCE.split(' (')[0]}")
    r.check("line energies through core/lines.py (xraylib)", xray_lines)

    def standards_quant():
        # a borosilicate glass written from its oxides; the K intensities its elements emit are computed with the
        # matrix correction, then quantified back with boron entered as not measured: the composition written
        # here must come back, and the boron share must be the one of the entered oxide
        from .core import composition as C
        from .core import lines, matrix
        from .core import standards as S
        kv, toa_deg = 20.0, 35.0
        oxides_wt = {"Na2O": 12.0, "Al2O3": 6.0, "SiO2": 61.0, "CaO": 5.0, "B2O3": 16.0}
        true: dict[int, float] = {}
        for formula, wt in oxides_wt.items():
            for z, f in lines.compound_mass_fractions(formula).items():
                true[z] = true.get(z, 0.0) + wt / 100.0 * f
        assert abs(sum(true.values()) - 1.0) < 1e-12, true
        k = {(z, "K"): true[z] * matrix.zaf(true, z, "K", kv, toa_deg).intensity
             / matrix.zaf({z: 1.0}, z, "K", kv, toa_deg).intensity for z in true if z != 5}
        got = S.quantify(k, {key: 1.0 for key in k}, kv, toa_deg,
                         fixed=C.fixed_fractions(C.parse_not_measured("B2O3 16")))
        worst = max(abs(got[z] / true[z] - 1.0) for z in true)
        assert set(got) == set(true) and worst < 1e-3, (got, true)
        return (f"{len(k)} K lines at {kv:g} kV, B2O3 entered as not measured: composition recovered within "
                f"{100 * worst:.3f} % of each element")
    r.check("standards quantification (matrix correction, compound entered as not measured)", standards_quant)

    def open_sample():
        from .io import open_project
        p = open_project(ctx["sample"])
        ctx["project"] = p
        mode = p._file.mode
        assert mode == "r", f"opened in mode {mode!r}, not read-only"
        fields = [f for _, f in p.iter_fields()]
        ans = [a for _, _, a in p.iter_analyses()]
        assert fields and ans, (len(fields), len(ans))
        return f"{p.name}: {len(p.specimens)} specimen(s), {len(fields)} fields, {len(ans)} analyses, mode {mode!r}"
    r.check("open the bundled sample read-only", open_sample)

    def read_data():
        import numpy as np
        p = ctx["project"]
        specs = [a.spectrum for _, _, a in p.iter_analyses() if a.spectrum is not None]
        assert specs, "no spectrum"
        sp = specs[0]
        assert sp.counts.shape == (sp.n_channels,) and sp.energy_kev.shape == sp.counts.shape
        assert np.all(np.diff(sp.energy_kev) > 0), "energy axis not increasing"
        quants = [a.quant for _, _, a in p.iter_analyses() if a.quant is not None]
        imgs = [f.image for _, f in p.iter_fields() if f.image is not None]
        assert imgs, "no image"
        im = imgs[0]
        assert im.data.ndim == 2 and im.pixel_um_x > 0, (im.data.shape, im.pixel_um_x)
        return (f"{len(specs)} spectra ({sp.n_channels} ch × {sp.ev_per_channel:g} eV, {int(sp.counts.sum())} counts in "
                f"the first), {len(quants)} quant results, {len(imgs)} images ({im.data.dtype} {im.data.shape}, "
                f"{im.pixel_um_x:.5g} µm/px)")
    r.check("read spectra, quant results and images", read_data)

    def checks_and_methods():
        from .core.checks import check_analysis, check_field
        from .core.metadata import methods_text
        p = ctx["project"]
        flags = [fl for _, f in p.iter_fields() for fl in check_field(f)]
        flags += [fl for _, _, a in p.iter_analyses() for fl in check_analysis(a)]
        text = methods_text(p)
        assert len(text) > 80, text
        levels = {lv: sum(fl.level == lv for fl in flags) for lv in ("error", "warning", "info")}
        return f"flags {levels}; methods text {len(text)} characters"
    r.check("plausibility checks and methods text", checks_and_methods)

    def cli_info():
        import logging
        from . import cli
        buf = io.StringIO()
        root = logging.getLogger()
        handlers = list(root.handlers)
        try:
            with contextlib.redirect_stdout(buf), contextlib.redirect_stderr(io.StringIO()):
                rc = cli.main(["info", str(ctx["sample"])])
        finally:  # cli.main configures logging for a console run: give the caller's logging back
            for h in [h for h in root.handlers if h not in handlers]:
                root.removeHandler(h)
        assert rc == 0, rc
        assert ctx["project"].name in buf.getvalue(), buf.getvalue()[:300]
        return f"`info` exit 0, {len(buf.getvalue().splitlines())} lines"
    r.check("command line `info`", cli_info)

    out = base / "exports é"

    def export_metadata_():
        from .export.metadata import export_metadata
        files = export_metadata(ctx["project"], out / "metadata")
        js = [f for f in files if Path(f).suffix == ".json"]
        assert js and all(json.loads(Path(f).read_text(encoding="utf-8")) for f in js)
        return f"{len(files)} files ({len(js)} JSON read back)"
    r.check("export metadata (JSON, summary CSV)", export_metadata_)

    def export_spectra():
        from . import batch
        from .export.spectrum import read_msa
        files = [Path(f) for f in batch.export_spectra(ctx["project"], out / "spectra")]
        kinds = {f.suffix for f in files}
        want = {".csv", ".msa", ".pdf", ".svg", ".png", ".json"}
        assert want <= kinds, f"missing {sorted(want - kinds)}"
        pdf = next(f for f in files if f.suffix == ".pdf")
        png = next(f for f in files if f.suffix == ".png")
        svg = next(f for f in files if f.suffix == ".svg")
        msa = next(f for f in files if f.suffix == ".msa")
        assert pdf.read_bytes()[:5] == b"%PDF-", pdf
        assert png.read_bytes()[:8] == b"\x89PNG\r\n\x1a\n", png
        assert b"<svg" in svg.read_bytes()[:2000], svg
        hdr, e, y = read_msa(msa)
        assert len(e) == len(y) > 0, (len(e), len(y))
        return f"{len(files)} files: {', '.join(sorted(kinds))}; MSA read back ({len(y)} points)"
    r.check("export spectra (CSV, MSA, PDF, SVG, PNG)", export_spectra)

    def export_quant():
        import openpyxl
        from . import batch
        files = [Path(f) for f in batch.export_quant(ctx["project"], out / "quant")]
        xl = next(f for f in files if f.suffix == ".xlsx")
        wb = openpyxl.load_workbook(xl, read_only=True)
        sheets = wb.sheetnames
        rows = sum(1 for _ in wb[sheets[0]].iter_rows())
        wb.close()
        assert rows > 1, rows
        return f"{xl.name}: sheets {sheets}, {rows} rows in the first; + {len(files) - 1} CSV"
    r.check("export quant tables (XLSX, CSV)", export_quant)

    def export_images():
        import numpy as np
        import tifffile
        from . import batch
        files = [Path(f) for f in batch.export_images(ctx["project"], out / "images")]
        tifs = [f for f in files if f.suffix == ".tif"]
        assert tifs and {".pdf", ".svg", ".png"} <= {f.suffix for f in files}, sorted({f.suffix for f in files})
        fld = next(f for _, f in ctx["project"].iter_fields() if f.image is not None)
        back = tifffile.imread(next(t for t in tifs if t.name.startswith(fld.name)))
        assert np.array_equal(back, fld.image.data), "the raw TIFF differs from the stored array"
        return f"{len(files)} files; raw TIFF identical to the stored {fld.image.data.dtype} {fld.image.data.shape} array"
    r.check("export images (raw TIFF read back, figure)", export_images)

    def maps_and_lines():
        import numpy as np
        import tifffile
        from .core.mapline import line_point_spectrum, map_region_spectrum
        from .export.mapline import export_line, export_map
        from .io import open_project
        p = open_project(ctx["sample_maps"])
        try:
            assert p._file.mode == "r", p._file.mode
            m_an = next(a for _, _, a in p.iter_analyses() if a.is_map)
            l_an = next(a for _, _, a in p.iter_analyses() if a.is_line)
            m, ln = m_an.map_data, l_an.line_data
            # the cube is an HDF5 array dtype (uint8[channels] per pixel): read it, recompute what APEX stored
            rec = m.window_maps([(e.start_channel, e.end_channel) for e in m.element_maps])
            assert all(np.array_equal(e.counts, x) for e, x in zip(m.element_maps, rec)), "element maps"
            assert np.array_equal(m.sum_spectrum_from_cube(), m_an.spectrum.counts[:m.n_channels]), "cube sum"
            box = map_region_spectrum(m_an, 1, 4, 2, 6)
            assert np.array_equal(box.counts, sum(m.pixel_spectrum(i, j) for i in range(1, 4) for j in range(2, 6)))
            assert all(np.array_equal(pr.counts, ln.window_profile(pr.start_channel, pr.end_channel))
                       for pr in ln.profiles), "line profiles"
            pt = line_point_spectrum(l_an, 3)
            assert np.array_equal(pt.counts, ln.spectra[3])
            files = export_map(m, out / "maps", "map") + export_line(ln, out / "maps", "line")
            from .export.paths import safe_name
            tif = out / "maps" / f"map_{safe_name(m.element_maps[0].label)}.tif"
            assert tif in [Path(f) for f in files], tif
            assert np.array_equal(tifffile.imread(tif), m.element_maps[0].counts), "element map TIFF differs"
            return (f"map {m.n_points} × {m.n_lines} px × {m.n_channels} ch: {len(m.element_maps)} element maps "
                    f"recomputed from the cube; line {ln.n_points} points, {len(ln.profiles)} profiles; "
                    f"{len(files)} files exported")
        finally:
            p.close()
    r.check("spectrum map and line scan (cube read, recomputed, exported)", maps_and_lines)

    def map_and_line_numbers():
        # scipy.stats and scipy.optimize are imported inside these functions: a build without them fails here
        from .core import homogeneity, profilefit
        from .io import open_project
        from .io.elements import atomic_number
        p = open_project(ctx["sample_maps"])
        try:
            m_an = next(a for _, _, a in p.iter_analyses() if a.is_map)
            l_an = next(a for _, _, a in p.iter_analyses() if a.is_line)
            wanted = [(atomic_number(e.element), e.family or None) for e in m_an.map_data.element_maps]
            res = homogeneity.map_homogeneity(m_an, wanted, [z for z, _ in wanted])
            assert res.elements and all(e.scales for e in res.elements), "no homogeneity test"
            ln = l_an.line_data
            half = ln.n_points // 2  # the sample line holds one sharp edge in each half
            pr = max(ln.profiles, key=lambda q: int(q.counts.sum()))
            fit = profilefit.fit_step_counts(ln.distance_um[:half], pr.counts[:half])
            assert fit.drawn, f"step fit of {pr.label}: {fit.status} {fit.reason}"
            st = profilefit.stretch_stats(pr.counts[:half], pr.counts[:half] ** 0.5)
            assert st.n == half and st.p_flat is not None, st
            return (f"homogeneity: {len(res.elements)} lines, {res.n_tests} tests; step fit of {pr.label}: "
                    f"{fit.status} at {fit.x0_um:.2f} µm; statistics of {st.n} points")
        finally:
            p.close()
    r.check("map homogeneity, step fit and statistics of a line profile", map_and_line_numbers)

    def sample_unchanged():
        assert _sha256(ctx["sample"]) == ctx["sha_before"], "the sample file changed"
        assert _sha256(ctx["sample_maps"]) == ctx["sha_maps_before"], "the map sample file changed"
        written = [p for p in base.rglob("*") if p.is_file()]
        return f"checksum unchanged; {len(written)} files written, all under the temporary folder"
    r.check("sample file unchanged, outputs only in the temporary folder", sample_unchanged)


# ============================================================================ GUI
def _gui_checks(r: _Runner, ctx: dict) -> None:
    errors: list[str] = []
    state: dict = {}
    hook = sys.excepthook

    def record(etype, value, tb):
        errors.append("".join(traceback.format_exception(etype, value, tb)))

    def guarded(fn):
        def run_():
            n0 = len(errors)
            res = fn()
            if "app" in state:
                for _ in range(3):
                    state["app"].processEvents()
            if len(errors) > n0:
                raise AssertionError("exception in a slot: " + errors[n0].strip().splitlines()[-1])
            return res
        return run_

    def window():
        from PySide6.QtGui import QGuiApplication

        from .gui.app import EdspressoApplication, create_app
        sys.excepthook = record
        app = create_app([f"{ctx['base'].name}"])
        state["app"] = app
        from .gui.main_window import MainWindow
        win = MainWindow()
        state["win"] = win
        if isinstance(app, EdspressoApplication):
            app.window = win
        win.resize(1300, 820)
        win.show()
        app.processEvents()
        ctx["qt_platform"] = QGuiApplication.platformName()
        if ctx["platform"] == "native" and not ctx["app_existed"]:
            assert ctx["qt_platform"] != "offscreen", "asked for the native platform, got offscreen"
        return f"Qt platform {ctx['qt_platform']}, window {win.width()} × {win.height()}"
    if r.check("application and main window", guarded(window)) is None:
        sys.excepthook = hook
        if "app" in state and not ctx["app_existed"]:
            _shutdown(state)
        return
    app, win = state["app"], state["win"]

    def settle():
        from PySide6.QtCore import QCoreApplication, QEvent
        for _ in range(3):
            app.processEvents()
            QCoreApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)

    def open_in_window():
        win.open_file(ctx["sample"])
        settle()
        assert win.project is not None and win.navigator.tree.topLevelItemCount() == 1
        view = win.current_view()
        return (f"project list: {win.navigator.tree.topLevelItem(0).text(0)}, first tab "
                f"'{view.title() if view else 'none'}'")
    r.check("open the sample in the window", guarded(open_in_window))

    def image_view():
        from .gui.views.field import FieldView
        p = win.projects[0]
        fld = next(f for _, f in p.iter_fields() if f.image_shape is not None)
        view = win.open_node(p, fld, pin=True)
        settle()
        assert isinstance(view, FieldView), type(view).__name__
        img = view.canvas.grab().toImage()
        colours = {img.pixel(x, y) for x in range(0, img.width(), max(1, img.width() // 40))
                   for y in range(0, img.height(), max(1, img.height() // 40))}
        assert len(colours) > 3, f"the image view looks blank ({len(colours)} colours)"
        return f"field {fld.name}: {len(colours)} colours sampled in the view"
    r.check("image view drawn", guarded(image_view))

    def spectrum_view():
        import numpy as np
        p = win.projects[0]
        ans = [a for _, _, a in p.iter_analyses() if a.spectrum is not None]
        view = win.open_node(p, ans[:2], pin=True)
        settle()
        drawn = view.plot.curves()
        assert len(drawn) == min(2, len(ans)), f"{len(drawn)} curves drawn"
        if view.norm == "none":
            assert np.array_equal(drawn[0].y, ans[0].spectrum.counts), "drawn counts differ from the stored spectrum"
        win.elements.set([14])
        settle()
        assert view.net.rowCount() >= 1, "no net-intensity row for a marked element"
        return f"{len(drawn)} spectra drawn, net intensity of Si listed"
    r.check("spectrum view drawn", guarded(spectrum_view))

    def map_and_line_views():
        import numpy as np
        win.open_file(ctx["sample_maps"])
        settle()
        p = win.projects[-1]
        man = next(a for _, _, a in p.iter_analyses() if a.is_map)
        lan = next(a for _, _, a in p.iter_analyses() if a.is_line)
        mv = win.open_node(p, man, pin=True)
        win.jobs.wait(30)
        settle()
        m = man.map_data
        for e in m.element_maps:
            ly = next(ly for ly in mv.layers if ly.key == f"stored:{e.label}")
            assert np.array_equal(ly.values, e.counts), f"layer {e.label} differs from the stored map"
        for mode in ("single", "rgb", "grid"):
            mv.set_mode(mode)
            settle()
        mv.select_box(0, 3, 0, 4, wait=True)
        settle()
        assert np.array_equal(mv.sel_spec.counts, m.region_spectrum(0, 3, 0, 4)), "box spectrum"
        lv = win.open_node(p, lan, pin=True)
        settle()
        lv.set_point(5)
        settle()
        assert "point 5" in lv.spec_point.label
        assert np.array_equal(lv.spec_point.counts, lan.line_data.spectra[5]), "point spectrum"
        return (f"map view: {len(mv.layers)} layers, stored maps drawn unchanged, a 3 × 4 px box summed; "
                f"line view: {len(lv.profiles)} profiles, point 5 spectrum")
    r.check("map and line views drawn", guarded(map_and_line_views))

    def file_open_event():
        from PySide6.QtGui import QFileOpenEvent

        from .gui.app import EdspressoApplication
        if not isinstance(app, EdspressoApplication):
            return "skipped: the QApplication was made before the self-test (tests), not by EDSPRESSO"
        sent = ctx["base"] / "sent by Finder é.edaxh5"
        shutil.copy2(ctx["sample"], sent)
        app.sendEvent(app, QFileOpenEvent(str(sent)))
        app.processEvents()
        assert win.project is not None and win.project.path == sent.resolve(), win.project and win.project.path
        return f"QFileOpenEvent opened '{sent.name}' in the running window"
    r.check("file sent by the system (Finder double-click, Dock drop)", guarded(file_open_event))

    def menus():
        from PySide6.QtGui import QAction

        from .gui.main_window import menu_actions
        from .gui.shortcuts import native_text
        # menus filled when shown are filled here first: macOS 26 shows them at start, the other systems on a click,
        # and an entry made then must have no role either
        for a in menu_actions(win.menuBar()):
            if a.menu() is not None:
                a.menu().aboutToShow.emit()
        acts = menu_actions(win.menuBar())
        assert win.act_quit.menuRole() == QAction.MenuRole.QuitRole, win.act_quit.menuRole()
        assert win.act_about.menuRole() == QAction.MenuRole.AboutRole, win.act_about.menuRole()
        moved = [a.text() for a in acts if a.menuRole() not in (QAction.MenuRole.NoRole, QAction.MenuRole.QuitRole,
                                                                 QAction.MenuRole.AboutRole)]
        assert not moved, f"menu entries macOS may move to the application menu: {moved}"
        text = win.shortcuts_text()
        if sys.platform == "darwin":
            assert "Ctrl" not in text and "⌘" in text, text
            assert "Ctrl" not in native_text("File > Open (Ctrl+O); Ctrl/Shift-click"), "native_text"
        return (f"Quit and About to the application menu, the other {len(acts) - 2} menu entries stay; "
                f"{len(text.splitlines())} shortcuts listed")
    r.check("menus: application-menu roles, shortcut names", guarded(menus))

    def settings_folder():
        from .config import user_dir
        from .gui.widgets import settings
        d = user_dir()
        assert str(d).startswith(str(ctx["base"])), d
        s = settings()
        s.setValue("selftest", 1)
        s.sync()
        assert (d / "gui.ini").is_file(), sorted(p.name for p in d.iterdir())
        return f"settings file in the temporary config folder ({d.name}/gui.ini)"
    r.check("settings file (isolated config folder)", guarded(settings_folder))

    def close():
        win.close()
        app.processEvents()
        if not ctx["app_existed"]:
            _shutdown(state)
            return "window closed, application shut down"
        win.deleteLater()
        app.processEvents()
        return "window closed"
    r.check("close and shut down", close)
    sys.excepthook = hook


def _shutdown(state: dict) -> None:
    from .gui.app import shutdown_app
    app, win = state.pop("app", None), state.pop("win", None)
    if app is not None:
        shutdown_app(app, win)
