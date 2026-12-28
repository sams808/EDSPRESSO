# -*- mode: python ; coding: utf-8 -*-
"""PyInstaller spec: onedir build on Windows (EDSPRESSO.exe windowed + console twin edspresso-cli.exe) and macOS
(EDSPRESSO.app). Modelled on AURORA's packaging/aurora.spec.

Run from the repo root in a CLEAN virtual environment (packaging/build_win.bat, packaging/build_mac.sh, build.yml):
    pyinstaller --noconfirm --clean packaging/edspresso.spec

One version source: packaging/specutil.py reads edspresso/__init__.py and gives the Windows version resource, the
macOS Info.plist (LSMinimumSystemVersion from packaging/min_macos.txt, the .edaxh5 document type) and the build
provenance (edspresso/_build.json in the bundle, reported by `--selftest`). The licences (LICENSE, the
THIRD_PARTY_LICENSES.txt of the bundled packages, packaging/LICENSES) go into edspresso/licenses in the bundle and,
on Windows, next to the executables.
"""
import os
import re
import shutil
import sys

sys.path.insert(0, SPECPATH)            # packaging/: specutil, third_party_licenses
import specutil                         # noqa: E402
import third_party_licenses             # noqa: E402

from PyInstaller.utils.hooks import collect_submodules  # noqa: E402

ROOT = str(specutil.ROOT)
VERSION = specutil.version()
ICON_WIN = os.path.join(ROOT, "branding", "edspresso.ico")
ICON_MAC = os.path.join(ROOT, "branding", "edspresso.icns")
LIC = os.path.join("edspresso", "licenses")
os.makedirs(workpath, exist_ok=True)
BUILD_JSON = str(specutil.write_build_json(os.path.join(workpath, "_build.json")))
print(f"EDSPRESSO {VERSION}: build {open(BUILD_JSON, encoding='utf-8').read()}")

datas = [
    (os.path.join(ROOT, "edspresso", "data"), os.path.join("edspresso", "data")),   # style, valences, sample, icon
    (BUILD_JSON, "edspresso"),
    (os.path.join(ROOT, "LICENSE"), LIC),
    (os.path.join(SPECPATH, "LICENSES", "*.txt"), os.path.join(LIC, "LICENSES")),
]
# numpy 2.x: frozen apps die on numpy._core._exceptions without the full submodule list (memory: pyinstaller-numpy24).
# numpy._pyinstaller (numpy's hook, listed by collect_submodules) would pull PyInstaller (GPL), setuptools, altgraph
# and pefile into the application: build tools, never used at run time.
# matplotlib loads its output backends by name inside savefig(): PDF and SVG must be named here (PNG comes with Agg).
# scipy is a declared dependency; the modules an EDS workflow reaches for are bundled so later code finds them.
NUMPY_BUILD_ONLY = ("numpy._pyinstaller",)
BUILD_TOOLS = ["PyInstaller", "setuptools", "pkg_resources", "_distutils_hack", "distutils", "altgraph", "pefile",
               "win32ctypes", "macholib", "pip", "wheel", *NUMPY_BUILD_ONLY]
def _runtime_numpy(name):   # no build hook, no test package (a filtered package is not imported to list its children)
    return not name.startswith(NUMPY_BUILD_ONLY) and "tests" not in name.split(".")


hiddenimports = (collect_submodules("numpy", filter=_runtime_numpy)
                 + ["matplotlib.backends.backend_agg", "matplotlib.backends.backend_pdf",
                    "matplotlib.backends.backend_svg", "matplotlib.backends.backend_qtagg",
                    "PIL.PngImagePlugin", "PIL.TiffImagePlugin",
                    "h5py.defs", "h5py.utils", "h5py.h5ac", "h5py._proxy",
                    "xraylib", "_xraylib", "xraylib_np",
                    "scipy.optimize", "scipy.signal", "scipy.ndimage", "scipy.interpolate", "scipy.special",
                    "scipy.stats"])

a = Analysis(
    [os.path.join(ROOT, "edspresso", "__main__.py")],
    pathex=[ROOT],
    binaries=[],
    datas=datas,
    hiddenimports=hiddenimports,
    hookspath=[],
    hooksconfig={"matplotlib": {"backends": ["Agg", "QtAgg", "pdf", "svg"]}},
    excludes=["tkinter", "_tkinter", "PyQt5", "PyQt6", "PySide2", "matplotlib.tests", "numpy.tests", "scipy.tests",
              "pandas", "IPython", "jupyter", "notebook", "pytest", "OpenGL", "pyqtgraph.opengl", "pyqtgraph.examples",
              "pyqtgraph.jupyter", "torch", "sklearn",
              "tensorflow", "cv2", *BUILD_TOOLS],
    noarchive=False,
)

# xraylib's compiled extension must be in the bundle (the self-test reads line energies through it)
xrl = [dest for dest, _src, _kind in a.binaries if os.path.basename(dest).startswith(("_xraylib", "xraylib_np"))]
print(f"EDSPRESSO {VERSION}: xraylib binaries {xrl}")
if not any(os.path.basename(d).startswith("_xraylib") for d in xrl):
    raise SystemExit("xraylib's compiled extension _xraylib is not in the bundle")

# THIRD_PARTY_LICENSES.txt of exactly the packages PyInstaller bundled
tops = {name.split(".")[0] for name, _src, _kind in a.pure}
tops |= {re.split(r"[\\/.]", dest)[0] for dest, _src, _kind in a.binaries}
BUNDLED = third_party_licenses.bundled_distributions(sorted(tops))
THIRD = str(third_party_licenses.write(os.path.join(workpath, "THIRD_PARTY_LICENSES.txt"), only=BUNDLED, version=VERSION))
print(f"EDSPRESSO {VERSION}: licences of {len(BUNDLED)} bundled distributions: {', '.join(sorted(BUNDLED))}")
licence_toc = [(os.path.join(LIC, "THIRD_PARTY_LICENSES.txt"), THIRD, "DATA")]

pyz = PYZ(a.pure)

exe = EXE(
    pyz, a.scripts, [],
    exclude_binaries=True,
    name="EDSPRESSO",
    debug=False,
    strip=False,
    upx=False,
    console=False,
    icon=ICON_WIN if sys.platform == "win32" else ICON_MAC,
    version=specutil.version_info("EDSPRESSO.exe") if sys.platform == "win32" else None,
)
cli = None
if sys.platform == "win32":
    # console twin for the headless commands (edspresso-cli info / export / --selftest): output and exit code in a
    # terminal. On macOS the binary inside the .app prints to the terminal already.
    cli = EXE(pyz, a.scripts, [], exclude_binaries=True, name="edspresso-cli", debug=False, strip=False, upx=False,
              console=True, icon=ICON_WIN, version=specutil.version_info("edspresso-cli.exe"))
coll = COLLECT(exe, *([cli] if cli is not None else []), a.binaries, a.datas + licence_toc, strip=False, upx=False,
               name="EDSPRESSO")

if sys.platform == "win32":
    # the licences next to the executables too (the zip and the installed folder show them at the top level)
    out = os.path.join(DISTPATH, "EDSPRESSO")
    for src in (os.path.join(ROOT, "LICENSE"), THIRD):
        shutil.copy2(src, out)
    shutil.copytree(os.path.join(SPECPATH, "LICENSES"), os.path.join(out, "LICENSES"), dirs_exist_ok=True)

if sys.platform == "darwin":
    plist = specutil.plist(VERSION)
    print(f"EDSPRESSO {VERSION}: LSMinimumSystemVersion {plist['LSMinimumSystemVersion']} (packaging/min_macos.txt)")
    app = BUNDLE(coll, name="EDSPRESSO.app", icon=ICON_MAC, bundle_identifier=specutil.BUNDLE_ID, version=VERSION,
                 info_plist=plist)
