"""packaging/: one version source, the Info.plist (minimum macOS, .edaxh5 document type), the pins, the installers'
consistency. No PyInstaller needed."""

import importlib.util
import re
import struct
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PKG = ROOT / "packaging"


def _load(name):
    spec = importlib.util.spec_from_file_location(name, PKG / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


specutil = _load("specutil")


def test_one_version_source():
    import edspresso
    assert specutil.version() == edspresso.__version__
    assert specutil.version_tuple("1.2.3rc1") == (1, 2, 3, 0)
    for f in ("edspresso.iss", "build_win.bat", "build_mac.sh", "make_dmg.sh", "install_mac.sh"):
        assert edspresso.__version__ not in re.findall(r"\d+\.\d+\.\d+", (PKG / f).read_text(encoding="utf-8")), f


def test_plist_document_type_and_minimum_macos():
    pl = specutil.plist()
    assert pl["CFBundleIdentifier"] == "edu.wsu.edspresso"
    assert pl["LSMinimumSystemVersion"] == (PKG / "min_macos.txt").read_text().strip() == "15.0"
    uti = pl["UTImportedTypeDeclarations"][0]
    assert uti["UTTypeTagSpecification"]["public.filename-extension"] == ["edaxh5"]
    doc = pl["CFBundleDocumentTypes"][0]
    assert doc["LSItemContentTypes"] == [uti["UTTypeIdentifier"]] and doc["CFBundleTypeRole"] == "Viewer"


def test_install_script_minimum_matches():
    text = (PKG / "install_mac.sh").read_text(encoding="utf-8")
    major = (PKG / "min_macos.txt").read_text().strip().split(".")[0]
    assert re.search(rf"^MIN_MACOS={major}\b", text, re.M)
    assert "\r\n" not in text  # bash on a Mac refuses CRLF scripts
    assert "xattr -dr com.apple.quarantine" in text and "hw.optional.arm64" in text


def test_pins():
    pins = (PKG / "constraints.txt").read_text(encoding="utf-8")
    assert re.search(r"^PySide6==6\.11\.3$", pins, re.M)
    for dist in ("numpy", "h5py", "matplotlib", "xraylib", "tifffile", "openpyxl", "scipy", "pyinstaller"):
        assert re.search(rf"^{dist}==\S+", pins, re.M | re.I), dist


def test_inno_script():
    iss = (PKG / "edspresso.iss").read_text(encoding="utf-8")
    assert "PrivilegesRequired=lowest" in iss
    assert "{{64078C50-C1A6-42F1-96ED-15BF04100B16}" in iss  # EDSPRESSO's own AppId, never AURORA's
    assert "E4B9D82B" not in iss
    assert re.search(r'Name: "assoc";.*Flags: unchecked', iss)


def test_macos_minos_reads_a_build_version_command():
    minos = _load("macos_minos")
    # a thin arm64 Mach-O header with one LC_BUILD_VERSION (platform macOS, minos 15.0, sdk 15.2)
    lc = struct.pack("<IIIIII", 0x32, 24, 1, (15 << 16), (15 << 16) | (2 << 8), 0)
    head = struct.pack("<IiiIIII", 0xFEEDFACF, 0x0100000C, 0, 2, 1, len(lc), 0) + b"\0" * 4 + lc
    imgs = minos.parse(head)
    assert imgs == [{"arch": "arm64", "minos": (15, 0, 0), "sdk": (15, 2, 0)}]


def test_icons_exist():
    for f in ("branding/edspresso.ico", "branding/edspresso.icns", "branding/edspresso.png",
              "edspresso/data/edspresso_256.png"):
        assert (ROOT / f).stat().st_size > 1000, f
