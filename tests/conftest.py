import json
import os
from pathlib import Path

import pytest
import tempfile

# Never read or write the user's real config folder (valence / style / window settings) from tests.
# Set at import time: session fixtures run before autouse ones.
os.environ["EDSPRESSO_CONFIG_DIR"] = tempfile.mkdtemp(prefix="edspresso_test_cfg_")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
_fonts = Path(os.environ.get("WINDIR", r"C:\Windows")) / "Fonts"
if os.name == "nt" and _fonts.is_dir():
    os.environ.setdefault("QT_QPA_FONTDIR", str(_fonts))  # offscreen has no font database of its own on Windows

# Real files are never in the repository: their paths (and values to check against an independent source) come from
# tests/local_paths.json (gitignored; see local_paths.example.json) or environment variables. Absent = tests skip.
_LOCAL_FILE = Path(__file__).with_name("local_paths.json")
LOCAL = json.loads(_LOCAL_FILE.read_text(encoding="utf-8")) if _LOCAL_FILE.is_file() else {}
REFERENCE = Path(os.environ.get("EDSPRESSO_REFERENCE_FILE") or LOCAL.get("reference_file") or "reference-file-not-set")


@pytest.fixture(scope="session")
def ref_path() -> Path:
    if not REFERENCE.is_file():
        pytest.skip(f"reference file not present: {REFERENCE}")
    return REFERENCE


@pytest.fixture(scope="session")
def project(ref_path):
    from edspresso.io import open_project
    p = open_project(ref_path)
    yield p
    p.close()


@pytest.fixture(scope="session")
def local_values() -> dict:
    """The gitignored tests/local_paths.json (paths and expected values of real files); {} when absent."""
    return LOCAL
