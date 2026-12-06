"""User configuration locations. Package defaults live in edspresso/data; user files override them."""

from __future__ import annotations

import json
import os
import sys
from importlib import resources
from pathlib import Path

from . import APP_NAME


def user_dir() -> Path:
    """The user's config folder: EDSPRESSO_CONFIG_DIR when set, else %APPDATA%\\edspresso (Windows),
    ~/Library/Application Support/edspresso (macOS), $XDG_CONFIG_HOME/edspresso or ~/.config/edspresso (Linux)."""
    base = os.environ.get("EDSPRESSO_CONFIG_DIR")
    if base:
        return Path(base)
    if sys.platform == "win32":
        return Path(os.environ.get("APPDATA", Path.home())) / APP_NAME.lower()
    if sys.platform == "darwin":
        return Path.home() / "Library" / "Application Support" / APP_NAME.lower()
    return Path(os.environ.get("XDG_CONFIG_HOME") or Path.home() / ".config") / APP_NAME.lower()


def package_data(name: str) -> Path:
    return Path(str(resources.files("edspresso") / "data" / name))


def load_json_with_override(name: str) -> tuple[dict, list[str]]:
    """Package default updated by the user's file of the same name. Returns (data, files used)."""
    used = [package_data(name)]
    data = json.loads(used[0].read_text(encoding="utf-8"))
    user = user_dir() / name
    if user.is_file():
        data.update(json.loads(user.read_text(encoding="utf-8")))
        used.append(user)
    return data, [str(u) for u in used]
