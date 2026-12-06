"""Stack 'before' over 'after' window grabs with a label strip, for GUI reviews.

Usage: py tools/compare_shots.py BEFORE_DIR AFTER_DIR OUT_DIR name1 [name2 ...]
"""

from __future__ import annotations

import sys
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont


def label(text: str, width: int) -> Image.Image:
    strip = Image.new("RGB", (width, 44), (24, 32, 51))
    d = ImageDraw.Draw(strip)
    try:
        font = ImageFont.truetype("segoeuib.ttf", 26)
    except OSError:
        font = ImageFont.load_default()
    d.text((14, 7), text, fill=(231, 237, 248), font=font)
    return strip


def main(before: Path, after: Path, out: Path, names: list[str]) -> int:
    out.mkdir(parents=True, exist_ok=True)
    for n in names:
        a, b = Image.open(before / f"{n}.png").convert("RGB"), Image.open(after / f"{n}.png").convert("RGB")
        w = max(a.width, b.width)
        a = a.resize((w, round(a.height * w / a.width))) if a.width != w else a
        b = b.resize((w, round(b.height * w / b.width))) if b.width != w else b
        img = Image.new("RGB", (w, 44 + a.height + 44 + b.height), (15, 22, 38))
        img.paste(label("BEFORE", w), (0, 0))
        img.paste(a, (0, 44))
        img.paste(label("AFTER", w), (0, 44 + a.height))
        img.paste(b, (0, 88 + a.height))
        f = out / f"compare_{n}.png"
        img.save(f, optimize=True)
        print(f"saved {f} {img.size}")
    return 0


if __name__ == "__main__":
    sys.exit(main(Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]), sys.argv[4:]))
