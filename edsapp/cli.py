"""Command line: `info`, `export`, `methods`, `gui`."""

from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path

from . import APP_NAME, __version__
from .core.checks import check_analysis, check_field
from .core.metadata import methods_text
from .export.metadata import export_metadata
from .export.paths import default_output_dir
from .io import open_project

log = logging.getLogger("edsapp")


def _setup_logging(verbose: bool) -> None:
    logging.basicConfig(level=logging.INFO if verbose else logging.WARNING,
                        format="%(levelname)s %(name)s: %(message)s", stream=sys.stderr)


def cmd_info(args) -> int:
    with open_project(args.file) as p:
        print(f"file: {p.path}")
        print(f"project: {p.name}  APEX {p.product_version}  created {p.timestamp} (instrument clock)")
        for s in p.specimens:
            print(f"specimen: {s.name}  ({len(s.fields)} fields)")
            for f in s.fields:
                ipr = f.ipr or {}
                print(f"  field {f.name!r}: image {f.image_shape} "
                      f"{(f.image_params or {}).get('DetectorLabel', b'').decode('latin-1')} "
                      f"{ipr.get('MicronsPerPixelX', float('nan')):.5f} x {ipr.get('MicronsPerPixelY', float('nan')):.5f} um/px, "
                      f"mag {ipr.get('Magnification')}x")
                for a in f.analyses:
                    sp = a.spectrum
                    line = f"    {a.name!r} [{a.kind}]"
                    if sp is not None:
                        line += (f" {sp.collect_time:%Y-%m-%d %H:%M:%S}  {sp.hv_kv:.1f} kV  WD {sp.wd_mm:.2f} mm  "
                                 f"LT {sp.live_time_s:.3f} s  {sp.count_rate_kcps:.2f} kcps  {sp.n_channels} ch x "
                                 f"{sp.ev_per_channel:g} eV  [{' '.join(sp.elements)}]")
                    print(line)
                    for fl in check_field(f) + check_analysis(a):
                        if fl.level != "info" or args.verbose:
                            print(f"      {fl.level.upper()}: {fl.message}")
            if p.extras or p.root_extras:
                print(f"unrecognised objects: {p.root_extras + p.extras}")
    return 0


def cmd_export(args) -> int:
    with open_project(args.file) as p:
        out = Path(args.out).resolve() if args.out else default_output_dir(p.path)
        print(f"output: {out}")
        written = []
        if args.all or args.metadata:
            written += export_metadata(p, out)
        if not written:
            print("nothing selected: use --metadata or --all")
            return 2
        for w in written:
            print(f"  wrote {w}")
    return 0


def cmd_methods(args) -> int:
    with open_project(args.file) as p:
        print(methods_text(p))
    return 0


def cmd_gui(args) -> int:
    from .gui.app import run
    return run(args.file)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog=APP_NAME, description="EDAX APEX .edaxh5 browser / exporter")
    ap.add_argument("--version", action="version", version=f"{APP_NAME} {__version__}")
    ap.add_argument("-v", "--verbose", action="store_true", help="log every read and write")
    sub = ap.add_subparsers(dest="cmd", required=True)

    p = sub.add_parser("info", help="print the project tree and key acquisition values")
    p.add_argument("file", type=Path)
    p.set_defaults(func=cmd_info)

    p = sub.add_parser("export", help="export metadata (more exports arrive with later phases)")
    p.add_argument("file", type=Path)
    p.add_argument("--out", type=Path, help="output folder (default: sibling processed/<file stem>)")
    p.add_argument("--all", action="store_true", help="everything available")
    p.add_argument("--metadata", action="store_true", help="per-analysis JSON + project summary CSV")
    p.set_defaults(func=cmd_export)

    p = sub.add_parser("methods", help="print an acquisition-conditions paragraph from file values only")
    p.add_argument("file", type=Path)
    p.set_defaults(func=cmd_methods)

    p = sub.add_parser("gui", help="open the desktop GUI")
    p.add_argument("file", type=Path, nargs="?")
    p.set_defaults(func=cmd_gui)

    args = ap.parse_args(argv)
    _setup_logging(args.verbose)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
