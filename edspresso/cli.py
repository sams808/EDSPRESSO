"""Command line: `info`, `export`, `methods`, `standards`, `gui`."""

from __future__ import annotations

import argparse
import json
import logging
import os
import sys
from pathlib import Path

from . import APP_NAME, __version__, batch
from .core.checks import check_analysis, check_field
from .core.composition import edax_list_flags
from .core.metadata import methods_text
from .export.metadata import export_metadata
from .export.paths import default_output_dir
from .io import open_project

log = logging.getLogger("edspresso")


def _setup_logging(verbose: bool) -> None:
    logging.basicConfig(level=logging.INFO if verbose else logging.WARNING,
                        format="%(levelname)s %(name)s: %(message)s", stream=sys.stderr)
    logging.getLogger("fontTools").setLevel(logging.WARNING)  # PDF font subsetting chatter


def cmd_info(args) -> int:
    with open_project(args.file) as p:
        print(f"file: {p.path}")
        print(f"project: {p.name}  APEX {p.product_version}  created {p.timestamp} (instrument clock, US Pacific, ±5 min)")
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
                    if a.is_map:
                        m = a.map_data
                        line += (f" {m.n_points} x {m.n_lines} px x {m.n_channels} ch, {m.pixel_um_x:.4f} um/px, "
                                 f"{m.n_frames} frames x {m.dwell_us:g} us, {len(m.element_maps)} element maps, "
                                 f"{len(m.phases)} phases\n     ")
                    elif a.is_line:
                        ln = a.line_data
                        line += (f" {ln.n_points} points x {ln.n_channels} ch over {ln.length_um:.3f} um, "
                                 f"dwell {ln.dwell_s:g} s, {len(ln.profiles)} profiles\n     ")
                    if sp is not None:
                        line += (f" {sp.collect_time:%Y-%m-%d %H:%M:%S}  {sp.hv_kv:.1f} kV  WD {sp.wd_mm:.2f} mm  "
                                 f"LT {sp.live_time_s:.3f} s  "
                                 f"{f'{sp.count_rate_kcps:.2f} kcps' if sp.count_rate_kcps else 'count rate not recorded'}"
                                 f"  {sp.n_channels} ch x "
                                 f"{sp.ev_per_channel:g} eV  [{' '.join(sp.elements)}]")
                    print(line)
                    for fl in check_field(f) + check_analysis(a) + edax_list_flags(a):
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
        if args.all or args.spectra:
            written += batch.export_spectra(p, out)
        if args.all or args.quant:
            written += batch.export_quant(p, out)
        if args.all or args.images:
            written += batch.export_images(p, out)
        if args.all or args.maps:
            written += batch.export_maps_and_lines(p, out, cube_npy=args.cube)
        if args.roi:
            pairs = [tuple(r.split("/", 1)) for r in (args.ratio or [])]
            nominal = batch.read_nominal(args.nominal) if args.nominal else None
            groups = {g: [g] for g in args.groups.split(",")} if args.groups else None
            written += batch.export_rois(p, out, [r.strip() for r in args.roi.split(",")], pairs, nominal, groups,
                                         xlabel=args.xlabel)
        elif args.ratio:
            print("--ratio needs --roi with both elements")
            return 2
        if not written:
            print("nothing selected: use --metadata, --spectra, --quant, --images, --maps, --roi or --all")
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


def cmd_standards(args) -> int:
    from .core import standards as S
    if args.action == "show":
        try:
            libs = S.load_libraries()
        except (ValueError, KeyError, TypeError, OSError) as exc:
            print(f"standards library not readable ({S.library_path()}): {exc}")
            return 1
        if not libs:
            print(f"no standards library ({S.library_path()})")
            return 1
        print(f"{S.library_path()}\n")
        if args.kv is not None:  # the references the Composition tab uses at that beam energy
            print(S.table(S.library_at(args.kv, libs)))
            return 0
        print("\n\n".join(S.table(lib) for lib in libs))
        return 0
    if args.spec is None:
        print("standards build: give the spec file (JSON, see docs/STANDARDS.md)")
        return 2
    try:
        lib, rows = S.build(args.spec)
    except (ValueError, OSError) as exc:  # a spec that cannot be read or used: say why, no traceback
        print(f"standards build: {exc}")
        return 2
    print(S.table(lib))
    if not lib.refs:
        print("\nno usable spectrum: nothing written (the reasons are in the 'skipped' list above)")
        return 1
    libs = [x for x in S.load_libraries(args.out) if abs(x.kv - lib.kv) > 0.1] + [lib]
    path = S.save_libraries(sorted(libs, key=lambda x: x.kv), args.out)
    rows_path = path.with_name(path.stem + f"_{lib.kv:g}kV_spectra.json")
    rows_path.write_text(json.dumps(rows, indent=1, default=float), encoding="utf-8")
    print(f"\nwrote {path} ({lib.kv:g} kV replaced or added) and {rows_path} (one row per spectrum and element)")
    return 0


COMMANDS = ("info", "export", "methods", "gui", "standards")


def _as_gui_args(argv: list[str]) -> list[str]:
    """No command means the GUI (a double-clicked app); a lone .edaxh5 path means `gui PATH` (Windows 'Open with',
    a file association). macOS LaunchServices may add a '-psn_…' argument: dropped."""
    argv = [a for a in argv if not a.startswith("-psn_")]
    if not argv:
        return ["gui"]
    if argv[0] not in COMMANDS and not argv[0].startswith("-") and argv[0].lower().endswith(".edaxh5"):
        return ["gui", *argv]
    return argv


def main(argv: list[str] | None = None) -> int:
    for name in ("stdout", "stderr"):  # a windowed frozen app has no console: print() must not fail
        if getattr(sys, name) is None:
            setattr(sys, name, open(os.devnull, "w", encoding="utf-8"))
        elif hasattr(getattr(sys, name), "reconfigure"):
            # a console or pipe in a legacy code page (cp1252) cannot encode "Kα": escape such characters, never crash
            getattr(sys, name).reconfigure(errors="backslashreplace")
    argv = list(sys.argv[1:] if argv is None else argv)
    if "--selftest" in argv:
        return _selftest(argv)
    argv = _as_gui_args(argv)
    ap = argparse.ArgumentParser(prog=APP_NAME.lower(), description="EDAX APEX .edaxh5 browser / exporter",
                                 epilog="--selftest [--platform offscreen|native] [--out FILE.json]: check this "
                                        "installation (exit code 0 = every check passed)")
    ap.add_argument("--version", action="version", version=f"{APP_NAME} {__version__}")
    ap.add_argument("-v", "--verbose", action="store_true", help="log every read and write")
    sub = ap.add_subparsers(dest="cmd", required=True)

    p = sub.add_parser("info", help="print the project tree and key acquisition values")
    p.add_argument("file", type=Path)
    p.set_defaults(func=cmd_info)

    p = sub.add_parser("export", help="export metadata, spectra, quant tables, images, ROI tables and ratio plots")
    p.add_argument("file", type=Path)
    p.add_argument("--out", type=Path, help="output folder (default: sibling processed/<file stem>)")
    p.add_argument("--all", action="store_true", help="metadata + spectra + quant + images + maps")
    p.add_argument("--maps", action="store_true",
                   help="maps: element / total / electron TIFFs, totals CSV, figure; line scans: profile and "
                        "point-spectra CSVs, figure")
    p.add_argument("--cube", action="store_true",
                   help="with --maps: also write each spectrum cube as .npy (uint8, lines x points x channels)")
    p.add_argument("--metadata", action="store_true", help="per-analysis JSON + project summary CSV")
    p.add_argument("--spectra", action="store_true", help="per-analysis CSV, EMSA/MSA and figure; overlay figure")
    p.add_argument("--quant", action="store_true", help="EDAX quant as wt%%, at%%, oxide wt%% (XLSX + CSV)")
    p.add_argument("--images", action="store_true",
                   help="per field: raw TIFF (unchanged array, pixel size in resolution tags) + annotated figure")
    p.add_argument("--roi", help="ROI elements, same windows for all spectra, e.g. 'Se:L,Si' (family optional)")
    p.add_argument("--ratio", action="append", help="ratio of two ROI elements, e.g. 'Se/Si' (repeatable)")
    p.add_argument("--nominal", type=Path, help="CSV 'name,value' with nominal x for ratio plots (field names)")
    p.add_argument("--xlabel", default="Nominal content", help="x-axis label of ratio plots (with units)")
    p.add_argument("--groups", help="comma-separated label prefixes plotted as separate series, e.g. 'ISG,LAW'")
    p.set_defaults(func=cmd_export)

    p = sub.add_parser("methods", help="print an acquisition-conditions paragraph from file values only")
    p.add_argument("file", type=Path)
    p.set_defaults(func=cmd_methods)

    p = sub.add_parser("standards", help="build or show the standards library (pure-element references, XPP)")
    p.add_argument("action", choices=["build", "show"])
    p.add_argument("spec", type=Path, nargs="?", help="build: the spec file (JSON, see docs/STANDARDS.md)")
    p.add_argument("--out", type=Path, help="library file (default: standards.json in the config folder)")
    p.add_argument("--kv", type=float, help="show: the references used at this beam energy (those of the nearest "
                                            "library converted by calculation when none was measured there)")
    p.set_defaults(func=cmd_standards)

    p = sub.add_parser("gui", help="open the desktop GUI")
    p.add_argument("file", type=Path, nargs="?")
    p.set_defaults(func=cmd_gui)

    args = ap.parse_args(argv)
    _setup_logging(args.verbose)
    return args.func(args)


def _selftest(argv: list[str]) -> int:
    ap = argparse.ArgumentParser(prog=f"{APP_NAME.lower()} --selftest",
                                 description="check this installation: imports, the bundled sample file, every export, "
                                             "the window; exit code 0 when every check passed, 1 otherwise")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--platform", choices=["offscreen", "native"], default="offscreen",
                    help="Qt platform of the window checks (native = the real windowing system)")
    ap.add_argument("--out", type=Path, help="write the JSON report here")
    ap.add_argument("--no-gui", action="store_true", help="skip the window checks")
    args = ap.parse_args(argv)
    from .selftest import run
    return run(out=args.out, platform=args.platform, gui=not args.no_gui)


if __name__ == "__main__":
    sys.exit(main())
