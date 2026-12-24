# edspresso: EDAX APEX `.edaxh5` SEM-EDS browser / processor / exporter

App name EDSPRESSO (chosen 2026-12-06). It lives in exactly two places: the package directory `edspresso/` and
`edspresso/__init__.py: APP_NAME` (display name; command, package and config folder are its lower case). Author "Sami Soudani", MIT license. Never write "Sam".

## Hard rules

- Raw `.edaxh5` files are opened read-only (`h5py.File(path, "r")`), never modified. Outputs go to a
  sibling `processed/` / `figures/` folder unless the user picks another location.
- Every loader logs the resolved input path and the shape of what it read.
- Never silently drop NaNs, clip, resample, rebin, smooth or reorder data. Every processing step is
  explicit, recorded in the output metadata, and shown in the GUI.
- Units in variable names: `energy_kev`, `counts`, `live_time_s`, `pixel_um`, `wd_mm`, `hv_kv`, `dist_um`.
- No invented physical values (line energies, atomic weights, oxide stoichiometry, efficiencies): take
  them from a cited library/data file with the source recorded; otherwise `TODO: need reference`.
- Physically impossible results (wt fractions not summing to ~1, negative net counts, peak outside the
  acquired range, negative live time) are flagged, not passed on.
- Never claim something works because the code looks right: verify on the real file and report shapes
  and values; otherwise say "not verified".
- `pathlib` everywhere; Windows paths.
- Compound datasets: access fields **by name only** (`SPCXML` field order differs between groups).
- Zeros that mean "not recorded" (`BeamCurrent`, `SpotSize`, `SPC.DeadTime`) are shown as missing,
  never as a value.

## Format notes

`docs/FORMAT.md` is the verified format description (V = verified, H = hypothesis). Keep it current.
Discovery tools: `tools/dump_edaxh5.py` (full tree, no bulk data) and `tools/survey_edaxh5.py`
(cross-group comparison). Run both on every new sample file before writing reader code for it.

## Reference data (read-only)

The developer's reference file (not in the repository; path and expected values in `tests/local_paths.json`,
gitignored, see `tests/local_paths.example.json`) (1 project, 1 specimen, 8 fields, 8 Full Area analyses, SE1 images, no maps/lines).
Tests skip when it is absent. Env vars `EDSPRESSO_REFERENCE_FILE` / `EDSPRESSO_MAPS_FILE` override the JSON.
The repository is PUBLIC: no measured values, sample or person names, local paths or report names in tracked files
(fixtures are synthetic: `tools/make_fixture*.py`; dumps and surveys stay in the ignored `docs/dumps/`).

## Running

Venv in `.venv` (Python 3.11, editable install `pip install -e ".[test]"`):

- CLI: `.venv\Scripts\edspresso info PATH.edaxh5`, `... export PATH.edaxh5 --all --out figures`, `... methods PATH`,
  `... standards build SPEC.json` / `standards show`
  (`export` parts: `--metadata --spectra --quant --images`, `--roi "Se:L,Si" --ratio Se/Si`; `--all` = the first four)
- GUI: `.venv\Scripts\edspresso gui [PATH.edaxh5]`
- Tests: `.venv\Scripts\python -m pytest -q` (reference-file tests skip when the file is absent;
  `tests/data/synthetic.edaxh5` always runs: real layout and dtypes, synthetic values, rebuilt by
  `tools/make_fixture.py REAL.edaxh5`)
- CI: GitHub Actions `.github/workflows/ci.yml` (Windows + Ubuntu, py3.11/3.12), repo github.com/sams808/EDSPRESSO (PUBLIC since 2026-12-06)
- Self-test: `edspresso --selftest [--platform native] [--out FILE.json]` (`edspresso/selftest.py`: imports, xraylib,
  bundled samples `edspresso/data/selftest.edaxh5` and `selftest_maps.edaxh5` (map + line scan; copies of the two
  `tests/data` fixtures) read-only, exports to a temp dir, main window incl. map and line views, close). Exit 0/1.

## Packaging

- Windows: `packaging\build_win.bat` (clean `.venv-build`, Python 3.12, frozen self-tests, Inno Setup 6 setup.exe,
  portable zip). macOS: `packaging/build_mac.sh` (EDSPRESSO.app, ad-hoc signature, measured minimum macOS, DMG).
  Output in `dist/`. Spec `packaging/edspresso.spec`; version, Info.plist and version resource from
  `packaging/specutil.py` (the version lives only in `edspresso/__init__.py`).
- Pins of every frozen build: `packaging/constraints.txt` (PySide6 6.11.3 keeps macOS 15 as the minimum; check
  `packaging/min_macos.txt` with `packaging/macos_minos.py` after any bump). Licences: `packaging/LICENSES`,
  `packaging/third_party_licenses.py`. Icon: `tools/make_icon.py` -> `branding/`.
- Mac install: `packaging/install_mac.sh` (bash 3.2, local DMG, removes quarantine); guides `docs/INSTALL_MAC.md`,
  `docs/INSTALL_WINDOWS.md`. macOS code paths (QFileOpenEvent, menu roles, ⌘ text, config folder) are tested by
  faking the platform in `tests/test_selftest.py`.
- CI rule: `ci.yml` stays Linux + Windows on every push (quick).
  `build.yml` (frozen builds, installers, every macOS job, ~15 min a run; free while the repository is public) runs only by hand,
  `gh workflow run build.yml --ref <branch>`, or for a `v*` tag (which also makes a DRAFT release; publishing is
  the owner's call). Never add a push trigger to it.

## Layout

- `edspresso/io/`: pure reader (dataclass tree, lazy, raw-HDF5 escape hatch, unit conversions)
- `edspresso/core/`: GUI-independent processing
- `edspresso/plot/`: matplotlib figure functions `f(data, style)`; GUI preview and export share them
- `edspresso/export/`: CSV, EMSA/MSA, TIFF, PNG/PDF/SVG, XLSX, JSON sidecars
- `edspresso/cli.py`, `edspresso/gui/`
- Images: display levels (black/white/gamma) are display-only; crop then 90° rotation are numpy views,
  recorded in every figure JSON; raw TIFF = stored array + pixel size in XResolution/YResolution (px/cm).
  'gray' is an exact 256-level table (`plot/style.image_cmap`): matplotlib's own rounds 24 levels down.
- GUI house style = the user-level skill `sami-desktop-gui` (load it before GUI work). Colours only in
  `gui/theme.py` (Fusion + full palette, light/dark/system); `gui/widgets.py` has the wheel filter, the
  `gui.ini` settings file (config folder) and copy menus; `tests/test_gui_style.py` must pass before any UI push.
  Review screenshots: `tools/gui_snapshot.py OUT light|dark FILE [FILE ...]` with `QT_QPA_PLATFORM=windows`, then
  `tools/compare_shots.py`.
- GUI structure (2026-12 rework): `gui/main_window.py` = workspace (document tabs with VSCode-like preview tabs,
  docks Project `navigator.py`, Elements `elements_panel.py`, Details `details.py`, hidden by default). One
  `ElementSet` shared by every view (stable colour per marked element; colours the user picks are kept in the
  settings key `element_colors`). Names/colours given to a stored spectrum are kept per `Spectrum.source` under `spectrum_looks/<sha1>`
  (`views/spectra.kept_look`); right-click on a curve = `plotkit.add_curve_actions`. Export per-series names/colours are
  `ExportOption(remember=False)`. On-screen outline labels are placed in pixels at every zoom (`TileCanvas._place_labels`). Fields can hold several electron images (`Field.images`, SE/BSE; layout UNVERIFIED, docs/FORMAT.md); `Field.image` = the first, `MicrographOptions.detector` picks one, the field view's Image ▾ switches (settings key `field_detector`); tests/test_multi_detector.py builds both plausible layouts. Maps and line profiles follow the marked elements (opening a map or a line scan
  marks its stored elements). Profiles (line view and map line tool) are drawn by `profiles.ProfilePanel`.
  User manual: `edspresso/data/USER_MANUAL.md` (Help > User manual, F1); keep it current with every GUI change.
  Map tiles are never linked with setXLink/setYLink (aspect lock + links = runaway range): `TileCanvas._sync_from`.
  Views in `gui/views/` (`base.DocumentView` contract; `spectra`, `field`, `map`, `line`). On-screen plots are pyqtgraph (`plotkit.py` spectra, `imagekit.py` image tiles);
  exports are matplotlib through `export_dialog.py` (live preview = the file). Long cube passes run in
  `jobs.py` (plain threads + a GUI-thread queue; no Qt object crosses threads). Map tools in `core/maptools.py`,
  peak identification in `core/identify.py`, map figures in `plot/layers.py`.
- Peak areas on spectra = the fitted line families (`core/fitnet.decompose` + `drawn_segments`: each family's band
  from model - profile to model, on the display continuum of `core/background.py`; fits cached in `fitnet.fit`, run on a worker by
  `plotkit.submit_decompositions`); the Net intensities table shows the same fitted nets (`spectra.net_rows`, CSV
  `export/tables.write_fit_csv`). `plotkit.Area`, `set_areas`, `add_areas_toggle`, settings key `spectrum/peak_areas`;
  export option `peak_areas`. `core/spectrum.peak_areas` / `roi_background_channels` (ROI windows) are no longer used
  by the GUI. Tests: `tests/test_peak_areas.py`.
- Display continuum (`core/background.py`): MODES snip / physical (Kramers-Lifshin x first-order Philibert absorption x
  C+Al window, E0 and a floor below the beam fitted by Poisson likelihood on peak-free channels, never above the
  spectrum, SNIP pseudo-observations where lines leave no free channel) / edax (through `SPC.BackgroundChannels`) /
  manual (through the user's points, Ctrl+click, settings `background_points/<sha1>`) / joint (peaks + physical
  continuum fitted together on the raw spectrum, `background.fit_joint`: the nets of that mode are this fit's). The
  window is the one in the SPC header (`window_transmission`: Si3N4 + Al on the EPQ C2 grid), extra C + Al fitted.
  Display only except joint: nets come from the top-hat fit. `fitnet.decompose(..., background, points_kev)`, `Decomposition.continuum`; plot state
  `SpectrumPlot.background_state()`, menu `plotkit.add_background_menu`, settings `spectrum/background`,
  `spectrum/show_background`, `spectrum/edax_points`; export option `background_curve`. A fitted Duane-Hunt limit
  < 0.85 x beam (`CHARGING_REL`, beyond the fit's measured scatter) is reported as charging; the joint mode keeps the automatic limit. `Jobs.cancel` drops the job's callbacks; views cancel their fit jobs in
  `shutdown`. Tests: `tests/test_background.py` (real-file check from `local_paths.json: background_check`).
- Spectrum plots: wheel over the y axis or Shift + wheel zooms y (`_SpectrumBox.wheelEvent`); log scale and legend are
  remembered for all plots (settings `spectrum/log_y`, `spectrum/legend`). Tests: `tests/test_spectrum_display.py`.
- Every curve given to a pyqtgraph curve item goes through `plotkit.finite_span` (first to last finite sample). A
  curve with connect="finite" that starts on NaN becomes a path whose first sub-path is a lone MoveTo, and Qt's
  stroker for cosmetic pens <= 1 px (`QCosmeticStroker::drawPath`) then reads the point before the buffer: a
  segmentation fault on macOS (dashed continuum curve, about one self-test in five of the 0.2.0 Intel build; Windows
  and Linux heaps hide it). Pen width, antialiasing and the garbage collector were ruled out. Tests:
  `tests/test_curve_paths.py` (the condition is read from the painted QPainterPath).
- Kept map regions (`views/map.KeptRegion`, Keep regions box above the selection's spectrum (`keep_box`; not in the
  toolbar: the map toolbar must fit 1200 px on macOS in its three modes) = settings `map/keep_regions`, or Shift while
  selecting; Regions tab; `TileCanvas.set_regions`). Tests: `tests/test_map_regions.py`.
- Annotations on maps and fields (`plot/annotations.py` model + matplotlib drawing, `gui/annotate.Annotations` menus
  and storage per dataset in settings `annotations/<sha1(source)>`, `TileCanvas.set_annotations`; export option
  `annotations`). Tests: `tests/test_annotations.py`.
- Peak fit (`core/fitnet.py`): two-stage refinement (offset, gain, width from lines >= `LOW_LINE_KEV` = 1 keV; then one
  shift per fitted light-element K line and one width for the lines below it); L/M families next to an element's main
  family are held >= 0 and not fitted when the main family is not detected (`FitResult.held_at_zero`).
  Sigma of a net = counting noise only: Poisson variance of the counts propagated through the filter and the
  least squares (`_solve(..., counts, h)`), floor of one count in an empty region; the joint fit likewise (no
  deviance factor). Do not go back to the diagonal of (A^T W A)^-1 (3 times too small: filtered channels share
  counts), to one reduced chi-square for the whole spectrum (an unmarked O or C peak inflated every sigma) or to a
  misfit factor per family (B K of a borosilicate fell below 3 sigma): every threshold in sigma units
  (`DETECT_SIGMA`, `ANCHOR_MIN_SIGMA`, `SECONDARY_MIN_SIGMA`, `MIN_CAL_SIGNIFICANCE`, `MIN_REF_SIGNIFICANCE`)
  depends on it. Known limit: the scatter of the refined positions is not in the sigma (overlaps within a line
  width). Monte Carlo test in `tests/test_composition.py`.
- Standards quantification: `core/matrix.py` (XPP + Reed fluorescence, port of NIST EPQ, xraylib data) +
  `core/standards.py` (library of pure-element intensities built from a spec file, `edspresso standards build|show`,
  stored as `standards.json` in the config folder, never in the repository; `calibration(lib)` feeds
  `composition.compose`, which then applies the matrix correction) + Method menu of the composition panel (settings
  `composition/method`). A reference needs a peak >= 3 sigma (`MIN_REF_SIGNIFICANCE`); `Library.notes` says what the
  build did to its input; an unmeasured element (B) is absent from the matrix unless entered in the panel's Not
  measured field (`composition.parse_not_measured` -> `compose(..., not_measured)` -> `standards.quantify(...,
  fixed=)`; standards method only, per panel, not stored in settings; limit in docs/STANDARDS.md).
  Unexplained-peak candidates: an element with a second family seen goes first (`COMPANION_SIGMA`); the panel
  gives one Mark link per candidate. Spec format: `docs/STANDARDS.md`. Tests: `tests/test_matrix_standards.py` (PAP k-ratio
  database and the real standards from `local_paths.json: pap_database, standards_check`).
  A sample at a beam energy with no library: `standards.library_at` (used by the panel) takes the nearest library
  and `standards.converted` moves it there, each reference times the ratio of `matrix.pure_intensity` (R x 1/S x
  f(chi) of the pure element) at the two energies; only references whose family is still `fitnet.default_family`
  at the new energy (the others: `Library.not_converted`, element not quantified). An estimate, not validated on
  standards at two energies: `compose` adds an info flag (a quiet note: the owner asked for the conversion to be
  applied without asking and not signalled heavily) and a warning only for converted lines under overvoltage 2, the
  record carries `matrix["converted_from_kv"]`, spreads stay those of the measured library, and a converted
  library is never saved (`save_libraries` refuses). `edspresso standards show --kv 10` prints it. Real check:
  `local_paths.json: standards_check.converted`.
- Composition of any spectrum (pixel, box, lasso, Compare tab): `core/fitnet.py` (filtered least-squares net counts,
  per-spectrum energy/width refinement) + `core/composition.py` (per-element sensitivities fitted to the file's own
  EDAX net/wt pairs at one kV, leave-one-out errors; EDAX-list checks `edax_list_flags`, cached per spectrum source)
  + `gui/composition_panel.py` (tab in map and spectra views; calibration cached per project and kV). Tests:
  `tests/test_composition.py` (synthetic spectra written independently of fitnet; real-file check from
  `local_paths.json: composition_check`).
- Several spectra under a map or a line scan (whole map / line sum, selection, kept regions): right-click > Scale
  (`plotkit.REGION_NORMS`: counts, per second, each to its highest channel = `core.spectrum.normalize(..., "max")`
  searched from `NORM_MAX_FROM_KEV`, each to its total) and Stack spectra (`REGION_OFFSETS`), settings
  `spectrum/region_norm`, `spectrum/region_offset`. One routine, `plotkit.display_y` -> {key: (y, scale, offset)};
  the views pass the same two numbers to `peak_area_items` / `background_item` (`_spec_scales`) and the scale to
  `spectrum_request`. Display only. The line view has a Composition tab (`LineView.composition`, the panel of the
  map view fed with the clicked point or the line sum; its pane grows like the Compare view's). The context menu
  is `QMenu.exec`: tests call `plotkit.add_scale_menus` on a menu, never `_spec_menu`. Tests:
  `tests/test_region_spectra.py`.
- Analysed depth: `core/depth.py` (per line, mass depth in ug/cm2 holding `FRACTION` = 90 % of the emitted X-rays,
  closed-form integral of the XPP phi(rho z) of `core/matrix.py` with absorption along the take-off direction;
  Kanaya-Okayama electron range with the EPQ mixture rule; `sample_matrix` adds O by stoichiometry when O is not
  quantified). `compose` attaches it (`Composition.depth`, record key `analysed_depth`). Composition tab: basis
  "Analysed depth" and the Density field (micrometres only with a density; per panel, not stored; signals
  `inputs_changed`, `density_changed`); export columns in `export/tables.composition_rows`. Map layer (key
  "depth", kind "depth", Display > Analysed depth): `maptools.depth_map_blocks` (one composition per block of
  pixels, `block_edge_px`: about `DEPTH_BLOCKS` blocks and at least `DEPTH_MIN_COUNTS` counts each) or
  `depth_map_regions` (kept regions; `KeptRegion.mask`), with the tab's own routine
  (`composition_panel.compose_spectrum`, `CompositionPanel.composer`), job `depth:<view>`, recomputed when its
  signature (elements, method, entries, blocks or regions) changes. NaN = no value. Flat homogeneous bulk assumed.
  Tests: `tests/test_depth.py`.
- Calculated BSE layer of a map (key and kind "bse", Display > Calculated BSE, setting `map/calculated_bse` = pixels
  per bin 1 / 2 / 4, 0 = off): `maptools.bse_map(an, comp, avoid_z, bin_px)` -> `BseMap`. comp = composition of the
  whole-map spectrum by the Composition tab's routine (`CompositionPanel.composer`); each measured element's mass
  fraction (`comp.depth.matrix`) times its net map (`net_layer`) over the map mean, O by stoichiometry per pixel
  when not quantified (`depth.oxygen_per_mass`), entered elements kept in proportion, normalised, then
  `matrix.backscatter_coefficient` of the PAP mean atomic number. Composition contrast only; matrix effects
  between phases neglected. Job `bse:<view>` (returns the map or the reason as text), recomputed when its
  signature (composer, bins, avoided elements) changes; grey like the electron image; NaN = no value. Tests:
  `tests/test_calculated_bse.py`.
- `edspresso/batch.py`: operations shared by CLI and GUI (spectra/quant/ROI exports, series ROIs)
- `edspresso/data/`: package defaults (`edspresso.mplstyle`, `oxide_valences.json`); user overrides of the same
  name in the config folder (`%APPDATA%\edspresso`, `~/Library/Application Support/edspresso` on macOS,
  `$XDG_CONFIG_HOME/edspresso` on Linux, or `EDSPRESSO_CONFIG_DIR`; tests set it to a temp dir)
- Physical data come only from xraylib via `core/lines.py` (version + citation in `lines.SOURCE`);
  the resolution model constant is cited in `core/spectrum.py`
