# edspresso: EDAX APEX `.edaxh5` SEM-EDS browser / processor / exporter

App name EDSPRESSO (chosen 2026-12-06). It lives in exactly two places: the package directory `edspresso/` and
`edspresso/__init__.py: APP_NAME` (display name; command, package and config folder are its lower case). Author "Sami Soudani", MIT license. Never write "Sam".

## Hard rules

- Raw `.edaxh5` files are opened read-only (`h5py.File(path, "r")`), never modified. Outputs go to a
  sibling `processed/` / `figures/` folder unless the user picks another location.
  Single exception (owner's decision, 2026-12-27): Project panel > Rename writes the `Name` attribute of the renamed
  specimen, field or analysis group and keeps the first name in `EDSPRESSO_OriginalName` on the same group. Nothing
  else is ever written (no dataset, no other attribute, no group key); only `edspresso/io/rename.py` opens a file
  `"r+"`; tests write only to copies in `tmp_path`: a real file is never opened writable by a test or a tool.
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
  faking the platform in `tests/test_selftest.py`. A menu of the menu bar that is filled when shown gives its entries
  `NoRole` itself (`MainWindow._fill_sets_menu`): the pass at the end of `_menus` runs before they exist, and macOS
  moves an entry whose text starts like an application-menu one (a set named "Settings ..."). The self-test's menus
  check emits `aboutToShow` of every submenu first, so a missing role fails on every system (in 0.3.0 only the
  macOS 26 job caught it: that system fills the menus at start).
- CI rule: `ci.yml` stays Linux + Windows on every push (quick).
  `build.yml` (frozen builds, installers, every macOS job, ~15 min a run; free while the repository is public) runs only by hand,
  `gh workflow run build.yml --ref <branch>`, or for a `v*` tag (which also makes a DRAFT release; publishing is
  the owner's call). Never add a push trigger to it.

## Layout

- `edspresso/io/`: pure reader (dataclass tree, lazy, raw-HDF5 escape hatch, unit conversions); the one writer is
  `io/rename.py` (Names, below)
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
  Three rules added 2026-12 (tests: `tests/test_fit_families.py`): (1) a light-element K line (below `LOW_LINE_KEV`)
  is fitted only when a peak stands at it (`_support` >= `LIGHT_SEEN_SIGMA`, scanned over the anchor's search range
  `_ANCHOR_BOUNDS_KEV` = -50..+30 eV); otherwise net 0 with the sigma it would have had, `FitResult.no_peak`, no band,
  note "no peak at the line" (without this the wings of the C K reference fitted the curved O K shelf). (2) The gain
  is refined only when the stage-1 lines span `_GAIN_MIN_SPAN_KEV`: one line group cannot tell offset from gain.
  (3) Companion families (`fit(..., companions=True)`, used by `decompose` except in joint mode): the other excited
  families of the detected elements whose alpha line is tabulated, fitted >= 0 to what the main fit leaves and kept
  when seen (`COMPANION_MIN_SIGMA`); `FamilyNet.companion`, listed after the asked families, which keep their numbers
  to the last digit; `net_of(z)` stays the main family; `compose` does not use them. Known limit: a band below O K
  is drawn on the SNIP continuum, under the low-energy shelf of O K (the line shape has no tail).
- Auto ID (`core/autoid.py`; Elements panel button next to EDAX set, Tools > Auto ID, Ctrl+I): peak stripping with
  trial fits on the filtered spectrum (method and every rule in the module text; thresholds are choices of the
  search, named constants with their reason). `identify(spec, given)` -> `AutoId` (found with line / net / sigma /
  where, `possible` + `possible_z`, doubts, peaks left, `report(marked)`, `record()`); `identify_many` searches the
  sum first, then the parts with everything found taken as known; `map_spectra` (blocks of pixels, `MAP_PARTS`,
  `PART_MIN_COUNTS`) and `line_spectra` (stretches). GUI: `DocumentView.auto_id_source()` (None, or a callable run
  on the worker that returns the spectra), `MainWindow.auto_id` (job `autoid:<view key>`, result kept per view in
  `_auto_results`, found elements added to the marked set, nothing unmarked, the marked set is NOT given to the
  search: a wrong mark would hide a peak; `DocumentView.auto_id_independent`, true for a list of spectra, makes
  `identify_many` search each from nothing; the result is kept with `auto_id_signature()` and dropped by
  `_auto_result_of` when the view shows something else, or when a new search fails), `ElementsPanel.set_auto_result` (note under the buttons with Report and
  unmark links, recomputed against the marks at every change). Validated on the developer's standards (every
  element >= 1 wt% found except two sharing a peak with a major line) and against EDAX's lists; the numbers are in
  the ignored local files, never in the repository. Candidates are one line per element, alpha preferred, THEN the window
  (`_candidates`): offering an element by a beta line alone marked V on a titanium oxide standard (V Lβ1 on O Kα,
  "confirmed" by Ti Kβ at V Kα); `_beta_only` only names such an element as possible, when its alpha line can be
  hidden under a found line. An element whose main line is off the acquired axis is held as possible
  (`_main_off_axis`). Do not loosen the shared-line, explain or L-partner rules
  without rerunning that survey: each one removed a real false positive (N on Ti Ll, Ti and Nd on weak Ba L lines,
  F on the flank of O K). Tests: `tests/test_autoid.py` (synthetic spectra of known areas; parts against the cube).
- Names (Project panel > Rename, F2; tests `tests/test_rename.py`, all on copies): `gui/names.rename` ->
  `io/rename.write_name` (close the read handle, open `"r+"`, write `Name` with the type it has, close, open
  read-only again, give the new handle to every object of `_holders`: any new object that keeps `_file` must be
  listed there). `_snapshot` before and after (every object, every attribute) -> `Unexpected` when anything else
  changed; `Lost` when the file cannot be opened again (`MainWindow._close_unreadable`); `NotWritten` (read-only
  file, open elsewhere) -> the name is kept in the app only, `gui.ini` key `names/<sha1 of "file path::HDF5 path">`,
  put back by `names.apply`. `Node.name` = shown, `stored_name` = in the file, `original_name`;
  `Analysis.field_name`. `Jobs.quiet` before a rename (no worker may read while the handle is replaced);
  `DocumentView.spectra_held()` and `names_changed(old_labels)` carry the new labels. The write is in place, with
  no copy of the file. How APEX reads a renamed file is NOT verified (docs/FORMAT.md 2.1).
- Tools around the views (2026-12; tests `tests/test_tools.py`): `core/beam.py` (overvoltage table of the marked
  elements, Tools > Beam energy check), `core/stats.py` (`time_factor`, `largest_difference`, `add_spectra`: the
  "derived" note of a sum starts with `ADDED_NOTE`, its source keeps `file::` in front when every part is of one
  file so `composition_panel.project_of` still finds the project; refused when axis or kV differ),
  `core/overview.py` (Tools > Project overview: `rows`, `beam_energies`, `net_rates` = the Net intensities fit for
  every analysis, job `overview:<id>` cancelled when the window closes). `SpectraView.add_sum`, the "Largest
  difference" last row of the Net intensities table (`_fill_differences`; row count = spectra + 1 when >= 2) and
  the counting-time hint (`PRECISION_TARGET`). Marks: `ElementSet.undo/redo` (`HISTORY` states; `set(...,
  history=False)` is not a step), saved sets and the set marked last with a file in gui.ini
  (`elements_panel.saved_sets/save_set/remove_set/file_marks/store_file_marks`; never restored automatically),
  `ElementsPanel.lines_requested` -> `MainWindow._show_lines`. Independence is checked, not assumed:
  `stats.acquisition(source)` reads a spectrum's analysis and whole / part from its source text
  (`.../SPC`, `.../SPD...`, `.../LSD...`); `add_spectra` refuses two spectra of one acquisition, a live time that is
  not positive and differing `resolution_ev` (take-off angles differ between fields in real files: kept, said in
  the note); `_fill_differences` leaves out unticked spectra, `fit.no_peak` lines (shown as "no peak (± σ)", not as
  0), sums and whole-against-part pairs (`stats.shares_counts`). Known limit, measured on Poisson copies of one
  synthetic spectrum: a light-element K line near its detection threshold is fitted in some copies and not in
  others, and its fitted nets average about 1 sigma high (a threshold and a free position select upward). `MainWindow._table_window` = the non-modal read-only
  table window (object name `tool_table`). `Navigator.step` (Alt+Down/Up), `MainWindow.open_folder` (not
  recursive, question above `MANY_FILES`). `widgets.table_markdown` = third entry of every table's copy menu.
- Composition tab tools (2026-12; tests `tests/test_composition_tools.py`: closed forms, `statistics`, synthetic
  spectra): (1) Mean / SD (n) columns over the spectra shown (`quant.spread` -> `Spread`;
  `CompositionPanel.summary()`; `_number` keeps value, 1 sigma and its counting part; tooltip = SEM, SD over the
  median counting noise and over the median ±; n.d. and — left out and counted; not in the depth basis). Spectra
  that agree read 1 or below against the counting noise (the normalisation ties the rows), and the tooltip says so.
  A column that repeats counts of another is shown and left out of Mean / SD / Δ and of the export's Mean, SD and
  Delta rows (`CompositionPanel.repeats()` -> `core.stats.shared_with`, read from the source texts: a sum of
  `add_spectra` next to a spectrum it holds, `sum_parts`; the whole of a map or line next to one of its parts);
  one line of the notes says which. Two regions of one map both stay, also with equal source texts: `maptools`
  writes the number of pixels of a mask, not the pixels, so two masks of one size read alike.
  (2) Coating menu (`composition_panel.COATINGS`, `coating_setting()`, settings `composition/coating`; the former
  `composition/leave_out_c` is only read: true -> "C", false -> "None"): `coat()`, `used_zs()` (marked minus the
  coat), `coat_zs()` (marked coat elements kept in the fit) -> `compose(..., coating=)`: fitted,
  `ElementResult.coating`, no wt_frac, not in matrix / normalisation / depth, info flag and record key `coating`.
  Every excited family of a coat element is fitted (those with a tabulated alpha line), not its main one alone:
  the family on a line of the sample is often another one (Cr L on O K with Cr K as main line; Au M on P K from
  25 kV on, where Au L is the main line). `fitnet.fit(..., known=)` fits the secondary families of a stated element
  whether or not its main family is detected (a thin gold coat at 25 kV shows M and no L). The row stays the main
  family, is `detected` when any family is, and its note and `record["coating"]["families_in_the_fit"]` give each
  family. Do not go back to the main family alone: on a synthetic phosphate glass P read 27 wt % for 30, silently.
  C keeps the former route (out of the fit too, `in_fit=False`). OPEN (owner's call, numbers change): on synthetic
  glasses with a C K peak the former route is the biased one (O up to +9 % for a strong C peak) and fitting C
  then leaving it out recovers the truth; on real files the two routes differ by more than the counting sigma of
  O (numbers in the ignored local notes). Switching is the
  `in_fit` flag of the C entry, and the tests that call `compose(sp, panel.used_zs(), cal)` then need the coat.
  Absorption in the coat is not corrected. (3) Basis "formula" = atoms per N oxygens (`quant.oxide_units`,
  `atoms_per_oxygens`, `formula_atoms`; field O per formula: per panel, no default, shown in that basis only).
  (4) Oxygen check, one plain line of the notes (`quant.oxygen_check`, `oxygen_ratio`, `oxygen_sentence`; nothing
  when O is not measured or a valence is missing). (5) Nominal field (`composition.parse_nominal` -> `Nominal`,
  `nominal_values`, `quant.nominal_in_basis`; columns Nominal and Δ in the four element / oxide bases, normalised
  over the rows of the table; `CompositionPanel.nominal_columns()`; per panel, not stored, shown in those bases
  only). The Δ tooltip compares with the ± of one spectrum first (accuracy: it holds the calibration spread), then
  with the SD between the spectra: Δ in SD units alone reads as hundreds of σ on a homogeneous glass that is
  within the calibration accuracy. `_rows()` returns (names, cells, numbers, row -> Z). Export
  (`export/tables.composition_rows(results, density, o_per_formula, nominal)`): columns `coating`,
  `atoms_per_formula`, `o_per_formula`, `n_spectra`, the oxygen sentence in the note of the O row, rows `Mean` /
  `SD` (>= 2 spectra) and `Nominal` / `Delta (mean - nominal)`; sidecar keys `o_per_formula_entered`,
  `nominal_entered`. Totals of the Mean and Nominal columns are sums of the values; the totals of the spectra are
  sums of the cells as shown.
- Numbers from maps and line scans (2026-12; tests `tests/test_homogeneity.py`, `tests/test_profile_fit.py`):
  `core/homogeneity.py`: `map_homogeneity(an, wanted, avoid_z, pixel_um, progress, cancelled)` -> `Homogeneity`
  (`record()`): per marked element and block size (`SCALES` = 4, 8, 16 blocks along the longer side; near-equal
  blocks, square in µm, every pixel in one block: `block_grid`, `block_sums`), Pearson chi-square of blocks x [line
  window, rest] (`chi2_homogeneity`, equal to `scipy.stats.chi2_contingency(correction=False)`: checked on the
  fixture and on every test of the developer's real maps), `MIN_EXPECTED` = 5
  (Cochran) else "too few counts", index sqrt(chi2/dof), `spread_rel` (DerSimonian-Laird moment estimate),
  `detectable_rel` (spread flagged `POWER` = 90 % of the time); one `maptools.window_maps` pass. The window shows
  the spread of a flagged row as "< detectable" when it is below it (`ScaleTest.spread_measured`, `spread_words()`):
  simulated, such a row reads about 0.8 x the detectable spread whatever the truth, 0 included (selected by the
  test). `Homogeneity.length_unit` is "px" when the map has no pixel size (`MapView.px_known`). On real maps with
  millions of counts the strong lines of a sample that looks uniform often read "varies" with a spread near 1 %:
  the manual says to read Spread (%), not the verdict alone. GUI: Display ▾ and
  the tile menu > Homogeneity… (`MapView.run_homogeneity`, job `homogeneity:<view key>`, cancelled in `shutdown`;
  `show_homogeneity`). `core/profilefit.py`: `fit_step(x_um, y, sigma)` and `fit_step_counts(x_um, counts,
  unit_per_count)` (weights from the fitted model, iterated = Poisson maximum likelihood) -> `StepFit` (fitted / not
  resolved / no step / too few points / not converged; `record()`), `step_threshold` (`STEP_SIGMA` shared between
  the n - 1 places), `MIN_LEVEL_POINTS`, `stretch_stats(y, sigma)` -> `StretchStats`. "Not resolved" = a step with
  no width fits the points as well (`_sharp_chi2` within `RESOLVED_CHI2` = 9 of the fit) or a width under the
  point spacing; then a 95 % bound on the width and an interval for x0 (`_unresolved`: grid of spacing / 25 plus
  the points, widened by one grid step). Do not go back to "fitted from two spacings on": simulated, 10 % of sharp
  steps at 40 to 120 counts then got a width, 25 times the true one in the median. A ratio profile is fitted from
  the counts of its two elements, `fit_step_ratio(x_um, num_counts, den_counts)` with `ratio_sigma` (sigma from the
  fitted ratio and the denominator counts, second order in 1/D) and `point_ratio`; weighting by the measured ratio
  put the levels 12 % low at 10 to 30 counts and dropped the points with no numerator count. GUI: `LineView.profiles_menu`
  builds the profile menu (tests use it; `_profiles_menu` is `QMenu.exec`), `fit_step`, `clear_fit`,
  `stretch_statistics`; the fit shown is `LineView.step`, drawn by `ProfilePanel.set_overlays` (`ProfileOverlay`).
  Result windows = `profiles.ResultWindow` (non-modal snapshot; `content()` is asked again on a theme change).
  Line-scan view only (not the map's Profile tab); the fit is not in the exported figure nor in an export JSON.
  scipy is imported inside the functions of both modules (at the top it made the first map opening 0.9 s slower);
  `scipy.stats` is new to the app: it is in `hiddenimports` of the spec, and the self-test check "map homogeneity,
  step fit and statistics of a line profile" runs both modules so a build without it fails. Do not go back to
  sqrt(counts) weights (levels 0.5 sigma low, 1.5 sigma at a dozen counts) or to a plain 3 sigma step threshold
  (the best of n - 1 places).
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
  signature (composer, bins, avoided elements) changes; grey like the electron image; NaN = no value.
  An element whose map is within its counting noise at the bin size is kept in proportion too (`BseMap.held`, said
  in the note under the maps): mean net counts per bin below `BSE_MIN_MEAN` (1/3) of the counting noise of a bin
  (`net_variance_from_windows`, Poisson) and observed variance below `BSE_STRUCTURE` (2) times the counting
  variance (a rare phase has a low mean and a map that varies: followed). Do not go back to scaling every element
  with a positive mean: in 0.3.0 a light element found at a few sigma in the sum spectrum of a glass map, with a
  map mean far below its counting noise, turned the image into noise (a user saw "only noise" until an unrelated
  unmarking pushed that element under 3 sigma); on the simulated map of the tests 40 % of the pixels then have no
  value and the means of the phases are off by up to three quarters of their contrast. The significance of the
  map mean is not the test: a mean many standard errors above zero over tens of thousands of pixels still divides
  by almost nothing. Thresholds placed on a survey of real maps
  (ignored `docs/dumps/bse_map_noise_survey_*.txt`). Known, not treated: the window net of F K is negative on
  every real map surveyed (F is then kept in proportion: its map is not in the image). Tests:
  `tests/test_calculated_bse.py` (a simulated map of known phases: closed-form truth).
- `edspresso/batch.py`: operations shared by CLI and GUI (spectra/quant/ROI exports, series ROIs)
- `edspresso/data/`: package defaults (`edspresso.mplstyle`, `oxide_valences.json`); user overrides of the same
  name in the config folder (`%APPDATA%\edspresso`, `~/Library/Application Support/edspresso` on macOS,
  `$XDG_CONFIG_HOME/edspresso` on Linux, or `EDSPRESSO_CONFIG_DIR`; tests set it to a temp dir)
- Physical data come only from xraylib via `core/lines.py` (version + citation in `lines.SOURCE`);
  the resolution model constant is cited in `core/spectrum.py`
