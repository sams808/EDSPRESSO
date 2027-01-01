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
  What the search knows beyond the list (2026-12-30; each constant with its reason in the module): `_scan` walks the
  residual and keeps what it sets aside and why: an escape peak up to `ESCAPE_MARGIN` times its calculated size, a
  sum peak, and the flank of a strong fitted peak with three fractions (`REL_NEIGHBOUR_TAIL` up to `NEAR_FWHM`
  widths below it, `REL_NEIGHBOUR_FAR` beyond for a peak from `fitnet.LOW_LINE_KEV` up, `REL_NEIGHBOUR` above).
  `_describe` turns it into the report: `Identified.checks` and the grades Clear / To check (below `CHECK_SIGMA`,
  another reading fitting better, an escape or sum peak under the line; each with a short tag for the note of the
  Elements panel), `ArtefactPeak` (escape peaks calculated from the found lines; sum peaks standing in the residual
  with the pulse-pair time their size needs, `_pair_time_ns`, against the longest time the spectrum allows,
  `_pair_max_ns` -> `AutoId.pair_max_ns`, `PAIR_TIME_FACTOR`) and `SmallPeak` (under `MIN_SHARE` of the counts:
  named with the lines there, not searched). Escape size = `identify.escape_fraction`, a closed form on xraylib
  silicon data (derivation in its docstring; checked against a Monte Carlo of the same model and against escape
  peaks measured on the developer's standards, numbers in the ignored notes; literature in the docstring: the
  expression of Reed & Ware (1972) as printed in NBS Technical Note 1106, Eq. 15-16, and in Johansson, X-Ray
  Spectrom. 11 (1982) 194, whose Table 2 of calculated and measured shares is a test; the 1972 paper itself
  was not read). Do not go back to one flank fraction for the whole reach (a real Al Kα three widths below a strong Si Kα
  was read as its tail), to an escape peak accepted whatever its size (a real line under it would be hidden), or to
  searching the peaks under `MIN_SHARE` (an element for every bump). The survey on the standards was rerun after
  these changes: the same majors found and the same extras, fewer minors missed.
  Rules from the review of the same day (tests at the end of the Auto ID part of `tests/test_autoid.py`; each was
  a peak or an element lost without a word): (1) an escape or sum peak is a residual peak AT its place: the counts
  of a peak of the detector width there (`_gauss_counts`, not the filtered height times the kernel width, which
  made the caps up to 2.5 times wider than written) between `SEEN_SIGMA` sigma and the cap, and not clearly less
  than the same reading at the peak's own position. A peak centred beside the place is searched: on a real map a
  chlorine K peak 0.8 widths from a sum place was set aside as that sum peak. (2) One flank rule,
  `_flank_height` (the lines CENTRED in the near window, `_centres`: the rising side of a line centred beyond it
  made the 10 % fraction reach 2.4 widths), used by `_scan` and by `_pair_max_ns`. (3) `_pair_max_ns(...,
  without=)`: a place gives no bound on the flank of a strong fitted line or where the residual is clearly
  negative (both read too low: the second bounded the pair time of a standard five times too short and its real
  sum peak read as too large). The found elements standing where a sum peak of two other found lines falls
  (`on_sum`) are left out, then let back one round at a time once the bound clears them; those left are
  `maybe_sum` (check "up to X % of its line can be the sum peak ...", tag "sum peak?"; with no live time: said as
  not known, `AutoId.no_live_time`). Do not go back to the pairs of every found element (O Kα ×2 read as sodium
  bounded its own pair time and was graded clear) nor to leaving out every `on_sum` element for good (the bound
  was tens of times too long on standards where the sum of two weak lines falls on a major line, and certified
  elements read as possible sum peaks). (4) Every final-scan peak the search had to explain and did not is in
  `AutoId.left` (from `fitnet.LOW_LINE_KEV` up, away from the lines of the found elements) or in `AutoId.unread`
  (below it, or at a line of a found element; said once in the report, record key `residual_not_read`). Do not
  put them all in `left`: most spectra of the standards survey then showed "peaks nothing explains". A sum peak
  too large for the bound (`ArtefactPeak.too_large`) with no weak line of a found element there is in `left` too;
  an escape peak above the margin says so (`more_than_escape`). (5) `identify_many(independent=True)` keeps the
  checks and tags of every spectrum on the merged element, prefixed with the spectrum, and gives no pair time (a
  time of one sample does not hold for another). Survey rerun after the review: the same elements found and
  missed and the same to check, one more oxygen on a sulfide standard (a peak centred at O Kα that had been set
  aside as the sum peak of carbon), and the search run on a real map both before and after.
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
  One check for what the marks leave out (2026-12-30): `composition.left_out(spec, zs, not_checked)` = the Auto
  ID of the spectrum searched from nothing (`composition.auto_id_of`, the last 64 kept; what the Auto ID button
  gives) minus zs: one `UnexplainedPeak` per found element that is not marked (`message`, candidate = its line,
  so the panel's Mark link works) and per peak of `AutoId.left` that no element of zs has a line at.
  The search from nothing does not know the marks, so each unmarked element of its list is judged against
  the fit of what the user states (zs, the coat, the entered compounds): reported when that fit leaves a peak
  for the search to explain at its line (`autoid._peaks`, matched with the window of `_candidates`), taken in
  the order of the search with those reported before it added to the fit (a shoulder of a stronger unmarked
  peak is not a residual maximum of its own). The fit leaves none: info when the peak stands at an alpha or
  beta line of a marked element (`covered`: a small S Kα with Mo marked; whose name the peak gets is the
  user's call), nothing otherwise (weaker lines of a marked family explain it). A peak of `AutoId.left`
  with a line of a marked element at it is dropped only when that fit takes the peak too (a line there is
  not an explanation: an absent marked element has weak lines all over the axis). The cache of
  `auto_id_of` is keyed with the live time (the search sizes sum peaks with it).
  `compose(..., check=True, not_checked=())` turns them into flags (amber, or info when `covered`) and adds
  the coat elements to `not_checked`. The panel passes the coat choice as `not_checked`;
  `CompositionPanel.composer()` (blocks of a map) passes `check=False`. Do not go back to the list of Auto ID
  minus the marks alone (on a synthetic gold-coated glass with gold stated, the search from nothing read
  Au Mγ as Bi Mα and the tab named Bi and Cl), nor judge with a second search that takes the marks as known
  (on a real map it read the peak of an unmarked S as Mo, also unmarked: S would have gone without a
  word). Do not go back to `unexplained_peaks` for the tab (it starts at four
  times the share of Auto ID: the tab passed over peaks Auto ID listed) nor to `identify(spec, given=zs)`: the
  search explains each peak once, so with the marks given it searched the residual between two marked
  overlapping lines again and named a third element that Auto ID itself does not list (seen on a real map
  with every element of Auto ID marked). `unexplained_peaks` stays for the check of EDAX's own list
  (`edax_list_flags`) and the calibration filter (`list_check`): changing it there changes which analyses
  calibrate. Tests: `test_the_composition_reads_the_same_check_as_auto_id` (tests/test_composition.py),
  `test_the_composition_sign_names_what_auto_id_finds_and_is_not_marked` (tests/test_layout.py).
- Several spectra under a map or a line scan (whole map / line sum, selection, kept regions): right-click > Display > Scale
  (`plotkit.REGION_NORMS`: counts, per second, each to its highest channel = `core.spectrum.normalize(..., "max")`
  searched from `NORM_MAX_FROM_KEV`, each to its total) and Stack spectra (`REGION_OFFSETS`), settings
  `spectrum/region_norm`, `spectrum/region_offset`. One routine, `plotkit.display_y` -> {key: (y, scale, offset)};
  the views pass the same two numbers to `peak_area_items` / `background_item` (`_spec_scales`) and the scale to
  `spectrum_request`. Display only. The line view has a Composition tab (`LineView.composition`, the panel of the
  map view fed with the clicked point or the line sum; its pane grows like the Compare view's). The context menu
  is built by `spec_menu` (returns the QMenu; `_spec_menu` is its `exec`): tests read the built menu. Tests:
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
  whole-map spectrum by the Composition tab's routine (`CompositionPanel.composer`), with its peak fit
  (`Composition.fit`). Net counts of a pixel = that fit applied to the pixel's spectrum: the filtered least squares
  is linear once positions and widths are refined, so `fitnet.net_weights(spec, fit, n_channels)` gives one row of
  weights per solved family (`FitResult.solved`; G = (A^T W A)^-1 A^T W correlated with the top-hat) and
  `maptools.weighted_maps` one cube pass (`cube @ weights.T`); the nets of the pixels add up to the fit's net, and
  the Poisson variance of any weighted sum is `(w ** 2) @ counts`. Pixel spectra are shorter than the sum spectrum:
  a family whose strongest line lies above them has no weights but stays in the least squares when its filtered
  reference reaches into their channels (`fitnet._REACH`; dropped, the foot of a cut peak was counted for its
  neighbour, +26 % on the simulated map), and the normal matrix is solved on unit columns. Each measured element's
  mass fraction
  (`comp.depth.matrix`) times its net map over the map mean, O by stoichiometry per pixel when not quantified
  (`depth.oxygen_per_mass`), entered elements kept in proportion, normalised, then
  `matrix.backscatter_coefficient` of the PAP mean atomic number. Composition contrast only; matrix effects
  between phases neglected. Job `bse:<view>` (returns the map or the reason as text), recomputed when its
  signature (composer, bins, avoided elements) changes; grey like the electron image; NaN = no value.
  Rules on counting noise (constants and their reasons at the top of the section in `maptools`):
  (1) an element whose map is within its counting noise at the bin size is kept in proportion (`BseMap.held`, said
  in the note under the maps): mean net counts per bin below `BSE_MIN_MEAN` (1/3) of the counting noise of a bin
  and observed variance below `BSE_STRUCTURE` (2) times the counting variance (a rare phase has a low mean and a
  map that varies: followed); (2) so is an element whose counting noise alone exceeds 1 / `BSE_SEEN_SIGMA` of the
  summed share of an average bin (worst first: boron of a glass binned 4 x 4 passes rule 1 and its noise is half
  the summed share); (3) a pixel or bin has a value only where the summed share is at least `BSE_SEEN_SIGMA` (3)
  times its counting noise (second cube pass with the squared weights of the sum; `BseMap.n_faint`) and the mean
  atomic number lies within the elements of the map; (4) `ValueError` "too few counts per pixel ...: bin the
  pixels" when the share-weighted mean of share / noise is under 3 (most sample pixels would have no value; the
  tile shows the text and the map view adds where the bins are). Every such reason is a `maptools.NoImage` (a
  ValueError): the map view shows only those in the tile, any other exception goes through `Jobs` and is logged.
  `BseMap.left_out`: detected in the whole map and not quantified by the method (no standard for its line): not in
  the image, named in the note (not oxygen when it is there by stoichiometry). Known limits, said in the note and
  the manual, not treated: at reduced counts the map of a rare phase is within its noise by rule 1 (kept in
  proportion until binned: the variance over the whole map is not the strongest test for a few bright pixels); an
  element under 3 sigma in the whole-map spectrum has no share and is not named.
  Do not go back to: scaling every element with a positive mean (0.3.0: a light element with a map mean far below
  its counting noise turned the image into noise; the significance of the map mean is not the test, a mean many
  standard errors above zero over tens of thousands of pixels still divides by almost nothing); side windows for
  the nets of the image (`net_layer`, up to 0.3.1: between O K and Si K no window is free of a line, the one found
  on the flank of O K gave Na, Mg and Al negative nets on a real map whose fit holds them at tens of sigma, and F K
  was negative on every real map surveyed); a mean threshold of 3 or the variance rule alone (they hold elements
  that do differ between phases: phase means off by a tenth to a sixth of the contrast on the simulated maps, for
  the same error per pixel); values where nothing is detected (a hole and the mount filled with speckles from the
  lightest to the heaviest element, which set the grey scale). Measured on real maps of two files and kept as a
  caution for everything that assumes Poisson counts in a map (these rules, the sigma of a spectrum summed from
  pixels, the chi-square of `core/homogeneity.py`): the cubes hold many more counts of 2 in a channel of a pixel
  than pairs of photons give (about a quarter of the events above 2.6 keV, almost none below 0.25 keV; the total
  counts of a pixel are a little under Poisson on a uniform field), so the variance of a structureless net map is
  1.0 to 1.4 times its Poisson variance at every bin size: under `BSE_STRUCTURE`, and 3 sigma is 2.5 to 3 true
  sigma. Cause in the acquisition not known; effect on the homogeneity verdicts NOT studied (OPEN). `avoid_z` of
  `bse_map` and `net_variance_from_windows` are no longer used by the
  app (kept; the second has its test). The fixture maps hold about 30 counts per pixel: no image under these rules
  at any bin size, so the GUI test switches `BSE_SEEN_SIGMA` off for the layer plumbing and checks the refusal at
  the end. Real-map surveys: ignored `docs/dumps/bse_map_*_survey_*.txt`. Tests: `tests/test_calculated_bse.py`
  (nets against the fit, the matrix form and the truth of a simulated map of known phases, `_simulated_map(seed,
  scale)`, also with the pixel spectra cut on a peak; the image against its definition pixel by pixel on a part
  of 59 x 79 pixels read in several blocks, `_part`, and against the closed-form coefficient of each phase, at
  full counts and at a tenth of them binned).
- Labels of escape and sum peaks (2026-12-30): `identify.Artefact.key` names one escape or sum peak as text,
  `identify.artefact_of(key, beam_kev)` gives it back at a beam energy (None when it does not exist there).
  `ElementSet.labels / has_label / set_labels / toggle_label / clear_labels / label_markers(beam_kev, emin, emax)`:
  kept for the session, independent of the marks, not in the settings. Drawn by `plotkit.element_markers` (rank 0,
  dotted, with the name) on every spectrum and passed to the figure as `SpectrumPlotOptions.peak_labels`
  (`views/spectra.spectrum_request`, `views/line`). Set from the Identify list (`elements_panel.ROLE_KEY` rows),
  `plotkit.add_label_menu` (right-click > Label a peak here, in the three views), the Auto ID note
  (`ElementsPanel.auto_label_keys`), removed by Lines ▾ > Remove the peak labels.
  Lines ▾ > Sum peaks draws `identify.sum_peaks_shown(spectra, zs, beam)`, not every pair (`sum_peaks`: 360
  markers for nineteen elements at 20 kV): `element_markers(..., spectra)` gets the spectra of the plot from the
  view. A sum peak goes as the product of its two lines, so `line_strengths(spec, lines)` ranks them (place =
  the highest channel of the spectrum within half a width, over the fit's search range for a K line below
  `fitnet.LOW_LINE_KEV`, and a channel on each side of the nearest one at least; size = the top-hat
  filtered height there times the width; 0 when that channel is at
  the edge of the window or under `SUM_LINE_SIGMA`), pairs down to `SUM_SHOWN_SHARE` of the largest product
  (twice for two different peaks; two lines within half a width are one peak, once),
  one per place, `SUM_SHOWN_MAX` at most; menu tooltip `SUM_SHOWN_NOTE`. The spectra are those of the
  curves drawn: `MapView.spectra_drawn()` / `LineView.spectra_drawn()` (the whole map or the line sum when
  it is drawn beside a selection), not `spectra_held()`. Display choices, each with its reason
  in the module. Do not go back to: no edge rule (Ti Lα on the rise of O Kα read as strong as oxygen on a real
  map); the place read off the filtered spectrum (under C K, on the low-energy shelf, its highest point lay
  beyond the search range and carbon dropped out). Auto ID does not use this list. Tests:
  `test_the_sum_peaks_drawn_are_those_of_the_strong_lines_of_the_spectrum` (tests/test_identify.py, against
  the areas put in a spectrum), `test_the_sum_peaks_option_draws_a_dozen_markers_at_most` (tests/test_layout.py).
- RGB suggestions of a map (2026-12-30; `core/maptools.py`, last section; Channels ▾ > Suggest combinations;
  tests `tests/test_rgb_suggestions.py`): `rgb_suggestions(layers, pixel_um, max_n)` -> `RgbSuggestions`
  (`suggestions`, `pictures`, `flat`, `pending`, `summary()`, `details()`). (1) `map_structure(values, rows, cols)`:
  blocks of pixels (`RGB_BLOCKS` along the longer side, at least `RGB_MIN_BLOCKS` blocks), each block split into its
  pixels of even and odd row + column; the covariance of the two half means over the blocks is the variance of the
  sample alone, the rest is noise; reliability by Spearman-Brown, contrast = sqrt(sample variance) / |mean|. No
  noise model: the cubes are not exactly Poisson (Calculated BSE, above). Checked against the closed form for
  Poisson and for doubled counts. A map counts from `RGB_MIN_RELIABILITY` and `RGB_MIN_CONTRAST`. (2) Maps whose
  block means go together (correlation corrected for the two reliabilities >= `RGB_SAME`) are one picture, led by
  the most reliable. (3) Combinations of three pictures ranked by the product of (1 - max(r, 0)) over the pairs
  times the lowest reliability; a picture is in at most `RGB_REPEAT` combinations and weighs `RGB_SHOWN` less each
  time it is shown; `RGB_MAX` combinations; two pictures -> magenta / green. (4) Channels by area: smallest green,
  largest blue (ITU-R BT.709 luma weights). Do not go back to: the determinant of the correlation matrix as the
  score (0 for three phases that exclude each other, the best case); no limit per picture (the mount, bright
  everywhere the sample is not, was in every combination of a real map); a Poisson test of the variance. Made from
  the maps as shown (net maps when background subtraction is on); count maps carry the continuum, so every map of
  a sample on a mount shows structure: said in the manual (run on a real map both ways: with net maps the weak
  traces, whose count maps only showed the outline of the sample, have no structure and drop out). GUI
  (`views/map.py`): `MapView.rgb_suggestions()` (cached on the layer arrays), `_rgb_default()` (first suggestion
  until the user chooses channels, `_rgb_chosen`), `set_rgb_gallery`, `use_suggestion(i)`, `_gallery_specs()`
  (tile keys `rgbs:<i>`), export kind `map_rgb_suggestions`. While maps are pending the gallery stays on and says
  how many are to go (`redraw` switches it off only when none is pending and nothing can be shown); `rebuild`
  resets `_rgb_chosen` when none of the chosen keys exists any more. A menu action is connected with a lambda that takes
  `checked`: `addAction(text, slot)` calls a slot that needs the argument without it.
- Element maps from the peak fit (2026-12-30; `core/maptools.py`, section "maps from the fit"; tests
  `tests/test_fit_maps.py`): `fit_layers(an, zs, beam_kev)` -> `FitMaps(layers, skipped, shared)`. The fit of
  the whole-map spectrum (`fitnet.fit(sp, display_families(zs, beam), companions=True)`) gives one row of
  weights per solved family (`fitnet.net_weights`, as for the Calculated BSE); a `Layer` with `weights` is
  computed by `compute_layers` in one `weighted_maps` pass before the window layers. Correlation of the
  counting errors of two nets = cov / sqrt(var var) with cov = (w * counts) @ w.T: families connected at
  `FIT_SHARED` (0.8) or more cannot be told apart and come as ONE layer of their summed weights (key
  `fit:A+B`, title `A + B`, `FitMaps.shared`); the threshold sits in the gap measured on a real map between
  pairs that share a peak and resolved neighbours (numbers in the ignored notes). A marked element with no
  map is in `skipped` with its reason (no line excited, no peak, lines above the pixel spectra, not fitted, a
  whole-map net below minus `fitnet.SECONDARY_MIN_SIGMA` sigma). GUI (`views/map.py`): Display ▾ > Element
  maps = `ELEMENT_MAPS` (counts / net = side windows / fit), `MapView.element_maps()`,
  `set_element_maps(key)`; a fit that cannot be made (ValueError, or no beam energy: `_fit_refused`) falls
  back to the side-window nets, or to the stored counts without a beam energy, and says so in the note.
  Computed maps are cached under `MapView._cache_key(ly)`: the layer key AND what the values come from
  (digest of the weights, or the windows). Do not cache under the layer key alone: a map of the fit keeps
  its key while its weights change with every marked element, and a net map while its side windows move
  (the pixels of the former marks stayed under the new note, in the view and its exports); `CACHE_SPARE`
  maps that are not shown are kept. `SUGGEST_FROM = "fit"`: Channels ▾ > Suggest combinations switches
  count maps to the peak fit through `set_element_maps` (the keys of the single map and of the channels
  are checked by `rebuild`), in ONE status message with what comes of the suggestions (the status bar
  keeps the last message); when the fit refuses, the view is set to the side-window nets and says that
  (maps already net are kept): on count maps every element of one
  unresolved peak showed the same picture and the continuum drew the outline of the sample for absent
  elements. `tests/test_rgb_suggestions.py` sets it to "" (its tests inject simulated maps). Do not map each
  family of a group on its own: the per-pixel noise of two families of one peak was three to four times that
  of their sum on the real map, and one of them went negative. Display levels of a net map, automatic contrast:
  `imagekit.net_levels(values, noise)` (`MapView.levels_of`): black at zero, white at the 99.5th percentile
  and not under `NET_WHITE_SIGMA` (5) times `Layer.noise`, the counting sigma of a pixel of average counts
  that `fit_layers` gives each map (sqrt((w ** 2) @ counts / pixels); None for the side-window nets, whose
  black level alone moves). Display only. Do not go back to the plain percentile levels for these maps: the
  maps of six marked elements that are not in a real sample filled their tiles with noise stretched from
  black to white, as full as the maps of the sample.
- Layout of the views (2026-12-30 review; tests `tests/test_layout.py`): (1) one line under a view,
  `widgets.NoteLine` (`setText(text, short, parts)`: the short form is shown with a Details link; `show_details()`
  opens every sentence in a non-modal `NotesWindow`); `DocumentView.note` is one and `MapView._note_short()` writes
  the short form. Do not go back to a wrapping label under the maps: with a calculated layer and hidden maps it
  took a third of the view. (2) Composition tab: the table, and its messages behind
  `CompositionPanel.notes_button` (`_set_notes`, `note_counts()`, text "Notes" / "! N to check" / "✗ N to check",
  `show_notes()` window whose links the panel still handles). (3) Map tiles are all the same size:
  `TileCanvas._size_cells()` gives every cell the width and height computed from the canvas (`TITLE_PX`,
  `GAP_PX`), not what the grid layout hands out. (4) The black under an image is `Tile.backing`, a rectangle over
  the image extent (a pixel without a value is dark in both schemes); not the background of the box (black bands
  beside an image narrower than its cell). (5) Profile tab: `ProfilePanel.legend_columns`, and
  `MapView.profile_layers()` leaves Total counts out in grid mode (it set the scale of every profile). (6)
  Spectrum: a drag on an axis scrolls along it (`_SpectrumBox.mouseDragEvent(ev, axis)`); `MapView.view_all_button`
  next to `keep_box` resets the spectrum only. (7) Line labels: every line is drawn, a label only where it can sit
  within `plotkit.LABEL_REACH_PX` of its line after spreading (`_layout_markers`, main lines first): with twenty
  marked elements the labels fanned over the whole plot. (8) Right-click menus are built by functions that return
  the QMenu (`MapView.tile_menu`, `MapView.spec_menu`, `LineView.spec_menu`, `LineView.profiles_menu`,
  `SpectraView.context_menu`; the `_x_menu` wrappers only call `exec`) and hold at most 12 rows (tested):
  Display ▸ (legend, peak areas, log scale, scale, stack) in the spectrum menus, Spectrum ▸ and Regions ▸ in the
  tile menu. A script never pops a menu or a dialog on the real display: build the menu and read its actions,
  offscreen, with a watchdog. (9) Elements panel: `_share_height` gives the height to the list in use; marked rows
  keep the element colour and say "not resolved from ..." in one calm line (numbers in the tooltip); the Auto ID
  note is one fact per line. (10) `MainWindow._widen_project` (after a window resize to a larger width and at
  show): a Project dock under `NAV_USABLE_PX` gets `NAV_PX` back when the central widget has that much room over
  its minimum. Qt keeps a dock at the size a small window squeezed it to; no minimum width on the dock instead:
  with both docks side by side the window could then not fit a small laptop screen. (11) Composition table:
  `CompositionPanel._size_columns()` (after `render` and at every resize of the table's viewport, by the
  panel's event filter): every column as wide as its cells and header need, then the columns of the spectra
  (`_value_cols`) share the rest equally, never under their numbers nor `VALUE_MIN_PX`; headers are cut with
  … (tooltip = the whole header) before the table scrolls. `_BarDelegate` draws beside each number a bar of
  the cell's `BAR_ROLE` (value over the largest value of the table; none in the depth basis, the total or the
  other columns), only in the room the number leaves (`bar_room`, `BAR_MIN_PX`). Do not use
  `QHeaderView.Stretch` (with many columns it cuts the numbers instead of scrolling) nor ResizeToContents
  alone (the table stood at a third of the tab). (12) `SpectrumPlot.legend_on` is the user's choice (Display >
  Legend, setting `spectrum/legend`); the legend item shows when it is on and says something
  (`_sync_legend`): a view that names a single spectrum in a line beside the plot sets `named_beside` (map and
  line views, `sel_label`), and a legend of one entry is then not shown.
- `edspresso/batch.py`: operations shared by CLI and GUI (spectra/quant/ROI exports, series ROIs)
- `edspresso/data/`: package defaults (`edspresso.mplstyle`, `oxide_valences.json`); user overrides of the same
  name in the config folder (`%APPDATA%\edspresso`, `~/Library/Application Support/edspresso` on macOS,
  `$XDG_CONFIG_HOME/edspresso` on Linux, or `EDSPRESSO_CONFIG_DIR`; tests set it to a temp dir)
- Physical data come only from xraylib via `core/lines.py` (version + citation in `lines.SOURCE`);
  the resolution model constant is cited in `core/spectrum.py`
