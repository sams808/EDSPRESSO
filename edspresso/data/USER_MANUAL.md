# EDSPRESSO user manual

EDSPRESSO opens EDAX APEX projects (`.edaxh5`) and shows everything they hold: electron images with every analysis
outlined, spectra, spectrum maps and line scans. It is made to explore the data, compare spectra, identify elements
and export figures for papers and slides.

Three rules hold everywhere in the program:

- **Measured data are never changed.** A `.edaxh5` file is opened read-only. The only thing ever written into it
  is a name, when a specimen, a field or an analysis is renamed in the Project panel (section 3, *Renaming*): images,
  spectra, maps and every other value stay as APEX wrote them. Exports go to a separate folder (by default a
  `processed` or `figures` folder next to the `raw` folder).
- **Nothing is changed silently.** Normalizations, background subtraction, sums over pixels and colour scales are
  display choices or explicit steps. Each one is written in the JSON record saved with every export.
- **Missing values stay missing.** A value that APEX left at zero because it was not measured (beam current, spot
  size, dead time) is shown as "not recorded", never as 0.

---

## 1. Starting

- **Windows**: run the setup program, then start EDSPRESSO from the Start menu. A portable zip is also available.
- **macOS**: open the DMG, drag EDSPRESSO to Applications, or run `bash install_mac.sh` from the download folder (it
  installs the app and clears the download quarantine).
- **From the source code**: `pip install .` in the repository folder, then `edspresso gui` (or
  `edspresso gui FILE.edaxh5`).

The start page offers **Open…**, the quick start, this manual and the recent files.

## 2. The window

| Part | Where | What it holds |
|---|---|---|
| Project panel | left | Every open file: specimens, fields, and the analyses of each field (areas, spots, maps, line scans). |
| Documents | centre | One tab per item you look at: a field, spectra, a map, a line scan, the Compare tab. |
| Elements panel | right (or a tab beside Project on narrow windows) | The periodic table, the marked elements, and the peak identification list. |
| Details panel | bottom, **hidden by default** | Metadata, the EDAX quant table, checks, and the log. Show it with View > Details panel (Ctrl+3). |
| Status bar | bottom | The value under the mouse (stored counts or stored pixel values, never a display value) and any background work, with a Cancel button. |

**Preview tabs.** A single click in the Project panel opens the item in a *preview* tab, with its title in grey.
The next click replaces the preview. Working in a tab (zooming, selecting, marking) or double-clicking its title
keeps it. To keep an item open from the start, double-click it in the Project panel or choose Open in a new tab
from its right-click menu.

**Panels** can be moved, floated or closed, and View > Reset layout puts them back. The window remembers its size,
its panels, the colour scheme and the text size. A small window squeezes the Project panel; when the window is made
wider again, a Project panel too narrow to show a name gets its usual width back (a panel set to a readable width
stays where it was put).

## 3. Opening files

- File > Open (Ctrl+O), File > Open recent, the start page, or drag one or more `.edaxh5` files onto the window.
- File > **Open folder…** (Ctrl+Shift+O), or a folder dropped onto the window, opens every `.edaxh5` file of that
  folder in name order. Its sub-folders are not searched. A folder with more than 12 projects is opened only after a
  question.
- **Alt+Down** and **Alt+Up** (View > Next analysis, Previous analysis) open the next or the previous analysis of the
  Project panel, as it is listed there (filter applied, every open file): a quick way to look through a session.
- Several files can be open at once. Spectra from different files can be compared in the Compare tab.
- File > Close file closes the file of the active tab and its tabs.

When a file opens, its first field with an image is shown.

### Renaming

A specimen, a field or an analysis can be given another name: right-click it in the Project panel > **Rename…**, or
select it and press **F2**. On a Mac, the menu opens with a Control-click or a two-finger click, and F2 may need the
fn key (fn + F2).

- **The new name is used everywhere**: the Project panel, tab titles, legends, export titles, and the names of
  exported files and folders. Spectra already shown or summed follow.
- **The name is written into the file.** Only the name of that item changes (its `Name`). Images, spectra, maps,
  quant results and every other value are not touched, and the item keeps its place in the file. After each rename
  the file is read again and compared with what it held before: any other difference is reported.
- **The original name is kept in the file**, next to the new one, the first time an item is renamed; later renames
  do not replace it. The tooltip of a renamed item and the Details panel show it. Right-click > **Original name**, or
  Rename with an empty name, writes the original name back and removes the kept copy.
- **When the file cannot be written** (a read-only file or folder, a file open in another program, some network
  drives), it is left exactly as it was and the name is kept in this app only, on this computer. A message says
  so, and the tooltip of the item then gives its name in the file. To put the name into the file later, rename the
  item again (F2, then Enter) once the file can be written.
- A name cannot hold " / " or ", " (with their spaces): they separate the parts of a spectrum's name. Two items
  whose exports would go to the same folder or file cannot have the same name.
- A rename waits for background work on the file to finish; when that takes more than a few seconds, a message asks
  to rename again later.
- The name is written into the file itself, with no copy made: a write cut short (power, a drive that disconnects)
  can damage a file. If the file cannot be opened again after a rename, it is closed and a message says so.
- How APEX shows a file renamed this way has not been verified. Keep an untouched copy of a file that matters, or
  that has to be opened in APEX again.

### Project overview

Tools > **Project overview…** lists every analysis of the file of the active tab in one table: specimen, field,
analysis, kind (spectrum, map, line scan), beam energy, live time, total counts, count rate, dead time and the
elements EDAX identified, as the file records them (a value the file does not hold reads "not recorded"). The line
under the table gives the beam energies used in the file. Double-click a row to open that analysis.

When elements are marked, the table has one more column per element: its net count rate in every analysis (for a
map or a line scan, in its sum spectrum), ± the counting uncertainty, from the same peak fit as the Net intensities
tab. It shows at a glance where an element is in a whole session. "—" means no line is excited or fitted. Count
rates compare between analyses only at one beam energy and beam current. The columns are those of the elements
marked when the window opens. Right-click the table to copy it (tab-separated or Markdown).

## 4. Fields (the electron image)

A field shows its electron image with every analysis outlined where it was acquired: areas as dashed boxes, spots as
crosses, line scans as lines with a dot at the start.

- **Hover** an outline: its name appears and the status bar names it. **Click** it to open that analysis (its
  spectrum, map or line scan). **Ctrl + click** adds its spectrum to the Compare tab.
- **Image ▾** (when the field holds more than one electron image, e.g. SE and BSE acquired together) switches
  between them, or shows them **side by side**, zoomed together with the outlines on each. The image last chosen opens
  first in the next field. Export and Raw TIFF use the image on screen; the export dialog can pick another one.
- **Labels ▾** chooses the text next to each outline: full names ("Selected Area 3"), short codes ("SA3", "LM1",
  "L1", "S2"), numbers, or none.
- **Outlines** shows or hides the outlines. Right-click > Outline whole-field analyses also outlines the Full Area
  analyses that cover the whole field.
- **Contrast ▾** sets the display levels: the 0.1 and 99.9 percentiles, the full stored range, or min–max. You can
  also drag the ends of the grey bar. Display levels never change the stored values: the status bar always shows the
  stored value under the mouse.
- **Raw TIFF…** writes the stored image unchanged, with its pixel size in the TIFF resolution tags.

Mouse: wheel = zoom, drag = pan, double-click = the whole image.

**Annotations**: right-click the image > **Annotate** > **Text here…** (a note at that point) or **Marker here** (a
numbered ring: 1, 2, 3…). Right-click an annotation to edit its text, change its colour or delete it. Annotate >
**Show annotations** hides or shows them (they are kept), **Remove all** deletes them. Annotations are kept with the
file: they come back when it is opened again. The figure export draws them when its **Annotations** option is ticked
(they follow the crop and the rotation), and lists each one in the JSON record.

## 5. Spectra

Clicking an area or a spot opens its spectrum. **Ctrl/Shift + click** several analyses in the Project panel, then
right-click > Overlay, to overlay them. **→ Compare** (in map and line-scan views) and Tools > Compare spectra
(Ctrl+K) collect spectra from anywhere into one tab.

### Mouse

| Action | Effect |
|---|---|
| drag | zoom to the dragged energy range (the y axis follows the visible data) |
| wheel | zoom the energy axis around the cursor |
| wheel over the y axis, Shift + wheel | zoom the y axis around the cursor (the y axis then stays where it is put; double-click refits it) |
| Shift + drag | set an energy window (integrate it, normalize to it, or map it in a map view) |
| Ctrl + drag, middle drag | pan |
| drag on an axis | scroll the plot along that axis: the energy axis sideways, the counts axis up and down (the counts axis then stays where it is put; View all or a double-click refits it) |
| click | identify the peak under the cursor (Elements panel) |
| Ctrl + click | add a background point there (see Background below) |
| double-click | the whole spectrum |
| right-click | the menu: identify a peak, label an escape or sum peak, View all, **Display** (legend, peak areas, scale, stack spectra), Background, export; on a curve, also rename it or change its colour |

### Toolbar

- **Linear / Log**: the counts axis. On a log axis, channels with 0 counts are not drawn.
- **Y ▾**: what the y axis shows. The choices are counts as stored, counts per second (divided by the live time),
  counts per second per keV, fraction of the total counts, counts divided by the counts in the energy window, or
  **÷ highest peak** (each spectrum divided by its highest channel above 0.1 keV, so that spectra of very different
  counts compare by shape).
  These are display only, and the choice is recorded in every export.
- **View all**: the whole energy range.

Linear / Log and the legend (shown or hidden) are remembered for every spectrum plot: the next spectrum, map or line
scan opens the way the last one was shown. Axis ranges are not kept, since they differ between spectra.

Line labels. Every line of the marked elements is drawn; its label is written only where it can sit next to its
line. With many marked elements the main lines are named first and the labels of the others appear when the view is
zoomed in. The read-out under the pointer names every line, labelled or not.

Line labels stand in a row along the top, each centred on its line; when labels would touch, they move sideways
and a slanted leader joins each one to its line. The legend sits under the labels (right-click > **Legend** hides it).
Under a map and under a line scan the line above the plot names a single spectrum, so the legend shows there
from two spectra on.

**Peak areas** (right-click > Peak areas, on by default; in map and line-scan spectra too): each marked element's
fitted lines are shaded in the element's colour. Every line of the element's family is included (Ba L: Lα, Lβ1, Lβ2,
Lγ1, Ll; Ca K: Kα and Kβ), and the shaded thickness is the counts the fit gives that element. The fit is filtered
least squares (Schamber 1977), the same as the Composition tab: overlapping peaks are separated by their shapes, so a
small peak on the tail of a big one (F Kα next to O Kα, Co L) gets its own counts. Each band sits on the continuum and
on the overlapping peaks, so it hugs the peak you see. The continuum under it is the one chosen in **Background**
(below); it is drawn only: the fit does not use it, so no net count changes with it (except with the last choice,
"fitted together"). An element with a negative or zero
fitted net is not shaded; its number is in the Net intensities tab. Hover a band to read its net counts. The figure
export has the same option, and its JSON record lists every family, its lines and its net counts.

Two things the fit does on its own:

- **The other families of a marked element.** An element is quantified on one family (Cu K at 20 kV), but its other
  lines are in the spectrum too (Cu L near 0.93 keV). When such a family stands out of what the first fit leaves, it is
  fitted and shaded in the element's colour; its counts are in the tooltip of the band and of the element's cell in
  the Net intensities tab ("also fitted"), and the export record names it. The counts of the family the element is
  quantified on do not change by one digit. The split between overlapping families found this way (Cu L, Zn L
  and Na K share 0.9 to 1.1 keV) is indicative: mark every element you expect there.
- **A light-element line with no peak.** The K lines of B, C, N, O and F sit on a curved part of the spectrum. A marked
  light element whose line shows no peak (under 3 σ above its neighbours) is not fitted: its net is 0 with the
  uncertainty it would have had, nothing is shaded, and the tooltip of its cell and the note of the Composition tab
  say "no peak at the line". Carbon marked on an uncoated, clean region reads 0 instead of a number made of the
  curvature.

A light-element peak often sits a few tens of eV below its tabulated energy (incomplete charge collection); the fit
follows it down to 50 eV below and says so when it reaches that limit.

**Background** (right-click > Background, remembered for every plot) chooses the continuum drawn under the spectra and
the peak areas, as a dashed curve in each spectrum's colour:

| Choice | What is drawn |
|---|---|
| SNIP (automatic) | a clipping filter (Ryan et al. 1988) that follows the floor between the peaks; quick, but it falls below the continuum at high energy |
| Physical continuum (automatic) | the bremsstrahlung of the sample: Kramers' law with Lifshin's correction, times the absorption in the sample (its composition from EDAX's result stored with the spectrum) and the detector window, fitted to the channels free of peaks. It never rises above the spectrum. It gives the **Duane-Hunt limit**, the energy at which the continuum ends |
| Physical, through EDAX's points | the same curve passed through the background points EDAX stored with the spectrum (diamonds) |
| Physical, through my points | the same curve passed through your points (dots): **Ctrl + click** on the spectrum adds one, right-click > Background removes one or all. Points are energies, kept per dataset, and each spectrum's level at a point is the mean of its counts within ±½ FWHM |
| Peaks + physical continuum, fitted together | the peaks of the marked elements and the physical continuum are fitted at once to the spectrum itself (no filter). The Net intensities tab then shows the counts of this fit. The Composition tab keeps the filtered fit |

The detector window in the physical continuum is the one the file records (a silicon nitride film and an aluminium
layer on a silicon grid); the export record says which window was used. Files without that record get no fixed
window, and a carbon and an aluminium layer are fitted instead.

"Fitted together" and the filtered fit usually agree within a few percent on strong, separate peaks. They differ most
for a small peak on the flank of a large one and for the light elements, whose peaks have a tail the Gaussian shape
does not describe. Neither is the reference: compare both when a number matters.

Put your own points where the spectrum shows only continuum: a point on a peak or on its tail cannot be met without the
curve rising above the spectrum, and the hover line says so. Below about 2 keV, a glass spectrum with many marked
elements has almost no channel free of peaks, so the automatic curve follows the SNIP level there; points between the
peaks (for example around 0.9 and 1.3 keV) pin it down.

The **Duane-Hunt limit** should equal the beam energy. The fitted value is usually 0 to 5 % under it and can be up
to 12 % under on a spectrum that does not charge (the model leaves out the detector thickness). Well below it (more
than 15 %), the sample
charges: the electrons land slower, which also changes the peak ratios and therefore the composition. The hover line
of the spectrum and the note under the spectra view say so ("! check: … the sample probably charges"). A charging
spectrum often shows a flat plateau of a few counts per channel from the cut-off up to the beam energy (electrons
landing at full energy elsewhere); the curve includes it.

Right-click > Background > **Show background curve** and **Show EDAX background points** turn the curve and the
diamonds on or off. The figure export has a **Background curve** option; the JSON record gives the method, the fitted
parameters (Duane-Hunt limit included), the points and any problem.

Right-click > Display > **Stack spectra** offsets each spectrum by 10, 25 or 50 % of the highest value (display only;
the offset is written in the legend and in the export record). The spectra under a map and under a line scan have
the same choice, with **Scale** next to it (section 7, Tools).

### Series table

Below the plot, the **Series** tab lists every spectrum: tick to show or hide, double-click a name to rename it,
right-click to show only one, move it up or down, remove it, **rename** it, or give it its own **colour**. A
right-click on a curve of the plot offers the same Rename and Colour for that curve (in map and line-scan views too).
A name or colour given to a stored spectrum is kept: it comes back when the file is opened again (an empty name
restores the stored one; **Default colour** the automatic one). The name is used in the legend, in figure exports and
in data exports. The **Net intensities**
tab gives, for every marked element, the fitted net counts per second of its line family (all its lines) in every
spectrum, ± 1 σ: the shaded peak areas. The ± is the counting noise of the spectrum carried through the fit (the
scatter that repeated acquisitions of the same spectrum would give). It does not say how well the fit describes the
peak (the reduced chi-square and the "!" do), and for two elements whose lines overlap within their width (Si K
with Ta M or W M, P K with Zr L) the split between them is less certain than the ± says. Hover a cell for the
lines, the net counts, the reduced chi-square and the
energy and width refinement. A "!" means a check fired: a strongly negative net (the fit does not describe the
spectrum there: an overlap, or an element that is not marked), or a fit problem such as a refinement at its search
limit (often overlapping L or M lines). The fits run in the background ("…" until they are back). The ROI-window
method (line ± 1 FWHM, background from line-free side windows) is still available from the command line (`--roi`). The **Composition** tab gives the
composition of every shown spectrum side by side (next section).

With two or more spectra, the last row of the Net intensities tab, **Largest difference**, gives for each element
the two shown spectra whose net count rates differ most, in units of the counting uncertainty of their difference,
|a − b| / √(σa² + σb²). Hover the cell for the pair and its values. A value around 1 means the spectra do not differ
beyond counting statistics; a large one, that they do (composition, or beam current: count rates compare only at one
beam energy and beam current). The formula is that of two separate measurements, so the row leaves out what is not
one: unticked spectra, a line with no peak (the cell then reads "no peak", with the ± a net would have had there),
a sum made from the spectra of the list, and a whole map or line scan against one of its own regions. Two regions
of one map are compared as separate measurements: if they share pixels, their difference reads smaller than it is. The tooltip of each net also gives its relative counting uncertainty and, when it is
above 1 %, by how much the live time would have to grow to reach 1 % (the uncertainty falls as 1/√time at a
constant count rate).

**Add up the spectra shown** (right-click the Series table or the plot) adds one more spectrum to the view: the
counts and the live times of the shown spectra, added. It is meant for several acquisitions of one material, to
gain statistics. Only spectra on the same energy axis, at the same beam energy and detector resolution, each
with a live time, are added (nothing is ever resampled), and never two spectra of one map or line scan (the whole
and a region hold the same counts; select one region that covers both instead). The status bar says why when a sum
is refused. When the take-off angles differ, the sum keeps that of the first spectrum and its record says so. The sum behaves like any spectrum (peak fit, Composition tab,
exports, whose record names its parts). A sum already in the list is left out of the next one, and the file is not
changed. Add up spectra of one material only: a sum of unlike spectra has peaks of mixed position and width, which
the peak fit describes less well (on a sum of eight different fields the nets of the main lines stayed within about
1 % of the summed nets, but the split between B K and C K did not hold; the "!" of the Net intensities tab said so).

When the spectra of a view were acquired at different beam energies, the note under the plot says so: line
intensities change with the beam energy, so compare compositions, not peak heights.

### Composition of a region

The **Composition** tab (map view, line-scan view, and Compare/spectra tabs) is a table of the composition of the
marked elements.

- **Basis ▾**: wt % or at % of the elements, oxide wt % or oxide mol % (each cation written as its oxide with the
  valences of Tools > Oxide valences…, O by stoichiometry), **Atoms per formula (N oxygens)** (below), or
  **Analysed depth** (how deep the X-rays of each line come from, see *Analysed depth* below). Changing the basis
  recomputes nothing.
- **Coating ▾**: the conductive coat on the sample: None, C, Au, Au-Pd, Pt, Ir or Cr. The elements of the coat are
  not part of the sample and are left out of the composition (not in the matrix correction, not in the 100 %).
  **C** (the default, the former "Leave out C" box): carbon is left out of the peak fit and of the composition.
  **Au, Au-Pd, Pt, Ir, Cr**: mark the elements of the coat as well. Their peaks are then fitted with the others,
  because they sit on lines of the sample (Au M on P K, Zr L and S K; Pt M and Ir M on P K and Zr L; Cr L on O K;
  Pd L on Cl Kβ): left out of the fit, their counts would be given to those neighbours. Every line family of a
  coat element that the beam excites is fitted (Au L and Au M, Cr K and Cr L), also when its main line is too weak
  to show: at 25 kV a thin gold coat shows its M lines next to P K and no L line. The row of a coat element
  reads "—" and "coating", with the net counts of each family in the tooltip. When an element of the coat is not marked, the
  note says so and offers a Mark link. **None**: every marked element is part of the sample. The note and the
  export say which elements were left out as coating. Limits: the coat also absorbs a little of the sample's
  X-rays, most for the light elements, and this is not corrected; with a Cr coat, chromium is left out even when
  the sample holds some. The choice is remembered.
- **Not measured**: a compound the detector cannot measure but whose content is known, written as its formula and
  its wt % of the whole sample (boron in a borosilicate glass: `B2O3 17.3`; several entries separated by commas).
  It is included in the matrix correction and in the total, and its row reads "entered". In the oxide bases the
  row is the compound as typed, at the wt % typed, whatever the valence table says; the measured oxides share the
  rest. Standards library method only (the other method says in its notes that it leaves the entry out). The
  formula holds one element, alone or with oxygen (`B2O3`, `H2O`, `Li`), and that element cannot be marked at the
  same time. The entry belongs to the tab: it is not remembered between sessions.
- **Density**: the density of the sample in g/cm³ (it is not in the file). It is used by the Analysed depth basis
  and by the depth map only, to write depths in micrometres; nothing is recomputed. Not remembered between
  sessions.
- **Mean** and **SD (n)**: with two spectra or more in the tab, two columns at the right give, for each row, the
  mean of the spectra shown and the standard deviation between them (n − 1), with the number of spectra in
  brackets. A spectrum where the element is not detected (n.d.) or has no value (—) is left out of the row; the
  tooltip says how many. The tooltip also gives the standard error of the mean (SD/√n) and compares the scatter
  with what one spectrum can do: "scatter between spectra = k × the counting noise of one spectrum". k about 1 or
  below: the spectra agree as well as their counts allow (the normalisation to 100 % makes a major element scatter
  less than its own peak, so k of spectra that agree is often under 1). k well above 1: they differ (the sample, or
  the conditions, vary).
  A second line gives the same ratio against the ± of one spectrum; that ± also holds the calibration spread,
  which is the same for every spectrum, so this ratio stays small even when the spectra differ. Not shown in the
  Analysed depth basis.
  A spectrum that repeats counts of another one in the table keeps its column and is left out of Mean, SD (n) and
  Δ; the notes say which: a sum (Add up) next to a spectrum it holds, the whole of a map or line scan next to one
  of its regions or points. The same counts twice are not two measurements. Regions of one map count as separate
  measurements, which is true when they do not overlap.
- **Atoms per formula (N oxygens)** (Basis ▾): the composition written as a formula, the way mineral and glass
  formulas are calculated: atoms of each cation for a chosen number of oxygens. Type that number in **O per
  formula** (8 for a feldspar, 4 for an olivine, 6 for a pyroxene, 12 for a garnet). The field shows in this basis
  only and has no default: until it is filled, the table says "Enter the number of oxygens of the formula". Each
  cation brings the oxygen of its oxide (valences of Tools > Oxide valences…; a compound entered as Not measured
  counts as typed). Oxygen is taken by stoichiometry: a measured O is not used and has no row. An element with no
  valence set is shown as "—" and is not in the formula. ± follows the relative uncertainty of the element; Total
  is the sum of the cations (5.00 for an ideal feldspar on 8 oxygens). Not remembered between sessions.
- **O measured / O of the oxides**: when O is marked and quantified and every other quantified element has a
  valence, one line of the note compares the oxygen measured with the oxygen the cations need as oxides, for
  example "O measured / O of the oxides = 1.08 (measured 61.2 at %, 56.7 at % from the valences)". The second
  number is the sum over the cations of at % × valence / 2. A ratio of 1 is a stoichiometric oxide. The line gives
  no verdict: water, carbonate, a valence other than the table's (FeO against Fe2O3) and the calibration of the
  O K line all move it. Nothing is written when O is not measured or when a valence is missing.
- **Nominal**: the composition the sample should have (batched, certified, expected), typed as compounds and their
  wt %: `SiO2 70, Na2O 15, CaO 10, Al2O3 5`. The numbers are taken as wt % of the compounds as typed and
  normalised to 100 (the note gives the typed total). In the wt %, at % and oxide bases the table then shows two
  more columns: **Nominal**, converted to the basis shown, and **Δ** = mean of the spectra shown − nominal, in the
  unit of the basis. The nominal is normalised over the rows of the table, as the measured values are: an element
  of the nominal with no row in the table (B when it is neither marked nor entered as Not measured; O in the
  element bases when O is not marked) is left out, and the note names it. A compound entered as Not measured
  must therefore be in the nominal as well. The tooltip of Δ compares the difference with the ± of one spectrum
  (counting noise and calibration spread: the yardstick for a comparison with a nominal value) and, with two
  spectra or more, with the SD between them. Spectra of a homogeneous sample agree closely, so Δ can be many SDs
  and still lie within the accuracy of the calibration. Nothing is recomputed. The field shows in the bases that
  use it; it is not remembered between sessions.
- **Copy** pastes into Excel; **Export…** writes every basis as CSV with a JSON record of the method and the
  calibration.

- **Method ▾**: where the sensitivities come from (below). **EDAX results in this file** needs no preparation;
  **Standards library** needs a library built once from measured standards.

How it is computed. The net counts of each element are fitted on the selection's own spectrum (top-hat filtered
least squares, Schamber 1977: Gaussian line references at xraylib energies, widths from the detector
resolution, a small energy and width correction refined per spectrum; the light-element lines below 1 keV get their
own position and width, because detectors record them slightly low and broad).

*EDAX results in this file.* The file does not store APEX's k-ratios or ZAF factors, so the counts are turned into
weight fractions with sensitivities learned from the file itself: every EDAX quantification at the same beam energy
gives net counts and EDAX weight fractions, and one factor per element is fitted to all of them. The result
therefore follows EDAX's standardless quantification; it is not an independent ZAF correction.

*Standards library.* Each element has a reference intensity measured on standards of known composition (counts per
second per nA that the pure element would give), and the composition is computed with a matrix correction of its
own (XPP, Pouchou & Pichoir 1991, with Reed's characteristic fluorescence). A sample spectrum carries no beam
current, so the result is normalized to 100 % over the marked elements: an element that is not marked or cannot be
measured (B, Li, H) is missing from the total, and the others are too high by that share; it is missing from the
matrix correction as well, which moves the soft lines by a few % in a boron-rich glass (docs/STANDARDS.md, Limits).
When its content is known, **Not measured** puts it back in both: the measured elements then share what is left of
the 100 %, and the result is as good as the entered value. When O is marked, the oxygen of an entered compound is
part of the measured oxygen and is not added a second time.
When O is not marked it is
taken by stoichiometry for the matrix correction; mark O to use the measured oxygen instead. The library must have
been measured at the same take-off angle; the note says when it was not. The note gives, per
element, the error found when each standard is quantified from the others: that is the accuracy to expect. Building
a library: section 15.

*Another beam energy.* A sample measured at a beam energy with no library of its own is quantified with the nearest
library, its references converted to the sample's energy by calculation (how much more or less a pure element
emits there, from the same model). This is done without asking; a plain note under the table says so and names the
energy of the standards. It is an estimate: the
conversion has not been validated on standards measured at two beam energies, and its error is not in the ±. An
element whose line changes between the two energies (Fe: K line at 20 kV, L line at 10 kV) has no reference and is
shown as "—". A line close to its excitation threshold is named in the note: it is weak and depends strongly on
the exact beam energy. A library measured at the energy of the samples removes these limits.

- The note under the table lists, per element, how many analyses (or standards) calibrated it and the
  leave-one-out error (each analysis or standard predicted from the others). That error is the realistic accuracy of
  a region's composition.
- An element with no calibration (never quantified by EDAX at that beam energy, or never above the noise) is
  shown as "—" and left out of the totals; the note says why. **n.d.** = not detected (net counts below 3 σ).
- ± is 1 σ: counting statistics of the fitted peak combined with the calibration spread.
- A single pixel holds few counts: its composition is noisy. Sum pixels (Box, Lasso) for numbers worth quoting.
- Light elements (B, C, N, O, F) carry the largest errors; B is often not measurable at all.
- **What the marked elements leave out.** The tab reads the search of Auto ID (section 6), run on each spectrum
  of the table: there is one check in the app, not two with different thresholds. An element that Auto ID finds
  and that is not marked gives one message, *X is seen in the spectrum (line, N sigma) and is not marked: it is
  not in the composition*, with a **Mark X** link; a peak that nothing explains gives one too (also when a
  marked element has a weak line there that the fit does not fill). They are counted
  on the button at the top right (*! N to check*): a small sign, and the table stays the tab. With every element
  of Auto ID's list marked there is no such message. Auto ID searches without knowing the marks, so each
  element it finds that is not marked is then judged against the peak fit of the marked elements: the
  message is given when that fit leaves a peak at its line. When the fit leaves none and the peak stands at
  an α or β line of a marked element (S Kα when Mo is marked for it and the peak is small), the peak is in
  the fit under that name: a plain note, nothing to check, since which of the two it is can only be decided
  by the user. When a marked line stands there and the fit still leaves a peak (a large sulfur peak has not
  the shape of the Mo L lines), the message says so. When weaker lines of a marked element account for the
  peak (the minor M lines of a gold coat, which a search from nothing reads as other elements), nothing is
  said. The element of the coat chosen in Coating and the compounds entered as Not measured are taken as
  known and are not reported. The many spectra behind a map layer (Analysed depth, Calculated BSE) are not
  searched.
- The table takes the width of the tab: the columns of the spectra share it equally, and a bar beside each
  number shows the value against the largest value of the table (one scale for all the spectra shown; no bars
  in the Analysed depth basis). With many spectra the long headers are cut with … (the tooltip has the whole
  name), and the table scrolls sideways before a number would be cut.
- Notes that hold for several spectra are written once ("All 3 spectra: …").
- The tab shows the table; its messages (method, calibration, remarks, what to check) are behind the button at the
  top right. It reads **Notes** when nothing asks for attention, **! N to check** when N messages do, and
  **✗ N to check** when one of them is an impossible result. Its tooltip gives the first of them; a click opens
  them all in a window that stays open beside the app and follows the selection. The links of the notes (Mark X)
  work from that window.

### Analysed depth

How deep a spectrum looks into the sample depends on the beam energy, on the line and on the material. The
**Analysed depth** basis of the Composition tab gives it for every spectrum of the tab (whole map, pixel, box,
lasso, kept regions, compared spectra), each in the composition found for that spectrum:

- one row per line: the depth from the surface above which 90 % of the X-rays of that line that reach the detector
  are produced. The tooltip of a cell gives the same depth before absorption (X-rays generated). A soft line (O K,
  Na K) comes from nearer the surface than a hard one: its deeper part is absorbed on the way out;
- **Electron range**: how deep the beam electrons go, the outer limit of everything the spectrum can hold.

The depths are **mass depths** in µg/cm² (depth × density), which need no density. With a **Density** typed in the
tab, a second column gives micrometres (µm = µg/cm² / (100 × density in g/cm³)). One density holds for every
spectrum of the tab.

The X-ray depths come from the depth distribution of the XPP model (Pouchou & Pichoir 1991), the one of the matrix
correction, with absorption along the take-off direction; the electron range is that of Kanaya & Okayama (1972).
Oxygen that is not marked is added to the material by stoichiometry (valence table), and compounds entered as Not
measured are part of it; the note says so.

On a map, **Display ▾ > Analysed depth** adds a layer with the depth of one line, or the electron range, over the
map (µg/cm², or micrometres with the Density of the Composition tab):

- **By blocks of pixels**: the map is cut into about 300 blocks (about 1 200 with **finer**), each holding at least
  1 000 counts; each block gets the depth of the composition of its summed spectrum, computed like the Composition
  tab does (same method, elements and entries). It runs in the background, 0.1 to 0.2 s per block, and can be
  cancelled from the status bar. Single pixels are not computed one by one: a pixel holds too few counts for a
  composition (click a pixel to see its own, noisy, depth in the Composition tab).
- **By kept region**: one depth per kept region, from its summed spectrum; pixels outside every region have no
  value.

A block or a region where no composition is found has no value (blank); the line under the maps counts them.
Changing the marked elements, the method or the Not measured entry computes the layer again.

Limits to keep in mind:

- The sample is taken as flat and homogeneous over the depth. A coating, a surface layer, a film or a grain thinner
  than the depth is not described as a layer.
- These are model values, not measurements. For K lines in light materials (Al, Si, SiO2) from 5 to 20 kV, the
  depth holding 99 % of the generated X-rays agrees within 30 % with the empirical X-ray range of Andersen & Hasler
  (1966); lines excited close to their threshold and heavy materials are less certain.
- Only the depth is given, not the width of the analysed volume. X-rays produced by fluorescence, which can come
  from deeper, are not counted.

## 6. Identifying elements

1. **Click a peak** in any spectrum. The Elements panel lists every line within one detector FWHM of that energy,
   best match first. The list also shows the escape and sum peaks of the elements already marked (rows with ◇:
   *Escape and sum peaks* below).
2. **Hover** a candidate: its lines are drawn dashed on the spectrum. **Click** it to mark the element.
3. A marked element's lines appear on every spectrum. Its map is added to every map view, its profile to every line
   scan, and its net intensity to the Net intensities table.

Other ways to mark or unmark elements:

- **Click a cell** of the periodic table to mark or unmark it. Dimmed cells have no line excited at the beam energy
  of the active view; bold underlined cells are the elements EDAX identified.
- **Right-click a cell** (or a row of the marked list): Mark / Unmark, **Mark only this element**, **Colour of …**
  (any colour, kept between sessions, used on screen and in every figure), Default colour, Unmark all.
- **Right-click a cell > Show the lines of … in the spectrum** zooms the spectrum of the active view on the lines of
  that element, and marks it.
- **Click a row** of the marked list to unmark that element. **Clear** unmarks everything.
- **Tools > Undo marking** (Ctrl+Z) and **Redo marking** (Ctrl+Shift+Z) step back and forward through the last 50
  changes of the marked elements (a click, Auto ID, EDAX set, Clear, a saved set).
- **Tools > Element sets**: *Save the marked elements as…* keeps the marked elements under a name (a glass family,
  an alloy), and choosing a saved set marks exactly its elements. The entry *Marked last with (file)* brings back
  the elements that were marked the last time a view of that file was active; nothing is marked by itself when a
  file opens. *Remove a set* deletes one.
- **Tools > Beam energy check…** lists, for each marked element and each of its line families (K, L, M), the line
  energy, the edge energy, the overvoltage U = beam energy / edge energy at the beam energy of the active view, and
  the beam energy that would give U = 2. U below 1: the line is not excited. The app quantifies an element on its
  first family with U of 2 or more; a family used below that gives a weak peak on a high continuum and is marked
  "!". Use it before a session to choose the beam energy, or after it to see why a line is missing. A list of
  spectra acquired at several beam energies gets one block of rows per beam energy.
- **EDAX set** marks the elements EDAX identified in the active view. In a map or line scan it also marks every
  element with a stored map or profile.
- **Auto ID** finds the elements itself (below).
- **Lines ▾**: draw all lines (default: the α line of each family, with the β line shorter), escape peaks, sum peaks,
  remove the peak labels, or type symbols (Tools > Mark elements by symbol…).

The marked list is also the legend of the colours: each element is written in its colour. Under an element it says
*not resolved from …* when one of its lines is closer to a line of another marked element than the detector FWHM
(the tooltip gives the lines and their distances). Those lines are not resolved, so their intensities should not be
read separately. Below the periodic table the height goes to the list in use: the marked elements, or the candidates
of a clicked peak.

### Escape and sum peaks

Two kinds of peaks are not elements. An **escape peak** lies 1.74 keV below a line: some of the photons absorbed in
the silicon of the detector lose a Si Kα photon on the way. A **sum peak** lies at the sum of two line energies: two
photons arrived so close together that they were counted as one.

- Lines ▾ > **Escape peaks** draws the escape peaks of the marked lines. **Sum peaks** draws the sum peaks that
  can stand out of the spectra drawn in the plot (under a map or a line scan, the whole map or the line sum
  when it is drawn beside a selection), not every pair of marked lines (nineteen marked elements have several
  hundred pairs). The size of a sum peak goes as the product of its two peaks, so a pair counts when both of its
  lines have a peak of their own in the spectrum and their product reaches 1 % of the largest one; one marker
  per place, twelve at most. Any other pair can still be labelled by hand (next point), and Auto ID reads every
  pair of the lines it found whatever is drawn.
- To name one peak in the spectra: click it, then click its ◇ row in the *Identify a peak* list (◆ = labelled; the
  row of an escape peak gives the share of the parent line the app calculates for it); or right-click the peak >
  **Label a peak here**; or the *label them* link of the Auto ID note, which labels the peaks its report lists.
  A labelled peak is drawn dotted with its name ("Fe Kα esc", "Si Kα ×2") in every spectrum of the session and in
  exported spectrum figures. Lines ▾ > **Remove the peak labels**, or the same menu and rows again, take them away.
- The size of an escape peak is calculated, not fitted: about 1.6 % of the parent line just above the Si K edge,
  0.6 % at 4.5 keV, 0.3 % at 6.4 keV and 0.1 % at 10 keV (a photon absorbed in thick silicon, the Si Kα photon lost
  through the entrance face; silicon data from xraylib). This is the expression of Reed and Ware, *J. Phys. E:
  Sci. Instrum.* 5 (1972) 582, as printed in NBS Technical Note 1106 (1979) and in Johansson, *X-Ray Spectrom.*
  11 (1982) 194; between 4 and 10 keV it is within 6 % of the sizes calculated and measured in the latter. The
  size of a sum peak depends on the count rate and is
  not calculated from the file: see *Auto ID* below.

### Auto ID

**Auto ID** (Elements panel, next to EDAX set; Tools > Auto ID, Ctrl+I) searches the active view for the elements
whose lines explain its peaks and marks them. It does not use EDAX's list and it never unmarks anything.

- In a **spectra** view it searches the spectra shown. In a **map** it searches the whole-map spectrum, then your
  selection and kept regions, then about 16 blocks of pixels: an element held by a few pixels is diluted in the sum
  and shows in its block. In a **line scan** it searches the line sum, the clicked point and 8 stretches of the line.
  The report says in which part an element was found.
- The result is written under the buttons, one fact per line: the elements found; those **to check**, each with its
  reason in a word or two (*11 σ*: detected, not far above the threshold; *or Mo*: another element fits that peak
  better; *escape peak*, *sum peak?*: part of the peak can be an artefact of a stronger line); those that are only
  **possible**; the peaks nothing explains; the elements you had marked that the search did not find, with a link
  to unmark them; and the number of escape and sum peaks of the found lines, with a link that labels them in the
  spectra. The tooltip of the note gives the sentence behind each reason. **Report** opens the full text, which you
  can copy: line, net counts and σ of each element, its other line families seen, what to check and why, the
  escape and sum peaks, the small peaks, the method. The elements of the possible list are links: a click marks one.
- In a view with several spectra (a list of analyses, the Compare tab), each spectrum shown is searched on its own,
  from nothing: what one sample holds says nothing about the next. The report says in which spectra each element was
  found. The note is removed when the list of shown spectra changes: run Auto ID again.

How it decides. It takes the strongest peak left, tries every element with an α or β line there, and keeps the one
whose whole line family fits best. An element counts only when its main line at this beam energy is detected (a peak
at Fe Lα is not iron when Fe Kα is excited and absent). When two elements fit one peak equally well, the K line is
kept before an L line and an L line before an M line (Al Kα before Br Lα), and the other reading is listed as a
doubt. An element is named as possible, and not marked, when one peak cannot decide:

- the peak can also be a line of an element already found (N Kα on Ti Ll, V Kα on a weak Ba L line, P Kα on an Au M
  line) and no other line of the candidate is seen;
- its only line lies below 0.25 keV, where the L and M lines of many elements crowd (B Kα);
- a small peak at 1.74 keV when no silicon is found otherwise: the detector's own silicon gives one.

An element is also only named as possible when its main line lies outside the acquired energy range (bromine at
30 kV on a spectrum that stops at 10 keV: Br Kα is not there to confirm it), and when only its β line is at a peak
while its α line would lie under a line of an element already found (W Mβ beside Si Kα). When the file does not
record the beam energy, the report says so: lines are then chosen as if it were the end of the energy axis.

What the report adds to the list.

- **Clear / To check.** An element is *clear* when its main line stands 15 σ or more out and nothing else competes
  for its peak. It is listed *to check* when it is detected below that, when another element fits the peak better
  (the simpler reading was kept: a K line before an L line), or when an escape or sum peak can account for part of
  its line. To check is not a doubt on the detection threshold itself: the element is marked either way.
- **Escape peaks** are calculated from every found line (*Escape and sum peaks* above), so the search knows how
  many counts to expect 1.74 keV below a strong line and does not take them for an element. The report gives the
  calculated counts next to what is seen there. A peak of more than twice the calculated size is *more than an
  escape peak*: it is searched like any other peak.
- **Sum peaks.** The size of a sum peak is the pair time × the two count rates. For every sum peak that stands in
  the spectrum, the report gives the pair time it would need. Real sum peaks of one spectrum need about the same
  time, and the smallest time allowed by the places where no sum peak is seen is an upper bound (places on the
  flank of a strong line, where a small peak cannot be read, are left out). A peak that needs more than three
  times that bound is *not a sum peak, or not only*: it is counted with the peaks nothing explains. An element
  whose line stands where the sum peak of two other lines falls is listed to check (*sum peak?*) when the bound
  allows that sum peak a fifth of its line or more, with the largest share it can have; with no live time in the
  file the size cannot be given, and the report says so.
- **A peak counts as an escape or sum peak only when it is centred on the calculated place.** A line half a
  detector width beside it is searched as an element.
- **Peaks nothing explains.** Every peak that was searched and that no element, escape or sum peak accounts for is
  listed with its energy, from 1 keV up. Two kinds of leftover are listed apart, under *Residual of the fit
  searched without result, not counted as a peak*: below 1 keV (the shelf and the small shifts of the
  light-element lines) and at a line of a found element (tabulated line ratios and the line shape are not exact).
- **Several spectra searched each on its own** (a list of spectra): an element found in more than one keeps the
  checks of each, with the name of the spectrum in front.
- **Small peaks.** A peak under 0.05 % of the counts is not searched: the search would name an element for every
  bump. The report lists these peaks with their energy and the lines that lie there, so that a trace element can be
  marked by hand.
- **A peak on the flank of a stronger one** can be the tail of that line and is then not searched. Within two
  detector widths below a strong peak it must reach 10 % of it; further down, below a peak above 1 keV, 3 % is
  enough (a strong line leaves much less there), and above a strong peak 2 %.

What it does not do. It marks what is clearly there (a peak 8 σ out and at least 0.05 % of the counts): a trace
element can be missed. On mineral and metal standards it found every element above 1 wt% except two that share a
peak with a major line (Hf next to Si and Zr, Sr next to Si). Noble gases and the short-lived elements are never
proposed. Read the to-check and possible lists, and check the result against what the sample can hold.

Line energies come from xraylib, and the detector resolution model is Fiori & Newbury (1978) with the Mn Kα FWHM
stored in the file.

## 7. Maps

A spectrum map opens the map explorer. Its maps follow the marked elements: unmarking an element removes its map,
and marking one adds it. Opening a map marks the elements of its stored maps (added to what is already marked).

The line under the maps gives the facts of the map in a few words (pixels, pixel size, dwell, anything left out or
still being computed: stored maps hidden because their element is not marked, a calculated layer without a value).
**Details**, or a click on the line, opens the full sentences in a window that stays open beside the app.

### Modes

- **Grid**: every map side by side, all the same size, zooming together. Right-click a map: show it large, hide it
  here, unmark its element everywhere, or > **Spectrum** for the spectrum of its brightest 5, 10 or 25 % of pixels.
- **Single**: one map large with its colour bar. Drag the bar's ends to set the contrast. **Layer ▾** chooses the
  map.
- **RGB**: three maps as the red, green and blue of one image. **Channels ▾** chooses them, or suggests some.

**Channels ▾ > Suggest combinations** shows several red-green-blue images side by side (up to six), chosen from the
element maps **from the peak fit** (*Element maps* below): when the maps shown are count maps, asking for the
suggestions switches them to the peak fit and the status bar says so (Display ▾ > Element maps goes back); maps
already background-subtracted with side windows are used as they are. Right-click one > **Show this combination
alone** (or the *Show alone* entries of Channels ▾) to make it the composite; choosing a channel by hand does the
same. Until a channel is chosen, the composite shown on entering RGB is the first suggestion. While maps are still
being computed the view says how many are to go and shows the combinations when they are ready. How they are chosen:

- A map counts when it shows **structure above its own noise**. The map is cut into blocks of pixels and each block
  into its two interleaved halves; the two half maps hold the same sample and independent noise, so what they have
  in common is the sample. No model of the counting noise is needed. A uniform sample gives no suggestion, and the
  status bar says why.
- Maps that show **the same picture** (their block values go together at 0.9 or more) count once, under the clearest
  of them. The Details of the note list which maps go together: it is often two lines of one element, or lines of
  different elements that the detector does not separate.
- Three pictures make a combination; those that are bright in different places are ranked first, and no picture is
  in more than two combinations. The picture covering the largest area is put in blue and the smallest in green
  (the brightest channel of a screen). With two pictures only, one is shown in magenta (red and blue) and the other
  in green.
- Count maps hold the continuum, which is brighter on a heavier phase: a map of an element that is absent can show
  the outline of the sample, and two elements whose lines overlap show the same picture twice. That is why the
  suggestions are made from the maps of the peak fit: the continuum is out, overlapping lines are separated,
  and lines that cannot be separated come as one map.

### Layers

| Layer | Where it comes from |
|---|---|
| Element maps stored by APEX | the file (counts per pixel in APEX's window, background included) |
| Marked elements without a stored map | recomputed from the spectrum cube: main line ± 1 FWHM |
| Background-subtracted maps (Display ▾ > Element maps) | recomputed: window minus a background from line-free side windows, per pixel; can be negative |
| Maps from the peak fit (Display ▾ > Element maps) | recomputed: the peak fit of the whole-map spectrum applied to every pixel; net counts, overlapping lines separated; can be negative |
| Energy bands | Shift + drag on the map's spectrum: the counts in that band, per pixel |
| Analysed depth (Display ▾) | computed from the composition of each block of pixels or kept region (section 5, *Analysed depth*) |
| Calculated BSE (Display ▾) | computed: the backscatter coefficient of the composition at each pixel (*Calculated BSE* below) |
| Total counts, electron image, APEX phases | the file, as stored |

Maps recomputed from the cube are made in the background, all in one pass, with progress in the status bar.

### Display ▾

The colour table (element colour, viridis, inferno, cividis, grey), the contrast (0.5–99.5 % or min–max), the reset
of dragged levels, the kind of **Element maps** (below), in Single mode the map over the electron image, the
**Calculated BSE** layer (per pixel, or pixels binned 2 × 2 or 4 × 4), the **Analysed depth** layer (a line or the
electron range; by blocks of pixels or by kept region) and the **Homogeneity** test (below).

### Element maps

Display ▾ > **Element maps** chooses what the map of a marked element holds:

- **Counts in the line window**: the counts in the window of its main line (the maps stored by APEX, or
  recomputed from the cube), with the continuum and the neighbouring lines that fall in the window.
- **Background-subtracted (side windows)**: the window minus a background read in line-free windows on both
  sides, per pixel. Lines that overlap stay in each other's maps.
- **From the peak fit**: the peak fit of the whole-map spectrum (the fit of the peak areas of a spectrum: every
  marked line fitted together, positions and widths refined) applied to the spectrum of every pixel, in one
  pass over the cube. Each map holds the net counts of one line family with the lines that overlap it taken
  out. The maps of the pixels add up to the net counts of the fit; a pixel can be negative (noise around zero).

With automatic contrast, a map of net counts (side windows or peak fit) is shown from zero (black) to its
99.5th percentile, and for the maps of the peak fit to no less than five times the counting noise of a
pixel: the map of an element that is not there stays dark instead of showing its noise stretched from
black to white. The values are not changed (the cursor readout, the profiles and the exports hold them),
and the levels of every map are written with an exported figure. Min–max contrast and levels set by hand
are applied as they are.

Lines that the detector cannot tell apart cannot be mapped apart. When the counting errors of two fitted
families go together at 0.8 or more (S Kα and Mo Lα, 14 eV apart), they come as **one map**, titled with both
(*S K + Mo L*), and the line under the maps names the marked elements that stand in one peak: unmark those that
are not in the sample to get the map of the one that is. A marked element without a map is listed with the
reason in the Details of that line: no line excited at this beam energy, no peak at its line in the spectrum of
the whole map, lines above the energy range of the pixel spectra, or a fitted net below zero over the whole map
(often an element that is not in the sample, marked next to a line of one that is). When the fit cannot be made,
the maps are background-subtracted with side windows and the line says so (without a beam energy in the file,
the maps stay the stored counts). The maps of the fit depend on every marked element: they are computed again
when the marks change.

### Calculated BSE

The electron image stored with a map is the one of the detector that was active, often the secondary-electron
detector. Display ▾ > **Calculated BSE** adds an image computed from the spectra of the map that shows what a
backscattered-electron image shows of the composition: heavier places are brighter. It appears next to the
electron image, in grey, and the choice is remembered for the next maps.

What is computed, at each pixel:

1. The composition of the whole map is taken from the Composition tab (its method, its marked elements, its Not
   measured entries).
2. Each measured element's share is scaled by its net-count map divided by the mean of that map: a pixel with
   twice the mean net counts of an element holds twice the whole-map share of it. The net counts of a pixel are
   the peak fit of the whole-map spectrum applied to the spectrum of the pixel: same peak positions and widths,
   overlapping peaks separated. An element between two close peaks (Na, Mg, Al between O and Si) has a map of its
   own, and the net counts of all the pixels add up to the net counts of the Composition tab.
3. Oxygen follows the cations by stoichiometry when it is not quantified itself; an element typed as not measured
   keeps its proportion to the measured ones.
4. The shares are normalised to 1, and the value shown is the backscatter coefficient of that composition (Pouchou
   & Pichoir 1991, the model of the matrix correction).

- **Per pixel** has the full detail and the most noise. **Pixels binned 2 × 2** or **4 × 4** sum the net counts of
  the bin first: half or a quarter of the noise, coarser detail.
- A map with few counts per pixel (a large field, a short map: a few tens of counts per pixel) has no image per
  pixel: the composition of a pixel is then under its own counting noise. The tile says *too few counts per pixel*
  or *no element map stands above its counting noise*, with *bin the pixels*: choose Pixels binned 2 × 2 or 4 × 4.
- It is the composition contrast only: no relief, no shadowing, no crystal-orientation contrast, and not the
  response of a real detector. Grey levels compare within a map; the number under the cursor is the backscatter
  coefficient.
- Taking the net counts as proportional to the concentration neglects the difference of matrix effects between the
  phases of the map: the contrast is right in sign and order, the values are estimates.
- A pixel has a value only where the elements of the composition are detected: their summed share is at least
  3 times its counting noise. A hole, a shadow, the mount around the sample and a pixel with too few counts have
  no value, and neither has a pixel where the counting noise gives a composition that the elements of the map
  cannot make. The note under the maps counts both kinds. Binning leaves fewer of them. Such pixels are left blank:
  they take the colour of the tile's background (light in the light theme, dark in the dark one, white in an
  exported figure), which is not a grey level of the image. A mount that holds a marked element (oxygen in a
  resin) is detected: it shows dark, as the light material it is.
- An element whose own map is within its counting noise is not scaled by that map: it is kept in proportion to the
  other elements, like an element typed as not measured, and the note under the maps names it (*kept in proportion:
  B (its map is within its counting noise)*). This is a light element with few counts per pixel, boron in a glass:
  it is in the composition of the whole map, and dividing its map by a mean close to zero would give it shares of
  several times 100 wt % in either direction. The rule: the mean net counts of a pixel (or bin) are below a third
  of their counting noise, and the map does not vary by more than that noise. Binning brings such an element back
  when its bins hold enough counts; an element of a rare phase, low on average and high in a few places, is
  followed. With few counts per pixel the map of a rare phase can be within its noise too: its element is then
  named as kept in proportion and the bright places of that phase are missing, until the pixels are binned. An
  element is also kept in proportion when the counting noise of its map alone would be more than a
  third of the summed share of an average pixel (*the counting noise of its map would hide the others*): followed,
  it would leave most pixels without a value. An element whose line lies above the energy range of the pixel
  spectra (they are often shorter than the spectrum of the whole map) has no map either (*line above the pixel
  spectra*).
- An element that is detected in the whole-map spectrum and that the method of the Composition tab does not
  quantify (no standard for its line, no result in the file) has no share to scale: it is **not in the image**, and
  the note under the maps names it (*not in the image: …*). When it is a heavy element the brightest places of the
  image are missing. Check the mark first (Auto ID in the Elements panel: the element list stored by the
  acquisition software can name a neighbour of the element that is there), then give it a number: a standard for
  its line, or Method ▾ > EDAX results in this file.
- The Line tool draws profiles of count maps only: the calculated BSE and the analysed depth are not in the Profile
  tab.
- Elements that are not marked are not in it. The data export writes it as a 32-bit TIFF.

### Homogeneity

Display ▾ > **Homogeneity…** (also in the right-click menu of a map) answers one question: is the map uniform, or
does an element change from place to place (phase separation, zoning, a layer)? The test runs in the background for
the elements marked at that moment and opens a window that stays next to the app; run it again after changing the
marks.

For each marked element the map is cut into blocks of pixels, at three block sizes (about 4, 8 and 16 blocks along
the longer side). In every block, the counts in the element's line window are compared with all the other counts of
the same block (chi-square test of homogeneity). One row per element and block size:

- **Block (µm)**: the edge of a block (**Block (px)**, in pixels, when the file holds no pixel size). **χ²**,
  **dof**, **p**: the test. **Scatter ÷ counting**: √(χ²/dof), 1 when the blocks differ only by counting statistics.
- **Result**: *uniform at this scale (scatter = counting statistics)* when p ≥ 0.01; otherwise *varies: 3.2 × the
  counting scatter*, with **Spread (%)**, the block-to-block variation of the element's share that is left once
  counting statistics are removed. **Spread (%)** reads "< x" when the line varies by less than the map can put a
  number on (below **Sees from**): an estimate there reads about the same whatever the true spread.
- **Sees from (%)**: the smallest spread the test would have found nine times in ten with these counts. "Uniform"
  means "no variation above this value", never "no variation at all".
- *too few counts*: a block would hold fewer than 5 expected counts in the window, so the test is not computed at
  that block size. Read the larger blocks, or acquire a longer map.

Reading the result. "Varies" says that a variation is real, not that it is large: **Spread (%)** says how large.
A map with many counts resolves a spread of a percent or less, and on such a map the strong lines of a sample that
looks uniform often read "varies" with a spread of that order (slow drift during the map, a slight tilt or
relief that changes the soft lines more than the hard ones, a faint gradient). Separate phases or a layer give
spreads of tens of percent, growing as the blocks get smaller.

What the test cannot see, and what it does not say:

- A variation smaller than a block averages out inside the block.
- The test compares shares of each block's own spectrum: a change of every channel together (less signal in a
  shadowed place) is not a variation. For the same reason a change of the whole spectrum by one factor is not seen.
- A line window holds the continuum under the peak and any overlapping line (windows that share channels are named
  under the table). "Varies" says that the share of the spectrum in that window changes, not which contribution
  changes. Shares sum to one: one element that varies moves the others.
- With many rows, a few "varies" just under p = 0.01 are expected by chance; the note under the table gives the
  number.

Right-click the table to copy it; **Copy** takes the sentence, the table and the notes.

### Tools

- **Pick**: click a pixel for its spectrum.
- **Box**: drag a rectangle for the summed spectrum of its pixels.
- **Lasso**: draw around a region for the summed spectrum of the pixels inside.
- **Line**: draw a line for the profile of the shown maps along it (Profile tab).

The spectrum of the selection appears under the maps, with the whole-map spectrum scaled to the same live time in
grey. **Keep regions** (box above that spectrum): each new box, lasso or pixel is kept next to the others instead of
replacing the last one; holding **Shift** while drawing keeps one region with the box unticked. **Whole map** (Esc)
returns to the stored sum spectrum (kept regions stay). **→ Compare** sends the shown spectra to the Compare tab.

Kept regions are named R1, R2… and each has its own colour: its outline and name on every map, its curve in the
spectrum, its column in the Composition tab. The **Regions** tab lists them (pixels, counts, what was selected):
double-click a name to rename it, select rows and press Delete (or right-click) to remove them, right-click >
→ Compare. On a map, right-click inside a region > Regions > Remove region, or > Regions > Keep the current selection
to keep the last temporary selection without summing it again. The spectrum export draws every shown region, and the data export
writes each region's spectrum. Live times of summed pixels are nominal (from the dwell time), as APEX stores them. Right-click the spectrum's curve
to rename it or change its colour for this view.

**View all** (next to Keep regions) shows the whole spectrum again after a zoom or a scroll; the maps keep their
own view.

When several spectra are shown together (the whole map, the selection, kept regions), right-click the spectrum >
Display:

- **Scale**: *Counts* (as summed; the whole map is scaled to the live time of the selection), *Counts per second*,
  *Each to its highest peak* (each spectrum divided by its highest channel above 0.1 keV: a pixel and the whole map
  then compare by shape) or *Each to its total counts*.
- **Stack spectra**: *Overlaid*, or each spectrum raised above the one before by 10, 25 or 50 % of the highest value
  drawn; the offset is written in the legend.

Both are display only: peak areas and the background curve follow their spectrum, the composition does not change,
and the spectrum export draws the same scale (recorded in its JSON). The choice is remembered for maps and line
scans.

The **Composition** tab under the maps gives the composition of the current selection (a pixel, a box, a lasso
region, the brightest pixels of a map, or the whole map), and of every kept region side by side.

Right-click a map > **Annotate** puts text notes and numbered markers on the maps, the single map and the RGB
composite (section 4, Annotations; they are kept with the file and drawn in the map export when ticked). See section 5, Composition of a region.

### Profile tab

After a line is drawn with the Line tool, the Profile tab shows the profile of every shown map along it. In the
grid the total counts are not drawn next to element maps (they would set the scale and flatten every other
profile): show Total counts in Single mode for its profile. The legend takes as many columns as it needs. Right-click
the tab for:

- the width summed across the line (1–15 pixels);
- stacked or overlaid profiles;
- each profile divided by its own maximum, so profiles of very different intensity compare on one axis;
- exporting the profile figure, with the map and the line beside it;
- exporting the profile data as CSV.

## 8. Line scans

A line scan shows the field image with the line (start = dot), the element profiles, and a spectrum.

The profiles follow the marked elements, like maps: opening a line scan marks the elements of its stored profiles,
unmarking one hides its profile.

- **Counts / Counts per second**: counts per point as stored, or divided by the dwell time.
- **Stacked / Overlaid**: one row per element, or every profile on one axis with the legend at the right.
- **÷ max**: each profile divided by its own maximum (display only).
- **Ratio ▾**: the ratio of two profiles point by point, with its Poisson 1 σ band.
- **Click** a point of a profile: its spectrum appears below and a cross marks it on the image. **Line sum** (Esc)
  returns to the stored sum spectrum.
- **Composition** tab (next to Spectrum, under the profiles): the composition of the clicked point, or of the line
  sum when no point is chosen, with the same Basis, Coating, Method, Not measured, Density and Nominal as on a map
  (section 5, *Composition of a region*). One point holds few counts: check its ± column before reading a trend.
- Right-click the spectrum > Display > **Scale** and **Stack spectra**: the point and the line sum in counts, counts
  per second, each to its highest peak or to its total counts, overlaid or offset (section 7, Tools).

Profiles follow the marked elements. For a marked element, the profile is the window APEX stored if there is one;
otherwise its main line ± 1 FWHM is summed from the stored point spectra. All profiles are gross counts (background
included), as APEX's are. Every profile has its own colour and its own symbol, so two similar colours can still be
told apart; past twelve profiles the colours repeat, and the later profiles get a dashed line and another symbol.
Symbols are drawn on about thirty points of a long profile; the line goes through every point.

### Fitting a step (interface)

Right-click a profile > **Fit a step (interface): *name*…** fits a step between two levels (a corrosion front, a
diffusion profile, a phase boundary) to the profile under the cursor (the first profile when the cursor is on none),
over the distance range in view: zoom on one interface first. The fitted curve is drawn dashed over the profile
until **Clear the fit**; the numbers go to a window that stays open (right-click to copy) and to the note under the
view.

- **Position x0**, **10–90 % width** (the distance over which the profile goes from 10 % to 90 % of the step), the
  **low** and **high levels** and the **step height**, each with its ± (1 σ, counting statistics only); the reduced
  chi-square; and the residual of every point in units of its σ.
- *not resolved: a step with no width fits these points as well*: the transition is narrower than the points can
  show (it falls between two points, or one point alone lies on it, which fixes no width). The window then gives an
  upper bound for the width (95 %) and the interval that holds x0, not a width. A width is given only when the
  points are clearly better fitted with one than by a sharp step.
- *no step detected*: the best step is not above the noise (3 σ, allowing for every place it could sit at). Nothing
  is drawn.
- *too few points* (fewer than 8 in view) and *not converged* (for example a step cut by the edge of the range: both
  levels must be in view): nothing is drawn.
- *not one clean step*, next to the reduced chi-square: the points do not follow a single step within their counting
  statistics (two interfaces in view, a gradient, a bump). The ± are then too small: on a real interface the
  positions fitted on different elements can differ by more than their ±. With two interfaces in view the fit can
  also read *not resolved* with a bound far below a width that is plain to see: zoom on one interface.

The width is that of the measured profile: the true interface widened by the volume the X-rays come from (section 5,
Analysed depth). The levels are gross counts: the continuum under the peak is in both. An element profile is fitted
as counts. A ratio profile is fitted from the counts of its two elements: the σ of each point comes from the fitted
ratio and the counts of the denominator, and a point with no count in the numerator is kept (a ratio of 0); the
window says when points hold fewer than 20 counts in the denominator, where a ratio of counts reads high. The fit is
on screen and in the window; it is not drawn in the exported profile figure.

### Statistics of a stretch

Right-click a profile > **Statistics of this stretch…** gives, for every profile shown and the distance range in
view: the number of points, the mean ± its standard error, the standard deviation (SD), the counting σ (what counting
statistics alone would give) and **SD ÷ counting σ**. A value near 1 means the stretch is flat within counting
statistics; the Result column says *flat within counting statistics* or *varies: 2.4 × the counting scatter*
(chi-square test, p < 0.01). Zoom on a plateau to read the mean of a layer and its error. For a ratio profile every
point with counts in the denominator is used, with the counting σ of a ratio of counts. The window stays open and
its table copies with a right-click.

Both entries are in the line-scan view; the Profile tab of a map (Line tool) does not have them.

## 9. Exporting figures

**File > Export figure…** (Ctrl+E), the **Export…** button of each view, or a right-click menu opens the export
dialog. The right-click menus export the part you clicked:

| Where you right-click | What is exported |
|---|---|
| a spectrum | that spectrum |
| a map | the maps as shown (grid, single or RGB) |
| a map's Profile tab | the profile figure, with the map and the line |
| a line scan's profiles | the profiles, or the layout figure |
| a line scan's image | the layout figure: image with the line, profiles, spectrum |
| a field | the electron image with its outlines |

### The dialog

The left side is a preview of the exact figure the files will hold, drawn on white at the chosen size. The right
side holds the settings.

- **Size**: a journal column (85, 120 or 175 mm), a 16:9 slide, or a custom width. Figures with a fixed shape
  (images, maps) take the height their content needs.
- **Text**: the label size in points at the printed size (ticks and legend are one point smaller). Journals ask for
  6–9 pt.
- **Title**: optional.
- The options of the figure (below).
- **Formats**: PNG, PDF, SVG, TIFF. PDF and SVG keep text as text and embed images at their native resolution.
- **Resolution**: of PNG and TIFF (600 dpi suits most journals).
- **Also the data behind it**: CSV / MSA / TIFF of the numbers drawn, next to the figure.
- **Folder** and **Name**.

Every export also writes a JSON record. It lists the source file and HDF5 paths, every display choice, every
processing step and the sizes. **Copy image** puts the figure on the clipboard at the chosen resolution. The dialog
remembers its settings for each kind of figure.

### Spectrum figures

| Option | Choices |
|---|---|
| Element lines | on / off |
| Lines | α lines; α and β lines; all lines |
| Labels | **above the peaks**: each label above its peak; labels that would touch move sideways and a leader with an elbow joins each one to its line. **Top of the plot**: labels in a row along the top (a few staggered rows if they do not fit), joined to their lines the same way. **None**: lines only. In both label modes the y axis is extended once, by what the labels need, and an inside legend moves under the labels. |
| Label text | line names (Si Kα) on every line, or element symbols (Si) once per element: much lighter on crowded spectra |
| Line style | a leader from the peak to its label, full-height lines from the axis, or none (a label moved sideways keeps its slanted leader) |
| Orientation | vertical or horizontal labels (horizontal labels that need more than one row are turned vertical, and the record says so) |
| Colours (lines) | element colours (as on screen), or grey |
| Spectra colours | as on screen (including colours set in the series table), black, greys, or the Okabe–Ito journal palette |
| Names and colours | the name and colour of each of the first eight spectra, for this figure only (they start from the names on screen every time; "as chosen above" follows Spectra colours) |
| Line width | 0.2–3 pt |
| Legend | auto, upper right, upper left, outside right, below, none |
| Log axis from | (log axis only) automatic, 10⁻² to 10⁻⁵ of the highest value, or all data |
| Background curve | the continuum chosen on screen (right-click > Background) as a dashed curve under each spectrum; on at the start when a background other than SNIP is chosen and shown on screen |

Labels sit on a white backing, so a line passing behind a label never crosses its text. Labels never overlap one
another: the drawn text is checked after placement and any overlap is reported in the record. For a crowded spectrum,
element symbols (one label per element) give the lightest figure.

### Map figures

Map names (or RGB channel names) on or off; untick them for the bare image. Also the scale bar and its colour, the
colour bar (single map), the columns of a grid, and the annotations (on every map). Maps are drawn at their true pixel aspect in micrometres and are
never resampled.

### Line-scan and profile figures

- **Parts**: the image with the line, the profiles, and the spectrum (of the picked point or the whole line). Tick
  any combination.
- **Profiles**: stacked or overlaid; counts or each ÷ its maximum; legend position; mark the picked point.
- **Image**: around the line or the whole field; line colour; scale bar; title.

The map profile figure has the same choices, plus which map is drawn beside the profiles.

### Field figures

| Group | Options |
|---|---|
| Image | only the area on screen (when zoomed), rotation by exact 90° turns, annotations (they follow the crop and rotation; outside the crop: listed in the record, not drawn) |
| Analyses | outlines on/off; which analyses (tick list); labels (full names, short codes, numbers, none); preferred label place (inside, above, below, right; every place around the outline is tried, and the label goes where it overlaps no other label, stays on the image and crosses no outline; "inside" is used only when the label fits inside its area); text size; dark box behind labels; colours (one colour, by kind, each its own); outline colour; line style and width |
| Scale bar | on/off; length (0 = automatic); corner; colour; box behind it |
| Info bar | on/off; what it lists (detector, kV, working distance, field width, magnification, date) |

## 10. Exporting data

- **File > Export data of the view…**: the numbers behind the active view. Spectra are written as CSV and EMSA/MSA,
  maps and recomputed maps as TIFF with their pixel size, line scans as CSV.
- **File > Export project > Everything…** (Ctrl+Shift+E): metadata, every spectrum (CSV + MSA), quant tables and
  images of the whole file, in one folder.
- **File > Export project > Metadata…**: a summary CSV and one JSON file per analysis.
- **Details panel > Quant**: the EDAX quant table (wt %, at %, oxide wt % and oxide mol % with the valences of
  Tools > Oxide valences…) to Excel and CSV.
- **Composition tab > Export…**: the composition of a region or of several spectra in every basis (CSV + JSON),
  with the analysed depth of each line and the electron range as mass depths (µg/cm²), and in micrometres when a
  Density is entered (the density is written in the file). A depth layer shown on a map is written by Export data
  of the view as a TIFF of decimal numbers (NaN where there is no value).
  The CSV also has a `coating` column, the atoms per formula when O per formula is entered, and, after the rows of
  the spectra, rows named Mean and SD (two spectra or more) and Nominal and Delta (mean - nominal) (when a nominal
  composition is typed): a script that reads the file must skip those names. What the table shows is what Copy and
  Export give.
- **Tools > Methods text…**: a methods paragraph written from the file's values only. Values that are not in the file
  are left as bracketed blanks for you to fill in.

## 11. Checks and flags

Checks are calm. Red ("✗") is kept for what is physically impossible: weight fractions far from 100 %, negative net
counts, a peak outside the acquired range. Amber ("!") marks something to check, such as two lines closer than the
detector resolution, a saturated image or a phase overlay that disagrees with its list. A value that was not
recorded raises nothing: it is shown as "not recorded".

Every EDAX quantification is also checked against its own spectrum (Details panel, in the background):

- **peak not explained by the listed elements**: a peak above 0.6 keV that none of the quantified elements (nor
  their escape or sum peaks) accounts for, with the elements whose lines sit there. An element missing from the
  EDAX list makes every weight fraction of that analysis wrong.
- **listed, no peak**: quantified elements whose lines show no counts above the noise, in one line; amber only
  when they hold at least 1 wt % of EDAX's result.

## 12. Appearance and settings

- **View > Appearance**: follow the system, light, or dark. **View > Text size**: small to larger.
- **Element colours**: right-click an element in the periodic table.
- **Spectrum names and colours**: right-click a spectrum in the series table, or its curve in the plot. They are
  kept for each file.
- **Plot style of exported figures**: a `user.mplstyle` file in the settings folder overrides the default
  matplotlib style (Tools > Open settings folder).
- **Oxide valences**: Tools > Oxide valences….

The settings folder is `%APPDATA%\edspresso` on Windows, `~/Library/Application Support/edspresso` on macOS and
`$XDG_CONFIG_HOME/edspresso` on Linux.

## 13. Keyboard and mouse

| Keys | Action |
|---|---|
| Ctrl+O | open files |
| Ctrl+Shift+O | open every file of a folder |
| Alt+Down / Alt+Up | next / previous analysis of the Project panel |
| Ctrl+Z / Ctrl+Shift+Z | undo / redo the last change of the marked elements |
| Ctrl+E | export the active view as a figure |
| Ctrl+Shift+E | export everything of the file |
| Ctrl+K | the Compare tab |
| Ctrl+I | Auto ID: find and mark the elements of the active view |
| Ctrl+M | methods text |
| Ctrl+W | close the tab |
| Ctrl+1 / Ctrl+2 / Ctrl+3 | show or hide the Project / Elements / Details panel |
| Esc | back to the whole-map or line-sum spectrum |
| F2 | rename the selected specimen, field or analysis (Project panel) |
| F1 | this manual |
| Ctrl+Q | quit |

On macOS, Ctrl is ⌘, a right-click is a Control-click or a two-finger click, and F1 and F2 may need the fn key.

| Where | Mouse |
|---|---|
| images and maps | wheel = zoom (when the grid scrolls: wheel = scroll, Ctrl + wheel = zoom), drag = pan (Pick tool), Shift + box/lasso/click = keep that region, right-click > Annotate = text or marker, double-click = everything |
| spectra | drag = zoom, drag on an axis = scroll along it, wheel = zoom energy, wheel over the y axis or Shift + wheel = zoom y, Shift + drag = energy window, Ctrl + drag = pan, click = identify, Ctrl + click = background point, double-click = everything |
| profiles | click = the spectrum of that point, wheel = zoom along the line |
| everywhere | right-click = the menu of what is under the mouse |

The mouse wheel never changes the value of a field in a panel: it scrolls the panel.

Every table copies from its right-click menu: the selection or the whole table as tab-separated text (pastes into
Excel), or the whole table as a Markdown table (for a notebook or an electronic lab book).

## 14. Questions

**A map or a profile disappeared.** Its element was unmarked. Mark it again (periodic table, or EDAX set).

**The Composition tab says "no standards library at 15 kV".** Versions up to 0.2.1 need a library measured at the
beam energy of the sample. Later versions convert the nearest library by calculation and say so in the notes
(section 5, *Another beam energy*). In an older version, choose Method > From this file.

**A pixel's spectrum is too small to see next to the whole map.** Right-click the spectrum > Scale > Each to its
highest peak, and Stack spectra to separate the curves (section 7, Tools).

**My map only has the secondary-electron image. Can I get a backscattered-electron image?** Not the recorded one, but
Display ▾ > Calculated BSE computes the composition contrast of one from the spectra of the map (section 7,
*Calculated BSE*).

**The calculated BSE is noisy.** Three things help, in this order. Choose the coat in the Composition tab
(Coating ▾): a gold coat left in the composition counts as part of the sample, and its map adds its noise to every
pixel. Unmark the elements that are not in the sample. Then bin the pixels (Display ▾ > Calculated BSE > Pixels
binned 2 × 2 or 4 × 4). The note under the maps says which elements were scaled by their map and which were kept in
proportion. Up to version 0.3.0 an element with a few counts per pixel (boron in a glass) could turn the whole image
into noise; later versions keep such an element in proportion to the others. Up to version 0.3.1 the element maps
were counted between background windows, which have no free place between close peaks, and a hole or the mount
showed speckles from black to white; later versions take the net counts from the peak fit and give no value where
the elements are not detected.

**The calculated BSE says "bin the pixels" and shows nothing.** The map holds too few counts per pixel for a
composition at each pixel. Display ▾ > Calculated BSE > Pixels binned 2 × 2, then 4 × 4.

**A bright phase is missing in the calculated BSE.** Read the note under the maps: *not in the image: X* names an
element that is detected and not quantified by the method of the Composition tab (section 7, *Calculated BSE*).
Run Auto ID to check that the peak belongs to the marked element, then quantify it.

**Is the sample homogeneous?** On a map: Display ▾ > Homogeneity… (section 7, *Homogeneity*). With several spectra
of one sample: the Mean and SD (n) columns of the Composition tab (section 5) and the Largest difference row of the
Net intensities table. On a line scan: right-click a profile > Statistics of this stretch… (section 8).

**How wide is an interface on a line scan?** Zoom on it, then right-click the profile > Fit a step (interface)
(section 8). The width is the measured one: the interface widened by the volume the X-rays come from.

**How does the result compare with the batched composition?** Type it in the Nominal field of the Composition tab
(section 5): the table shows it in the basis chosen, with the difference.

**The sample is coated with gold (or Au-Pd, Pt, Ir, Cr).** Composition tab > Coating ▾, and mark the elements of
the coat: their peaks are fitted and left out of the composition (section 5).

**How deep does my analysis go?** Composition tab > Basis ▾ > Analysed depth, with the Density of the sample for
micrometres; on a map, Display ▾ > Analysed depth (section 5, *Analysed depth*).

**The labels of my spectrum are far from their peaks.** Crowded labels are moved sideways and joined to their lines
by slanted leaders. For fewer labels, choose element symbols, or α lines only, in the export dialog. On screen, labels that do not fit are left out, and the lines stay named in the status bar when hovered.

**The legend hides part of the spectrum.** Right-click the plot > Legend hides it on screen; the export dialog has
its own legend position.

**Outline labels of a field sit away from the corner.** When two outlines are close, their labels go to the free
corner of each outline (they never cover one another); zooming in moves them back.

**Two profiles have similar colours.** Right-click the element in the periodic table and give it another colour.
Profiles also differ by symbol.

**Where are the metadata?** In the Details panel (View > Details panel, Ctrl+3).

**The live time of a map region looks too small.** Map and line-point spectra have a nominal live time (dwell time
× frames), as APEX stores it. Compare them with "Counts" or "Fraction of total" rather than per second across
different acquisitions.

**Can EDSPRESSO change my file?** Only the names in it. Files are opened read-only and every output goes to another
folder. The one exception is Rename in the Project panel: it writes the new name of the item into the file and keeps
the original name there, so that it can be put back (section 3, *Renaming*). No measured value is ever changed.

---

EDSPRESSO, by Sami Soudani. MIT licence. Line energies: xraylib.

## 15. Standards library

A standards library turns the Composition tab into a standards-based quantification (Method ▾ > Standards library).
It is built once per detector and beam energy, from spectra of standards measured with a known beam current, with
the command line:

```
edspresso standards build standards_spec.json
edspresso standards show
```

`build` reads the spec file, fits every spectrum, prints one row per element (reference intensity, spread between
standards, leave-one-standard-out error) and writes `standards.json` in the configuration folder (section 12), plus
a table with one row per spectrum and element next to it. A library at another beam energy is added to the same
file; building again at the same energy replaces it. `show` prints the libraries in use; `show --kv 10` prints the
references used at 10 kV (those measured there, or those of the nearest library converted by calculation, with the
factor applied to each and the elements that could not be converted).

What is needed:

- spectra of each standard in `.edaxh5` files, the field named after the standard (`S12_Andradite-2`, `Andradite`,
  `MAC3_NaCl area`: an optional prefix, then the name);
- the certified composition of each standard, in wt %;
- beam-current readings (Faraday cup, in pA) with their date and time: each spectrum uses the latest reading of the
  same day before it;
- the same working distance and take-off angle as the samples, and the same beam energy for results worth quoting
  (at another energy the references are converted by calculation, an estimate: section 5, Another beam energy).

The spec file format, with an example, is in `docs/STANDARDS.md` of the repository.

Reading the table: the spread between standards is each element's calibration uncertainty; the leave-one-standard-out
error is what the method gives on a material it has not seen. A standard that disagrees with the others for one
element (an overlap, a second phase, a composition by difference) can be left out for that element in the spec,
with the reason; the table lists it.
