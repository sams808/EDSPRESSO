# EDSPRESSO user manual

EDSPRESSO opens EDAX APEX projects (`.edaxh5`) and shows everything they hold: electron images with every analysis
outlined, spectra, spectrum maps and line scans. It is made to explore the data, compare spectra, identify elements
and export figures for papers and slides.

Three rules hold everywhere in the program:

- **Raw files are only read.** A `.edaxh5` file is opened read-only and never changed. Exports go to a separate
  folder (by default a `processed` or `figures` folder next to the `raw` folder).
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
its panels, the colour scheme and the text size.

## 3. Opening files

- File > Open (Ctrl+O), File > Open recent, the start page, or drag one or more `.edaxh5` files onto the window.
- Several files can be open at once. Spectra from different files can be compared in the Compare tab.
- File > Close file closes the file of the active tab and its tabs.

When a file opens, its first field with an image is shown.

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
| click | identify the peak under the cursor (Elements panel) |
| Ctrl + click | add a background point there (see Background below) |
| double-click | the whole spectrum |
| right-click | the menu: identify, window, stack spectra, legend, export; on a curve, also rename it or change its colour |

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

Line labels stand in a row along the top, each centred on its line; when labels would touch, they move sideways
and a slanted leader joins each one to its line. The legend sits under the labels (right-click > **Legend** hides it).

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

Right-click > **Stack spectra** offsets each spectrum by 10, 25 or 50 % of the highest value (display only; the offset
is written in the legend and in the export record). The spectra under a map and under a line scan have the same
choice, with **Scale** next to it (section 7, Tools).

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

### Composition of a region

The **Composition** tab (map view, line-scan view, and Compare/spectra tabs) is a table of the composition of the
marked elements.

- **Basis ▾**: wt % or at % of the elements, oxide wt % or oxide mol % (each cation written as its oxide with the
  valences of Tools > Oxide valences…, O by stoichiometry), or **Analysed depth** (how deep the X-rays of each
  line come from, see *Analysed depth* below). Changing the basis recomputes nothing.
- **Leave out C (coating)**: carbon from the conductive coat is left out of the normalization (on by default).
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
- A peak in the selection that no marked element explains is reported in the note with up to three candidate
  elements, each with its own **Mark X** link. An element whose other line family also shows a peak (Zr Kα for a
  peak at Zr Lα) is listed first; otherwise the order is by distance to the line and is not a probability. Peaks
  below 0.6 keV (C, N, O) are not searched: mark those elements yourself.
- Notes that hold for several spectra are written once ("All 3 spectra: …").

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
   best match first. The list also shows the escape and sum peaks of the elements already marked.
2. **Hover** a candidate: its lines are drawn dashed on the spectrum. **Click** it to mark the element.
3. A marked element's lines appear on every spectrum. Its map is added to every map view, its profile to every line
   scan, and its net intensity to the Net intensities table.

Other ways to mark or unmark elements:

- **Click a cell** of the periodic table to mark or unmark it. Dimmed cells have no line excited at the beam energy
  of the active view; bold underlined cells are the elements EDAX identified.
- **Right-click a cell** (or a row of the marked list): Mark / Unmark, **Mark only this element**, **Colour of …**
  (any colour, kept between sessions, used on screen and in every figure), Default colour, Unmark all.
- **Click a row** of the marked list to unmark that element. **Clear** unmarks everything.
- **EDAX set** marks the elements EDAX identified in the active view. In a map or line scan it also marks every
  element with a stored map or profile.
- **Lines ▾**: draw all lines (default: the α line of each family, with the β line shorter), escape peaks, sum peaks,
  or type symbols (Tools > Mark elements by symbol…).

The marked list warns (amber "!") when two marked lines are closer than the detector FWHM. Those lines are not
resolved, so their intensities should not be read separately.

Line energies come from xraylib, and the detector resolution model is Fiori & Newbury (1978) with the Mn Kα FWHM
stored in the file.

## 7. Maps

A spectrum map opens the map explorer. Its maps follow the marked elements: unmarking an element removes its map,
and marking one adds it. Opening a map marks the elements of its stored maps (added to what is already marked). The note
under the view lists any stored maps hidden because their element is not marked.

### Modes

- **Grid**: every map side by side, zooming together. Right-click a map: show it large, hide it here, unmark its
  element everywhere, or get the spectrum of its brightest 5, 10 or 25 % of pixels.
- **Single**: one map large with its colour bar. Drag the bar's ends to set the contrast. **Layer ▾** chooses the
  map.
- **RGB**: three maps as the red, green and blue of one image. **Channels ▾** chooses them.

### Layers

| Layer | Where it comes from |
|---|---|
| Element maps stored by APEX | the file (counts per pixel in APEX's window, background included) |
| Marked elements without a stored map | recomputed from the spectrum cube: main line ± 1 FWHM |
| Background-subtracted maps (Display ▾) | recomputed: window minus a background from line-free side windows, per pixel; can be negative |
| Energy bands | Shift + drag on the map's spectrum: the counts in that band, per pixel |
| Analysed depth (Display ▾) | computed from the composition of each block of pixels or kept region (section 5, *Analysed depth*) |
| Calculated BSE (Display ▾) | computed: the backscatter coefficient of the composition at each pixel (*Calculated BSE* below) |
| Total counts, electron image, APEX phases | the file, as stored |

Maps recomputed from the cube are made in the background, all in one pass, with progress in the status bar.

### Display ▾

The colour table (element colour, viridis, inferno, cividis, grey), the contrast (0.5–99.5 % or min–max), the reset
of dragged levels, background subtraction, in Single mode the map over the electron image, the **Calculated BSE**
layer (per pixel, or pixels binned 2 × 2 or 4 × 4) and the **Analysed depth** layer (a line or the electron range;
by blocks of pixels or by kept region).

### Calculated BSE

The electron image stored with a map is the one of the detector that was active, often the secondary-electron
detector. Display ▾ > **Calculated BSE** adds an image computed from the spectra of the map that shows what a
backscattered-electron image shows of the composition: heavier places are brighter. It appears next to the
electron image, in grey, and the choice is remembered for the next maps.

What is computed, at each pixel:

1. The composition of the whole map is taken from the Composition tab (its method, its marked elements, its Not
   measured entries).
2. Each measured element's share is scaled by its background-subtracted map divided by the mean of that map: a
   pixel with twice the mean net counts of an element holds twice the whole-map share of it.
3. Oxygen follows the cations by stoichiometry when it is not quantified itself; an element typed as not measured
   keeps its proportion to the measured ones.
4. The shares are normalised to 1, and the value shown is the backscatter coefficient of that composition (Pouchou
   & Pichoir 1991, the model of the matrix correction).

- **Per pixel** has the full detail and the most noise. **Pixels binned 2 × 2** or **4 × 4** sum the net counts of
  the bin first: half or a quarter of the noise, coarser detail.
- It is the composition contrast only: no relief, no shadowing, no crystal-orientation contrast, and not the
  response of a real detector. Grey levels compare within a map; the number under the cursor is the backscatter
  coefficient.
- Taking the net counts as proportional to the concentration neglects the difference of matrix effects between the
  phases of the map: the contrast is right in sign and order, the values are estimates. A pixel without net counts,
  or where the counting noise gives a composition that the elements of the map cannot make, has no value; the note
  under the maps counts them. Binning leaves fewer of them.
- The Line tool draws profiles of count maps only: the calculated BSE and the analysed depth are not in the Profile
  tab.
- Elements that are not marked are not in it. The data export writes it as a 32-bit TIFF.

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
→ Compare. On a map, right-click inside a region > Remove region, or > Keep the current selection to keep the last
temporary selection without summing it again. The spectrum export draws every shown region, and the data export
writes each region's spectrum. Live times of summed pixels are nominal (from the dwell time), as APEX stores them. Right-click the spectrum's curve
to rename it or change its colour for this view.

When several spectra are shown together (the whole map, the selection, kept regions), right-click the spectrum:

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

After a line is drawn with the Line tool, the Profile tab shows the profile of every shown map along it. Right-click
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
  sum when no point is chosen, with the same Basis, Method, Not measured and Density as on a map (section 5,
  *Composition of a region*). One point holds few counts: check its ± column before reading a trend.
- Right-click the spectrum > **Scale** and **Stack spectra**: the point and the line sum in counts, counts per
  second, each to its highest peak or to its total counts, overlaid or offset (section 7, Tools).

Profiles follow the marked elements. For a marked element, the profile is the window APEX stored if there is one;
otherwise its main line ± 1 FWHM is summed from the stored point spectra. All profiles are gross counts (background
included), as APEX's are. Every profile has its own colour and its own symbol, so two similar colours can still be
told apart; past twelve profiles the colours repeat, and the later profiles get a dashed line and another symbol.
Symbols are drawn on about thirty points of a long profile; the line goes through every point.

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
| Ctrl+E | export the active view as a figure |
| Ctrl+Shift+E | export everything of the file |
| Ctrl+K | the Compare tab |
| Ctrl+M | methods text |
| Ctrl+W | close the tab |
| Ctrl+1 / Ctrl+2 / Ctrl+3 | show or hide the Project / Elements / Details panel |
| Esc | back to the whole-map or line-sum spectrum |
| F1 | this manual |
| Ctrl+Q | quit |

On macOS, Ctrl is ⌘.

| Where | Mouse |
|---|---|
| images and maps | wheel = zoom (when the grid scrolls: wheel = scroll, Ctrl + wheel = zoom), drag = pan (Pick tool), Shift + box/lasso/click = keep that region, right-click > Annotate = text or marker, double-click = everything |
| spectra | drag = zoom, wheel = zoom energy, wheel over the y axis or Shift + wheel = zoom y, Shift + drag = energy window, Ctrl + drag = pan, click = identify, Ctrl + click = background point, double-click = everything |
| profiles | click = the spectrum of that point, wheel = zoom along the line |
| everywhere | right-click = the menu of what is under the mouse |

The mouse wheel never changes the value of a field in a panel: it scrolls the panel.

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

**Can EDSPRESSO change my file?** No. Files are opened read-only, and every output goes to another folder.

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
