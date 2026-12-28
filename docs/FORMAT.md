# EDAX APEX `.edaxh5` format notes

Status legend: **V** = verified on a real file (evidence given), **H** = hypothesis (consistent with the data but not proven), **?** = unknown.

Reference file: the developer's own measurement (not in the repository; APEX `V3.0.0601.0001`,
1 project / 1 specimen / 8 fields / 8 Full Area analyses). Sample names and measured values are kept out of this
public document; the regression values live in the gitignored `tests/local_paths.json`.
Structural dumps (`tools/dump_edaxh5.py`) and cross-field surveys (`tools/survey_edaxh5.py`) hold measured values;
they stay with the data, outside the repository (`docs/dumps/` is ignored).

Second sample (2026-12-06): `MapsSample.edaxh5`, a user's project
(APEX V3.0.0601.0001; 13 fields, 30 Selected Area, 1 Full Area, 11 Live Map, 1 LineScan) and `SpotSample.edaxh5`
(1 EDS Spot, 1 Selected Area); neither is in the repository. Cross-checks: `tools/survey_maps_lines.py`.
Sections 7-9 below. Not verified yet: BSE images, multi-detector data (read by name, see `FOVIMAGE`).

## 1. Container

| Item | Status | Evidence |
|---|---|---|
| Plain HDF5, opens with `h5py.File(path, "r")`; no user block; libver `('earliest', 'v114')` | V | dump header |
| Group/dataset attributes are 1-element arrays (`int32 (1,)`, `object (1,)` strings); read `attr[0]` | V | every attribute in the dump |
| String attributes are variable-length (`object`), read back as Python `str` | V | `@Name`, `@Id`, `@PRODUCT_VERSION` |
| `Name` of every project, specimen, field and analysis group: variable-length UTF-8 string, space-padded type (`H5T_STR_SPACEPAD`), shape `(1,)` | V | low-level type of the 166 `Name` attributes of five files (2026-12-27). The synthetic fixtures have the same type except the padding flag (`H5T_STR_NULLTERM`, the h5py default) |
| Metadata datasets are compound with shape `(1,)`; read `ds[0]` | V | all compound datasets in the file |

## 2. Hierarchy (`GroupType` attribute)

| GroupType | Level | Example | Attributes seen | Status |
|---|---|---|---|---|
| 0 | project | `/<project>` | `Company`, `Id`, `LastActiveSpecimenId`, `Name`, `PRODUCT_VERSION`, `TimeStamp`, `UserFirstName`, `UserId`, `UserLastName` | V |
| 1 | specimen | `/<project>/<specimen>` | `Density`, `Id`, `ND`, `Name`, `Provenance`, `ProvenanceLine`, `QuantMethod`, `RD`, `TD`, `Thickness`, `TimeStamp`, `UserId`, `XTilt`, `YTilt` | V |
| 2 | field of view | `/<project>/<specimen>/<field>` … (8) | `Id`, `Name`, `NoOfSlices`, `SliceThickness`, `TimeStamp`, `UserId` | V |
| 3 | analysis | `…/<field>/Full Area 1` | see §5 | V |
| 15 | standards set (under `/<project>/EDSStandards`) | `EDSStandards/<set>` | same as a specimen (`QuantMethod` 10, `Thickness` 50) | V (seen in 1 file) |
| 16 | stored standard | `EDSStandards/<set>/<standard name>` | same as a field; one compound dataset `STANDARDPARAMS` | V (seen in 1 file) |

- `EDSStandards` is not read by the app yet (the reader lists it as unrecognised and shows it in the raw view).
- `STANDARDPARAMS` (compound, 43 fields, by name): `ZList` (int16 ×30, the first `NumOfZlist` used), `StandardFractions`
  and `StandardUncertainties` (float32 ×30, wt % as typed in by the user, not normalised), `StdKv`, `StdCurrent`
  (1.0 in both standards seen), `StdRef` (a reference intensity, **?** unit), `LiveTime`, `WinType` (8), `DetType` (5),
  `ElevationAngleActual`, `workingDistance`, `AlphaCounts_K/L/M` and their `Error_` and `Efficiency_` arrays (per
  element, **?** meaning: H = pure-element intensity equivalents used by the standards quant), WDS counterparts (0).
- A field named `ReferenceSpectra` holds analyses (GroupType 3, `SPC`/`SPCXML` like any spectrum) named like
  `Cu_1nA_20kV_<yyyymmddhhmmssfff>`: the reference spectra taken on a Cu standard to rescale for beam current (H).

- The group `Name` attribute equals the HDF5 group key in all 18 named groups (V), and in every named group of the
  five files examined on 2026-12-27 (166 groups of GroupType 0, 1, 2, 3, 15 and 16; V). Display names come from
  `Name`. A file renamed by EDSPRESSO is the exception (next section).
- `Thickness` = 50.0 on the specimen: unit **?** (nothing in the file says).
- `Provenance` / `ProvenanceLine`: 103 `|`-separated integers (0/1/2): meaning **?**. Shown raw only.
- `QuantMethod` = 10 (specimen attr, `SPC.QuantMethod`, `SPCXML.QuantMethod`): meaning **?**. Shown raw only.

### 2.1 Names written by EDSPRESSO (`EDSPRESSO_OriginalName`)

Project panel > Rename is the only operation of the application that writes into a `.edaxh5` file
(`edspresso/io/rename.py`). It is not part of the APEX format.

| Item | Status | Evidence |
|---|---|---|
| A rename writes the attribute `Name` of the group of a specimen, a field or an analysis (`H5Awrite` on the existing attribute: same HDF5 type, same shape). Group keys (HDF5 paths), datasets and every other attribute are unchanged | V on copies of the synthetic fixtures | `tests/test_rename.py` reads the copy and the fixture with h5py alone and compares every object (shape, type, bytes) and every attribute |
| The first rename of an item adds one attribute to the same group, `EDSPRESSO_OriginalName`: a copy of `Name` as it was stored (same type, same shape). Later renames leave it alone; giving the item its original name again removes it | V (same tests) | |
| After a rename the group key no longer equals `Name`. The application shows `Name`; the label of a spectrum starts with the `Name` of its field | V | `Analysis.parent_name` |
| An item without a `Name` attribute is not written (none is created), and a `Name` that is not one string is left alone | V (same tests) | no such item in the files seen |
| The write is made in place (the read-only handle is closed, the file opened `r+`, written, closed, opened read-only again); no copy of the file is made. After each write the application compares, before and after, every object path with dataset shapes and types and every attribute of every object (dataset values are not read) | V for the comparison (a test adds a dataset during a rename and expects the report); an interrupted write is **not tested** | `io/rename._snapshot` |
| **How APEX reads a file renamed this way** (a `Name` different from its group key, one attribute APEX did not write) | **not verified** | no renamed file has been opened in APEX |
| A renamed file is not byte-identical to its former self even after the original names are restored: the modified time changes, and HDF5 may keep the space it allocated | V on the fixtures (HDF5 2.0.0, h5py 3.16.0) | at the first rename the two fixtures grew by 128 and 6144 bytes; after the original name was restored the first was back to its size, the second was not |

## 3. Timestamps

| Item | Status | Evidence |
|---|---|---|
| `TimeStamp`, `ScanEndTime`, `SPC.CollectDateTime` are .NET ticks (100 ns since 0001-01-01 00:00) | V | decode to the session's date and times, monotonic in acquisition order, to the 0.1 µs tick |
| `SPC.CollectDateTime` = acquisition start, `ScanEndTime` = end | V | end − start = 121.5–127.3 s for a 120 s real-time preset, in all 8 analyses |
| Field `TimeStamp` precedes its analysis start by 10–58 s (image first, then spectrum) | V | survey |
| Time zone: **US Pacific wall time, not synchronised, drift about ±5 min** | V (instrument user, 2026-12-06) + consistent with the file | The instrument PCs are offline and drift. The laptop copy of the reference file was *created* 23 min after the last scan end: consistent. Its *modified* time is 3 h 00 min earlier than its creation, so the modified time is the misleading one: most likely the instrument PC's Windows time-zone setting is off by 3 h, which shifts every UTC-based file stamp it writes but not the ticks. Never use file modified times as acquisition times. The app keeps the decoded value naive, labels it "instrument clock (US Pacific, ±5 min)", and never converts it. |

## 4. Field of view (GroupType 2) datasets

### `FOVIMAGE`
- `uint8 (800, 1024)` = (rows, cols); attrs `PixelWidth` 1024, `PixelHeight` 800, `BytesPerPixel` 1, `DpiX/DpiY` 96.012 (screen DPI, not physical). **V**
- Detector of this image = `FOVIMAGECOLLECTIONPARAMS.DetectorLabel` = `b'SE1'` in all 8 fields. **V**
- More than one detector (SE + BSE acquired together): **not seen in any file yet** (every field of every file so far
  holds one `FOVIMAGE`, SE1). The reader (`Field.images`) takes every integer dataset of the field group whose name
  contains `IMAGE` (not `*PARAMS*`/`*IPR*`), 2-D, or 3-D with one plane per record of its
  `<name with IMAGE -> IMAGECOLLECTIONPARAMS>` dataset; detector label = that record's `DetectorLabel`. **H** until a
  real two-detector file is checked.
- Row 0 = top of the displayed image, column 0 = left. **H** (standard raster order; not checked against an APEX screenshot).
- In the reference file no pixel is 0 and every field has a small fraction of its pixels at 255, the uint8 maximum: possibly clipped at acquisition. Flagged per field (`core/checks.py`). **V**

### `FOVIMAGECOLLECTIONPARAMS` (compound, 16 fields)
`ImageType`, `ResolutionY` 800, `ResolutionX` 1024, `ScanExtentY` 99.23, `ScanExtentX` 126.33, `mmFieldHeight` 0.39692, `mmFieldWidth` 0.50532, `Frames` 1, `Reads` 70, `ADC`, `IPD`, `DetectorLabel` (`S100`), `Height`, `Width`, `TiltCorrected` 0, `Id` (`S38` GUID).
- `mmFieldWidth/Height` = physical field size in mm. **V** (equals `MicronsPerPixel × Resolution / 1000` exactly, below)
- `ScanExtentX/Y` = field size × magnification, in mm (126.33 = 0.50532 × 250). **V** arithmetically; i.e. magnification is referenced to a 126.33 mm wide display.

### `FOVIPR` (compound, 34 fields; EDAX `.ipr` image header)
- `MicronsPerPixelX` (float32) = `mmFieldWidth × 1000 / 1024`, `MicronsPerPixelY` (float32) = `mmFieldHeight × 1000 / 800`. **V** (to float32 precision, all 8 fields of the reference file). Pixels are **not square** (Y/X about 1.005 there).
- `KVolt` 150 → 15.0 kV (÷10). **V** (`HOSTPARAMS.KV` = 15.0, `SPC.KV` = 15.0)
- `WorkingDistance` → mm (÷100). **V**: two working distances in the file (6 fields and 2 fields), each matching `HOSTPARAMS.WD` and `SPC.WorkingDistance` after ÷100.
- `TakeOff` = integer degrees (rounded; `SPC.TakeOffAngle` keeps the decimals and changes with WD). **V**
- `Magnification` 250 (int). **V** (= `HOSTPARAMS.Magnification`)
- `TiltCorrected` = 1 here while `FOVIMAGECOLLECTIONPARAMS.TiltCorrected` = 0: contradictory; stage tilt is 0 so it has no effect here. **?**
- `Label`, `TextLines`, `OverlayColors`: all zeros.

### `HOSTPARAMS` (compound, 14 fields; at field level AND inside each analysis)
`StageXPosition`, `StageYPosition`, `StageZPosition`, `Rotation`, `Tilt`, `PreTilt`, `TiltAxis`, `Magnification`, `KV`, `WD`, `SpotSize`, `AutoColCtl`, `BeamCurrent`, `Id`.
- `KV` in kV, `WD` in mm, `Magnification` ×. **V** (agree with FOVIPR).
- Stage X/Y/Z in mm. **H**: values (−10.5…8.8, −5.7…2.4, Z 10.248) are mm-scale and fields of 0.5 mm are ~5 mm apart. Axis direction/sign vs image axes **?** (needs a tiled dataset).
- `Rotation` 359.9, units degrees **H**.
- `SpotSize` 0 and `BeamCurrent` 0 in every group: **not recorded** (V that they are 0; interpret 0 as "missing", never as a value).
- Field-level and analysis-level HOSTPARAMS agree on every value in this file (V); `Id` differs.

## 5. Analysis (GroupType 3) attributes and datasets

Attributes: `Description` (''), `DetectorGroupType` 0, `HexGrid` 0, `Is3D` 0, `IsDualDetector` 0, `IsEbsdEdsCombinedMap` 0, `IsMergedDetector` 0, `IsMultiDetMergedQuantValid` 0, `IsScanSuccessful` 1, `Name`, `SamplingRegionType`, `ScanEndTime`, `TimeStamp` (= `ScanEndTime` here), `UserId`.
- `SamplingRegionType` = 4 for all "Full Area" analyses. **V**. Other values (spot, selected area, line, map) **?**: need sample files.
- Datasets: `HOSTPARAMS`, `REGION`, `SPC`, `SPCXML`. **V**

### `REGION` (X, Y, Width, Height; float64)
- (0, 0, 1, 1) for every Full Area analysis. Interpretation as fractions of the FOV **H** (consistent, but a single value cannot tell fractions from pixels or from a normalized origin convention). Needs a spot/area sample.

### `SPC` (compound, 159 fields; EDAX `.spc` header + data)
Energy axis and acquisition:

| Field | Value here | Meaning | Status |
|---|---|---|---|
| `NumberOfPoints` | 4096 | channels | V |
| `SpectrumCounts` | `int32 (4096,)` | counts per channel; no negatives; last non-zero channel 2250–2760 | V |
| `evPch` (float32) / `evPerChannel` (int32) | 10.0 / 10 | eV per channel | V |
| `eVOffset` | 0.0 | eV offset | V that it is 0 |
| `StartEnergy`, `EndEnergy` | 0.0, 40.95 keV | energy of channel 0 and of channel 4095 (= 4095 × 10 eV) | V |
| **Energy axis** | `energy_kev[i] = (eVOffset + i × evPch) / 1000` | | **V**: centroids of six major K and L peaks within ±4 eV of the energies EDAX stores in `EnergyOfPeakIds`, in all 8 spectra. Whether the value is a channel centre or a left edge cannot be resolved at a 10 eV pitch with these peaks (H: centre, as in the EMSA convention of `OFFSET` = first-channel energy). |
| `LiveTime` | (float32) | live time, s | V (value read off APEX for one field) |
| `PresetValue` | 120.0 | **real-time** preset, s | **H (strong)**: scan duration slightly above 120 s, LT below 120 s |
| `CountRate` | (float) | total output count rate, **kcps** = Σcounts / LiveTime / 1000 | V (agreement 0.01–0.05 %) |
| `DeadTime` | 0.0 | **not recorded** (a tens-of-kcps rate with LT/RT ≈ 0.8 cannot have 0 dead time) | V that it is 0 |
| Derived dead-time fraction | 1 − LT/120 | shown only as a *derived* quantity, labelled with its assumption (preset = real time) | H |
| `KV` | 15.0 | kV | V |
| `WorkingDistance` | (int) | mm × 100 | V |
| `TakeOffAngle` | (float) | degrees; depends on WD | V |
| `ElevationAngle` / `ElevationAngleActual` | (float) | degrees; equal in some fields, not in others | V values; difference **?** |
| `DetectorResoultion` (sic) | (float) | eV, FWHM at Mn Kα | **H (strong)**: with this value as the Mn Kα FWHM, the Fiori–Newbury model FWHM² = FWHM_Mn² + 2.5 eV·(E − E_MnKα) gives three measured Kα widths within 3 % (O Kα measured 11 % broader) |
| `DetectorType` | 113 | code **?** |
| `AlThickness`, `AuThickness`, `SiDeadThickness`, `SiLiveThickness`, `ApThickness`, `BeWinThickness`, `ParThickness` | 0.03, 0.03, 0.03, 0.05, 0.04, 0, 0 | µm **H**: `ApThickness` 0.04 and `AlThickness` 0.03 are the 40 nm Si3N4 film and 30 nm Al of a silicon-nitride window (the values of the "C2" window in NIST EPQ); used as such by the physical continuum (`core.background.window_transmission`), where this window described the continuum of standards better than no window, while adding `AuThickness` or `SiDeadThickness` as layers made it worse (not used). `SiLiveThickness` 0.05: unit **?** |
| `SolidAngle`, `SolidAngleFactor` | 1.0, 0.392 | **?** |
| `DPPpulsePairRecognitionTime/Threshold`, `DPPshapingTimeFactor` | 0.64, 0.9, 3.0 | DPP settings, units **?** |
| `MaxPeak`, `MaxPeakChannelNumber` | (int) | max counts and its channel (= `argmax(SpectrumCounts)`) | V (all 8 fields) |

Peak identification and quant inside `SPC`:
- `NumOfPeakIdElements`, `AtomicNumberOfPeakIds`, `LineNumberOfPeakIds` (100/200/300), `EnergyOfPeakIds` (keV): EDAX auto peak-ID, sorted by energy. **V**
- `NumberofZElements`, `ZAtoms`, `ZShells`: quantified elements, sorted by Z. **V**
- `WeightFraction` (48): weight fractions in `ZAtoms` order; Σ = 1.000000 in all 8 (normalized). **V**. Equal to `SPCXML.WeightFractions` to float32 precision.
- `BackgroundChannels` (n = `NumberOfBackgroundPoints`): channel of the centre of each EDAX background window = round((`SPCXML.StartEnergy` + `EndEnergy`)/2 / 10 eV). **V** (exact in all 8)
  - Across three projects (93 spectra): `NumberOfBackgroundPoints` 0 to 5 per spectrum, mostly at 2.3–12 keV;
    `BackgroundMethod` = 1 and `BackgroundType` = 4 in every one; `BackgroundWidth`, `ManualBackgroundPercantage`
    (sic) and `TotalBkgdCount` = 0; `BackgroundPercents[:n]` ≈ 0.99999 (0 where n = 0). **V** values. Meaning of the method and type
    codes **?** (EDAX's background dialog would name them). That EDAX drew its continuum through these points is **H**:
    the app's "through EDAX's points" curve uses them as anchors (`core/background.py`).
- `ROI*` arrays, `Label*`, `OxideFactors`, `SCC_*`, `GivenConcentration*`: all zero here.

String fields:
- `FileName` (`S8`), `SpectrumLabel` (`S256`), `SPCXML.SpectrumLabel` (`S500`), `SPCXML.ColorName` (`S50`) hold **one byte followed only by NUL bytes** (`b'S'`, `b'D'`/`b'/'`, `b'L'`). **V** from the raw bytes (no hidden UTF-16 remainder: the rest is all zero). The original strings are lost; names come from group `Name` attributes. Not decoded further.
- `FileNameV32`, `ImageFileNameV32`, `ImageFileName`: empty.

### `SPCXML` (compound, 30 fields; EDAX quant result)
- **Field order differs between analyses in the same file**: one analysis starts with `Atoms, Shells, NetIntensities, …`, the other 7 with `SpectrumLabel, Version, GeometryWorkingDistance, …`. Same set of 30 names. **V** → always access by field name.
- `NumberofPeakStrips` = number of valid entries in `Atoms`, `Shells`, `NetIntensities`, `IntensityErrors`, `WeightFractions`, `Uncertainities`. **V** (equals `SPC.NumberofZElements` and the non-zero count in all 8)
- `Shells`: 1 = K, 2 = L, 3 = M. **V** within the file: every element quantified with shell 2 or 3 appears in `SPC` peak-ID with line code 200 / 300 at an energy (`EnergyOfPeakIds`) that is that element's Lα / Mα in xraylib.
- `NetIntensities`: net peak intensity in **counts per live second** **H (strong)**: a crude ±12-channel window net / LiveTime gives 0.94–1.21× the stored value for the three strongest peaks; if they were raw counts the stored `IntensityErrors` would be ≥ 1/√N, about 8× larger than they are.
- `IntensityErrors`: **relative** 1σ error of the net intensity (fraction). **H (strong)**: within ~15 % of √gross / net computed from the raw counts.
- `WeightFractions`: wt fraction; Σ = 1 (normalized) **V**.
- No k-ratios or ZAF factors are stored (every dataset, field and attribute name of a 112-analysis file searched):
  per element there are only `NetIntensities` and `WeightFractions`. **V**. `SPCXML.HasEZafWeightFractions` is 1
  where a quantification exists (0 elsewhere), `StandardType` 0 and `SPC.OxideFactors` all 0 in that file **V**;
  reading them as "eZAF standardless result, no oxide factors" is **H**. A composition of another region therefore
  needs sensitivities derived from the stored pairs (`core/composition.py`).
- `Uncertainities` (sic): **relative** error of the weight fraction (fraction, i.e. EDAX "Error %"/100). **H**: as absolute errors the major elements would carry absurdly small errors; the values grow as intensity falls.
- `StartEnergy`/`EndEnergy` (64, n = `NumberOfBackGroundRegions`): background windows in keV, 0.28 keV wide. **V** values; role **H**.
- `ICCShelfFactor`, `ICCTailFactor`, `ICCShiftFactor`, `EscapeCorrectionEnabled`, `ICCCorrectionEnabled`, `ShiftCorrectionEnabled`, `CarbonCoatThickness` (0), `GeometryWorkingDistance` (10.0 mm): settings, recorded raw.
- In one analysis, one element has weight fraction 0, net intensity 0 and uncertainty 0: an element kept in the list with zero result. The reader keeps it (no silent dropping) and the quant table shows it as 0 with a note.

### Two quant conventions (MapsSample)
- Most analyses: `WeightFractions` sum to 1, `NetIntensities` in counts per live second (above).
- 8 of the 11 Live Maps: `WeightFractions` (and `SPC.WeightFraction`) sum to **100.0000**, values 0-30, and
  `NetIntensities` are ~LiveTime times larger (5.7e5 at LT 163.84 s, vs 3.7e3 cps in a map of the first convention).
  **V** that these are weight percent: an APEX report (Word export) of `Area 6 / Live Map 1` (a sum-100 map); atomic %
  computed from the stored values (scale-invariant) match the report within 0.19 at% and `Uncertainities` x 100
  match its "Error %" within 0.04. That also verifies `Uncertainities` = relative error (fraction). Net intensities
  in counts: **H (strong)**. The reader divides by 100 (and the net by LiveTime) and records both steps
  (`QuantResult.processing`, shown as info flags).
- `Area 9 / Live Map 2`: fractions summing to **0.777** (not normalized). Kept and flagged.
- A second APEX report, of `Area 5 / Live Map 1` (sum 1): at% within 0.77, Error % within 0.05.

## 7. Analysis kinds and REGION (MapsSample, SpotSample)

| SamplingRegionType | Name in APEX | REGION fields | Status |
|---|---|---|---|
| 1 | EDS Spot | X, Y | V (SpotSample.edaxh5) |
| 2 | LineScan (Description 'LineScan') | 16 fields: X1, Y1, X2, Y2, Step, NPoints, PresetDwell, PresetMode, LineWidth, HasLineWidth, ViewSizeX/Y, SumX/Y, NoOfFrames, IsLinefromMapData | V |
| 4 | Full Area **and** Selected Area | X, Y, Width, Height | V: same code; Full Area = (0, 0, 1, 1) |
| 5 | Live Map (Description 'Live Spectral Map') | no REGION | V |

- REGION values are **fractions of the field** width/height: **V** for the line (its length 12.2000 µm =
  last `CSV.Distance` = (NPoints-1) x Step), **H (strong)** for spots and areas (all values in 0..1, same writer).
- A REGION compound has 2, 4 or 16 fields depending on the kind: read by name only.

## 8. Live Map (SamplingRegionType 5)

Datasets: `SPD`, `CPS`, `ROIs/` (`<label>.dat` + `.ipr`), `PHASES/` (`<name>.Ratios/.spc/.xml`), `MAPIMAGE`,
`MAPIMAGECOLLECTIONPARAMS`, `MAPIMAGEIPR`, `ELEMENTOVRLAYIMGCOLLECTIONPARAMS`, `PHASEOVERLAYDAT`, `PHASEOVERLAYIMG`,
`PHASEOVERLAYIPR`, `PHASEOVRLAYIMGCOLLECTIONPARAMS`, `SPC`, `SPCXML`, `HOSTPARAMS`.

### 8.1 SPD (the spectrum cube)
- Shape (lines, points) with an array dtype `uint8[channels]`; h5py reads (lines, points, channels). Sizes vary in one
  project: 128x100, 256x200, 512x400, 1024x800 (always the field divided by 8, 4, 2, 1). Channels = 1500 in all 11
  (10 eV, 0-14.99 keV). Chunked (e.g. (68, 1024)), uncompressed. **V**
- Channel i has the energy of channel i of the map's `SPC`: the cube summed over pixels equals
  `SPC.SpectrumCounts[:1500]` exactly in all 11 maps. **V**. `SPC` also holds 2-2941 counts above channel 1499 that
  no pixel spectrum contains (flagged as info).
- uint8 counts: max 18 per channel per pixel here, no cell at 255 (no saturation). **V**
- Attributes: `NumberOfLines/Points/Spectra/Channels` (= the shape, V), `NumberOfFrames` (4/8/16), `PresetDwell`
  (200/500/1000; per-pixel dwell per frame in **µs**: `SPC.LiveTime` = pixels x dwell x frames exactly in all 11 maps,
  V arithmetically), `StartPointX/Y` 0, `RelativeWidth/Height` 1 (the map covers the whole field; other values not
  seen), `MicronPerPixelX/Y` = **the field width/height in mm** (equal to `mmFieldWidth`), NOT µm per pixel. **V**
- `SPC.LiveTime` of a map is therefore **nominal**, not a measured live time; `SPC.PresetValue` 10 is meaningless here.
- Rows stream in the scan order; mean counts per pixel can drift between top and bottom (+7 % in `Area 13 / Live Map 2`,
  -11 % in `Area 12 / Live Map 1`): reported as info.

### 8.2 Products
- `ROIs/<label>.dat` (int32, lines x points) = SPD summed over `RoiStartChan..RoiEndChan` **inclusive**, exactly, in
  all 11 maps (exclusive end differs by 2-12). **V**. Labels as stored: `NaK`, `O K`, `AuM`... `ManualRoiColor` ARGB hex.
- `CPS` (float64): **total counts per pixel**, not per second: equals the per-pixel SPD total within 1-4 counts (the
  difference = counts above channel 1499). **V** (name misleading).
- `MAPIMAGE` (uint8, map size): electron image at map resolution; `MAPIMAGEIPR.MicronsPerPixelX/Y` = field / map
  size (the pixel size used). **V**
- `IsScanSuccessful` = 0 and `ScanEndTime` = 0 in every Live Map (stopped by the user; frames complete per
  `NumberOfFrames`, H). Reported as info, not a warning.

### 8.3 Phases
- `PHASES@PhaseNames`; each phase: `.Ratios` (compound ElementName/StartChannel/EndChannel/Percantage; @Color signed
  ARGB int32, @NumberOfPoints, @Label), `.spc` (phase sum spectrum), `.xml` (empty quant).
- `PHASEOVERLAYDAT` (int32 ARGB per pixel): pixels of a phase carry its @Color; pixels of no phase are 0xFFFFFFFF
  (white; Unallocated's own @Color is 0xFF808080). Pixel counts per colour equal @NumberOfPoints in 10 of 11 maps.
  **V**. In `Area 5 / Live Map 1` 44030 pixels carry 0xFF0000FF, the colour of no listed phase: the saved phase list
  and the overlay disagree. Flagged; the phase map is then not trusted.
- `PHASEOVERLAYIMG`: a rendered RGB image (185-516 colours), display only.

## 9. LineScan (SamplingRegionType 2)

- `LSD`: shape (1, points) of `int32[1536]` -> (1, 62, 1536); summed it equals `SPC.SpectrumCounts[:1536]`. **V**
  Its attributes are mostly placeholders (MicronPerPixel 0, NumberOfFrames 10 vs 1 elsewhere).
- `ROIs/<label>` (int32, points) = inclusive channel-window sums of LSD. **V**. `CSV` compound (points): Point,
  Distance (µm, 0..12.2 in 0.2 steps), ElementCounts (103 columns; the first `NumberofElements` = the ROI profiles in
  `@ElementLabels` order, V; Co K has a column but no ROI dataset), ImageCounts, FrameCount. Attributes: DwellTime 2.0
  (s per point, = REGION.PresetDwell; LiveTime 124 = 62 x 2, V), FieldSize `'<width>x<height>'` (µm), SemKV, Points.
- `LINEIMAGE` is identical to the field's `FOVIMAGE` (V). `IsScanSuccessful` = 0 although all 62 points are stored.
- `SPC.CountRate` = 0: not recorded.

## 6. Unit conversions implemented (`edspresso/io/units.py`, tested)

| Raw field | Conversion | Function |
|---|---|---|
| .NET ticks (int64) | `datetime(1,1,1) + ticks/10 µs`, naive, instrument clock | `ticks_to_datetime` |
| `FOVIPR.KVolt` | ÷ 10 → kV | `kvolt_to_kv` |
| `FOVIPR.WorkingDistance`, `SPC.WorkingDistance` | ÷ 100 → mm | `wd_raw_to_mm` |
| `SPC.evPch`, `eVOffset`, `NumberOfPoints` | energy axis in keV | `energy_axis_kev` |
| `SPCXML.Shells` 1/2/3 | K/L/M | `shell_name` |
| `LineNumberOfPeakIds` 100/200/300 | K/L/M | `peakid_line_name` |
| any float32 field | shortest decimal that round-trips the stored float32 (`0.1`, not `0.10000000149011612`); lossless, `float32(x)` is unchanged | `h5util.f32_to_float` |

## 7. Open questions (for the instrument user)

1. ~~Instrument PC time zone~~: answered 2026-12-06, US Pacific wall time ±5 min (§3). Open: is the PC's Windows time-zone setting wrong by 3 h (would explain the file modified time)?
2. Units of the detector window/layer thicknesses and of specimen `Thickness`.
3. What `QuantMethod` 10, `DetectorType` 113 and `Provenance` encode (only needed if they are to be shown decoded).
4. ~~`REGION` convention, `SamplingRegionType` values, maps, lines~~: answered by the 2026-12-06 sample (sections
   7-9). Open: BSE images, multi-detector data, a map that does not cover the whole field (`RelativeWidth` < 1).
5. Why some maps store quant in percent with net counts (section 5, "Two quant conventions"): APEX version or a
   quant-mode setting? Only matters to know when to expect it; the reader detects it by the sum.
