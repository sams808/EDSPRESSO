# Standards library: spec file

`edspresso standards build SPEC.json` builds the library used by the Composition tab (Method > Standards library).
The method is described in `edspresso/core/standards.py` and in the user manual (section 15). The spec file and the
library hold measured values: keep them outside the repository.

## Spec file

```json
{
  "kv": 20.0,
  "toa_deg": 35.0,
  "min_wt": 0.01,
  "files": ["standards_2025", "more/one_file.edaxh5"],
  "compositions": "standards_compositions.json",
  "aliases": {"caf2": "Fluorite"},
  "cup_pa": [["2025-01-15 10:05", 800.0], ["2025-01-15 11:40", 806.5]],
  "exclude": [
    {"field": "S1_Example-2", "reason": "other probe current, no cup reading"},
    {"field_contains": ["fluor"], "unless_contains": "amp096", "reason": "wrong amplifier time"}
  ],
  "leave_out": {"O": {"TiO2": "O K at the Ti L edge"}}
}
```

| Key | Meaning |
|---|---|
| `kv` | beam energy of the library; spectra at another energy are skipped (counted in the summary) |
| `toa_deg` | take-off angle (degrees) of the spectra; others are skipped |
| `min_wt` | an element below this mass fraction of a standard gives no reference (default 0.01) |
| `files` | `.edaxh5` files, or folders searched for them; relative to the spec file |
| `compositions` | `{standard: {element symbol: wt %}}`, inline or the name of a JSON file next to the spec; each composition is normalised to 100 % |
| `aliases` | field-name spelling (lower case) to standard name |
| `cup_pa` | Faraday-cup readings `["YYYY-MM-DD hh:mm", pA]` on the instrument clock of the files; a spectrum takes the latest reading of its day before it, else the first after it (counted in the notes) |
| `exclude` | fields left out, each with its reason: `field` (exact name) or `field_contains` (any of the strings) with an optional `unless_contains` |
| `leave_out` | per element, standards left out of that element's reference, each with its reason; a name that is not in `compositions` is an error |

A field names its standard by an optional prefix (`S12_`, `MAC3_`, `12_`) followed by the standard's name up to the
first `-`, `_` or space, compared without case. Fields that name no standard are skipped and counted.

## What is computed

For every spectrum of a standard, every excited line family of its elements (and C, for the coat) is fitted
(`core.fitnet`). For each element at or above `min_wt`, the pure-element equivalent intensity is

    P = (net counts / live time / beam current) / (C * ZAF_standard / ZAF_pure)

with the XPP matrix correction and Reed's characteristic fluorescence (`core.matrix`). The reference of an element
is the median over standards of the per-standard medians. The spread between standards and the
leave-one-standard-out error (each standard quantified from the others, against its certified composition
renormalised over the quantified elements) are stored with it and shown in the Composition tab.

A peak gives a reference only when its net counts are determined and at least 3 sigma above zero; the others are
counted per line in the "skipped" list of the summary. The summary ends with notes on what the build did to its
input: certificates whose total is more than 1 % away from 100 (renormalised), spectra normalised with a cup
reading taken after them, spectra kept with a remark of the peak fit (listed per spectrum in the spectra file),
standards left out of the leave-one-out error. A spec with a missing entry, a cup reading of 0 pA or an unknown
name stops the build with a sentence; a build with no usable spectrum writes nothing.

A compound entered as not measured in the Composition tab (a formula with one element besides oxygen and its wt %
of the whole sample) enters the matrix at that fixed fraction (`standards.quantify(..., fixed=...)`); the measured
elements, with their oxygen by stoichiometry, share the rest. The entered element joins the reported fractions.
When O is measured, the oxygen of the entry is part of the measured oxygen and is not added. In the oxide tables
(`core.quant.quant_table`) an entered compound is its own row, named as typed and held at the wt % typed; the
oxides of the measured elements are normalised to the rest. The composition CSV marks these rows in the `entered`
column and leaves their net counts empty.

## Another beam energy

A sample measured at a beam energy with no library is quantified with the library nearest in beam energy, converted
to the sample's energy (`standards.library_at`, `standards.converted`). Each reference is multiplied by

    P(E) / P(E_library) = [R (1/S) f(chi)] at E / [R (1/S) f(chi)] at E_library

for the pure element: the ionisations an electron makes while it slows down from the beam energy to the edge (the
ionisation cross section integrated over the stopping power, 1/S), less the backscatter loss R, times the absorption
factor f(chi), all from the same XPP model (`matrix.pure_intensity`). The constants of a line (fluorescence yield,
line weight, detector efficiency) are the same at both energies and cancel. The matrix correction of the sample is
then computed at the sample's energy, as with a measured library.

- A reference is converted only when its line family is still the element's analytical line at the new energy (the
  first of K, L, M with an overvoltage of 2). An element measured on its K line at 20 kV and fitted on its L line at
  10 kV has no reference at 10 kV and is reported as not quantified.
- `edspresso standards show --kv 10` prints the references used at 10 kV, the factor applied to each and the
  references that were not converted.
- The Composition tab and the exported record say that the references were converted and from which energy. A
  converted line below an overvoltage of 2 is named: it is weak, and its intensity is steep in beam energy.
- Spreads and leave-one-standard-out errors stay those measured at the library's energy. The error of the conversion
  is not in the ± of the result.
- A converted library is never written to `standards.json`. A library measured at the energy of the samples (`build`
  with that `kv`) takes the place of the conversion for that energy.

## Limits

- Conversion to another beam energy: an estimate. It is tested for consistency with the model (the closed form
  against a numerical integration of the published equations, a synthetic glass) and has been compared with a
  measurement on one standard only (one pair of lines, 10 kV against 20 kV), which is not a validation. The largest
  errors are expected for lines below 1 keV, whose absorption correction at the higher energy is large, and for
  lines close to their excitation threshold, where a small difference in landing energy (charging, coating) moves
  the intensity a lot.
- No continuum fluorescence; mass absorption coefficients from xraylib. On Pouchou and Pichoir's database of
  measured binary k-ratios the correction reproduces the compositions within 1.2 % (lines above 3 keV), 3 %
  (1 to 3 keV) and 15 % (below 1 keV, mostly rows next to an absorption edge), 1 sigma.
- A sample spectrum has no beam-current reading, so unknowns are normalised to 100 %.
- An element that is not measured (B, Li, H) is missing from the matrix too, which changes the absorption of the
  soft lines. For a glass with 17 wt % B2O3 the correction computed without boron shifts the result by itself:
  oxygen measured directly reads 6 % low against Si, Na2O 4 % low and ZrO2 5 % high (computed with this module's
  own model for exact intensities). Oxygen taken by stoichiometry avoids the first; entering the compound in
  the Composition tab (Not measured: `B2O3 17.3`) puts it in the matrix and in the total, which removes the others
  as far as the entered content is right.
- Light elements carry the largest errors; an element with a single standard has no spread and no
  leave-one-standard-out error (shown as unknown).
