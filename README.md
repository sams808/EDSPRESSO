# edspresso

Offline desktop app and command line for EDAX APEX `.edaxh5` SEM-EDS projects: browse the project
tree, read every metadata field with its unit, and export metadata, spectra, images and figures.
Raw files are opened read-only and never modified.

Status: P1 (reader, browser, metadata, methods text) and P2 (spectra: overlay, normalization,
line markers from xraylib, ROIs with background and Poisson uncertainties, ratios, EDAX quant as
wt% / at% / oxide wt%, CSV / EMSA / XLSX / figure export) and P3 (images: display-only levels and
gamma, recorded crop / 90° rotation, scale bar from the calibrated pixel size, info bar, analysis outlines,
raw TIFF with pixel size in the resolution tags, annotated PDF / SVG / PNG). Maps and line scans follow. The file format is documented in [docs/FORMAT.md](docs/FORMAT.md).

## Use

```
edspresso info PATH.edaxh5
edspresso export PATH.edaxh5 --all [--out FOLDER]
edspresso export PATH.edaxh5 --roi "Se:L,Si" --ratio Se/Si --nominal nominal.csv --groups ISG,LAW --xlabel "Se (mol%)"
edspresso methods PATH.edaxh5
edspresso gui [PATH.edaxh5]
```

Default output folder: `processed/<file stem>/` next to the file, or next to its `raw/` folder
when the file sits in one.

## License

MIT, Sami Soudani.
