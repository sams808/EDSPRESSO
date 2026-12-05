# edsapp

Offline desktop app and command line for EDAX APEX `.edaxh5` SEM-EDS projects: browse the project
tree, read every metadata field with its unit, and export metadata, spectra, images and figures.
Raw files are opened read-only and never modified.

Status: format notes and P1 (reader, browser, metadata export, methods text). Spectra (P2) and
images (P3) follow. The file format is documented in [docs/FORMAT.md](docs/FORMAT.md).

## Use

```
py -3.11 -m edsapp info PATH.edaxh5
py -3.11 -m edsapp export PATH.edaxh5 --metadata [--out FOLDER]
py -3.11 -m edsapp methods PATH.edaxh5
py -3.11 -m edsapp gui [PATH.edaxh5]
```

Default output folder: `processed/<file stem>/` next to the file, or next to its `raw/` folder
when the file sits in one.

## License

MIT, Sami Soudani.
