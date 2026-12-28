# EDSPRESSO

Desktop app and command line for EDAX APEX `.edaxh5` SEM-EDS projects: explore electron images with every analysis
outlined, overlay and compare spectra, identify elements, explore spectrum maps and line scans, and export
publication figures (PNG, PDF, SVG, TIFF) with a JSON record of every source and setting.
Raw files are opened read-only and their data are never modified; the only write is the name of an item renamed in
the Project panel, with the original name kept in the file.

- **User manual**: [edspresso/data/USER_MANUAL.md](edspresso/data/USER_MANUAL.md) (also in the app: Help > User
  manual, F1)
- **Installing**: [docs/INSTALL_WINDOWS.md](docs/INSTALL_WINDOWS.md), [docs/INSTALL_MAC.md](docs/INSTALL_MAC.md)
  (Mac in one line: `curl -fsSL https://raw.githubusercontent.com/sams808/EDSPRESSO/main/packaging/install_mac.sh | bash`)
- **File format notes**: [docs/FORMAT.md](docs/FORMAT.md)

## Command line

```
edspresso gui [PATH.edaxh5]
edspresso info PATH.edaxh5
edspresso export PATH.edaxh5 --all [--out FOLDER]
edspresso export PATH.edaxh5 --roi "Si:K,Na" --ratio Na/Si
edspresso methods PATH.edaxh5
edspresso --selftest
```

Default output folder: `processed/<file stem>/` next to the file, or next to its `raw/` folder when the file sits in
one.

## License

MIT, Sami Soudani.
