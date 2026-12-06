# Installing EDSPRESSO on Windows

EDSPRESSO runs on 64-bit Windows 10 and 11. No administrator rights are needed.

## Installer (recommended)

1. Double-click `EDSPRESSO-<version>-windows-x64-setup.exe`.
2. EDSPRESSO is not signed with a paid code-signing certificate, so Windows SmartScreen may show
   *Windows protected your PC*. Click **More info**, then **Run anyway**.
3. Choose **Install for me only** (no administrator password; the default) and follow the steps. Options:
   - *Create a desktop shortcut* (on by default);
   - *Open .edaxh5 files with EDSPRESSO* (off by default): a double-click on an `.edaxh5` file in Explorer then
     opens it in EDSPRESSO. Without it, right-click the file > *Open with* > EDSPRESSO works too.

EDSPRESSO is installed in `%LOCALAPPDATA%\Programs\EDSPRESSO`, with a Start menu entry.

### Update

Run the setup of the new version; it replaces the old one in place (quit EDSPRESSO first). Settings are kept.

### Uninstall

**Settings > Apps > Installed apps > EDSPRESSO > Uninstall** (or *Uninstall EDSPRESSO* in the Start menu). This
removes the program, its shortcuts and the `.edaxh5` association. Your settings stay in `%APPDATA%\edspresso`;
delete that folder to remove them too.

## Portable zip (no installation)

Unzip `EDSPRESSO-<version>-windows-x64.zip` anywhere (for example a USB stick) and run
`EDSPRESSO\EDSPRESSO.exe`. Nothing is registered in Windows; delete the folder to remove it. Settings go to
`%APPDATA%\edspresso` as with the installer.

## Command line

The installed folder also holds `edspresso-cli.exe`, the console version for scripts:

```
"%LOCALAPPDATA%\Programs\EDSPRESSO\edspresso-cli.exe" --version
"%LOCALAPPDATA%\Programs\EDSPRESSO\edspresso-cli.exe" info "D:\data\project.edaxh5"
"%LOCALAPPDATA%\Programs\EDSPRESSO\edspresso-cli.exe" export "D:\data\project.edaxh5" --all --out D:\data\figures
"%LOCALAPPDATA%\Programs\EDSPRESSO\edspresso-cli.exe" --selftest
```

The self-test opens the bundled sample project, exports it to a temporary folder, opens the main window and closes
it. It prints one line per check and ends with `self-test PASSED: n/n checks`; it writes nothing into the program
folder and does not touch your settings.

## Where things are

| What | Where |
|---|---|
| Program (installer) | `%LOCALAPPDATA%\Programs\EDSPRESSO` |
| Settings (theme, text size, recent files, window layout, plot style) | `%APPDATA%\edspresso` (**Tools > Open settings folder**) |
| Licences | `LICENSE`, `THIRD_PARTY_LICENSES.txt` and `LICENSES\` in the program folder |
