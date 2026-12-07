# Installing EDSPRESSO on a Mac

EDSPRESSO runs on macOS 15 Sequoia or later (macOS 26 included), on Apple silicon (M1 and later) and on Intel Macs.

## Install in one line (recommended)

Open **Terminal** (Command-Space, type Terminal, Return), paste this line, press Return:

```
curl -fsSL https://raw.githubusercontent.com/sams808/EDSPRESSO/main/packaging/install_mac.sh | bash
```

It downloads the latest release for your Mac (Apple silicon or Intel), checks it against the release checksums,
installs EDSPRESSO in Applications and opens it, with no security warning. Run the same line again to update.

## Install from the disk images

## What you need

From the person who sent you EDSPRESSO, or from the release page:

| File | For |
|---|---|
| `EDSPRESSO-<version>-macos-arm64.dmg` | Macs with Apple silicon (M1, M2, M3, M4, ...) |
| `EDSPRESSO-<version>-macos-x86_64.dmg` | Intel Macs |
| `install_mac.sh` | the installer script (also inside each disk image) |
| `SHA256SUMS.txt` | checksums of the disk images (optional, checked when present) |

Not sure which processor your Mac has? Apple menu > About This Mac: "Chip Apple M..." means Apple silicon,
"Processor Intel..." means Intel. When in doubt, put both disk images in the same folder: the installer picks the
right one.

## Install (recommended: two minutes, no security warning)

1. Put the disk image, `install_mac.sh` and (if you have it) `SHA256SUMS.txt` in your **Downloads** folder.
2. Open **Terminal** (⌘Space, type `Terminal`, press Return).
3. Type `bash ` (with a space after it), drag `install_mac.sh` from Finder into the Terminal window, press Return.

The installer:

- checks your macOS version and processor and picks the matching disk image;
- compares the disk image with `SHA256SUMS.txt` when that file is next to it;
- opens the disk image read-only and checks the app's signature;
- copies EDSPRESSO to **/Applications** (or to the **Applications** folder in your home folder when your account
  cannot write to /Applications);
- removes the "downloaded from the internet" flag from the installed copy, so macOS does not block it;
- opens EDSPRESSO.

It stops with a plain message (and changes nothing) when something is wrong: wrong processor, macOS too old,
damaged download, EDSPRESSO still running.

You can also give the disk image explicitly:

```
bash ~/Downloads/install_mac.sh ~/Downloads/EDSPRESSO-<version>-macos-arm64.dmg
```

## Install by hand (without Terminal)

1. Double-click the disk image. Drag **EDSPRESSO** onto the **Applications** shortcut next to it.
2. Eject the disk image (⌘E in Finder).
3. Open EDSPRESSO from Applications. Because EDSPRESSO is not notarised by Apple, macOS shows
   *"EDSPRESSO" Not Opened* the first time. Click **Done** (not *Move to Trash*).
4. Open **System Settings > Privacy & Security**, scroll down to the message about EDSPRESSO and click
   **Open Anyway**, then confirm with your password or Touch ID.

This is needed once per installed version. The note `If macOS blocks EDSPRESSO.txt` on the disk image says the
same thing, plus the Terminal command for the case where macOS reports the app as "damaged":

```
xattr -dr com.apple.quarantine /Applications/EDSPRESSO.app
```

## Using EDSPRESSO on a Mac

- Open a project: **File > Open** (⌘O), drag an `.edaxh5` file onto the window or onto EDSPRESSO in the Dock, or
  double-click it in Finder (the first time, Finder may ask which app to use: choose EDSPRESSO; to make it
  permanent: select the file, ⌘I, *Open with: EDSPRESSO*, **Change All...**).
- Context menus: Control-click (or a two-finger click on the trackpad).
- Keyboard shortcuts: **Help > Keyboard shortcuts** lists them with ⌘.
- Quit: **EDSPRESSO > Quit EDSPRESSO** (⌘Q).
- Settings (theme, text size, recent files, window layout, plot style) are kept in
  `~/Library/Application Support/edspresso`. **Tools > Open settings folder** shows it in Finder.

## Update

Run the installer again with the new disk image (quit EDSPRESSO first). Your settings are kept.

## Uninstall

Drag **EDSPRESSO** from Applications to the Trash. To also remove your settings, delete the folder
`~/Library/Application Support/edspresso` (in Finder: Go > Go to Folder..., ⇧⌘G, paste the path).

## Checking an installation

In Terminal:

```
/Applications/EDSPRESSO.app/Contents/MacOS/EDSPRESSO --version
/Applications/EDSPRESSO.app/Contents/MacOS/EDSPRESSO --selftest
```

The self-test opens the bundled sample project, exports it to a temporary folder, opens the main window and
closes it. It prints one line per check and ends with `self-test PASSED: n/n checks`; it writes nothing into the app and does not touch your
settings.
