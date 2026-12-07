#!/bin/bash
# Install or update EDSPRESSO on a Mac. The one-line install (the latest release, downloaded and checked):
#
#     curl -fsSL https://raw.githubusercontent.com/sams808/EDSPRESSO/main/packaging/install_mac.sh | bash
#
# Or from a disk image you already have, in Terminal:
#
#     bash install_mac.sh                                   # the newest matching disk image next to this script,
#                                                           # else in ~/Downloads, else the mounted image it sits in
#     bash install_mac.sh ~/Downloads/EDSPRESSO-x.y.z-macos-arm64.dmg
#
# Why it works the first time: macOS stops an app that is not notarised by Apple when it was downloaded with a
# browser, Mail, Messages or AirDrop (the file carries the com.apple.quarantine attribute, and the copied app inherits
# it). A script started with `bash file` is only read by bash, so Gatekeeper does not stop it; the script removes the
# quarantine attribute from the installed copy after checking it, and EDSPRESSO then opens without a security
# message.
#
# What it does: checks macOS (15 Sequoia or later) and the processor (Apple silicon or Intel), picks the matching
# disk image (arm64 or x86_64), compares it with SHA256SUMS.txt when that file lies next to it, mounts it read-only,
# verifies the app's signature, refuses while EDSPRESSO runs, copies the app next to the old one and swaps it in
# (/Applications, or ~/Applications when /Applications cannot be written), removes the quarantine attribute from the
# copy, verifies it and opens EDSPRESSO.
#
# Options (environment variables):
#   EDSPRESSO_INSTALL_DIR=/path       where EDSPRESSO.app goes (default /Applications, else ~/Applications)
#   EDSPRESSO_NO_OPEN=1               do not open EDSPRESSO at the end
#   EDSPRESSO_SELFTEST=1              run EDSPRESSO's self-test after installing (under a minute)
# Written for the bash 3.2 that macOS ships with.
set -eu

APP_NAME="EDSPRESSO.app"
MIN_MACOS=15                     # = packaging/min_macos.txt (major), measured on the bundle by macos_minos.py

say() { printf '%s\n' "$*"; }
fail() {
    printf '\nEDSPRESSO was NOT installed: %s\n' "$*" >&2
    exit 1
}

# ---------------------------------------------------------------------------------------------- this Mac
[ "$(uname -s)" = "Darwin" ] || fail "this installer is for macOS."
MACOS="$(sw_vers -productVersion)"
MAJOR="${MACOS%%.*}"
case "$MAJOR" in ''|*[!0-9]*) fail "could not read the macOS version ($MACOS)." ;; esac
if [ "$MAJOR" -lt "$MIN_MACOS" ]; then
    fail "EDSPRESSO needs macOS $MIN_MACOS Sequoia or later, and this Mac has macOS $MACOS. Update macOS in System Settings > General > Software Update (if this Mac can run macOS $MIN_MACOS), then run this again."
fi
# Apple silicon even when Terminal itself runs under Rosetta (uname -m would say x86_64 there)
if [ "$(sysctl -n hw.optional.arm64 2>/dev/null || echo 0)" = "1" ]; then ARCH="arm64"; CHIP="Apple silicon"
else ARCH="x86_64"; CHIP="Intel"; fi
say "This Mac: macOS $MACOS, $CHIP ($ARCH)."

HERE="$(cd "$(dirname "$0")" 2>/dev/null && pwd || echo .)"

# ---------------------------------------------------------------------------------------------- the disk image
newest() {   # newest EDSPRESSO-*-macos-<arch>.dmg in folder $1 ('' when none)
    ls -t "$1"/EDSPRESSO-*-macos-"$2".dmg 2>/dev/null | head -n 1 || true
}
mounted_at() {  # where disk image $1 is mounted when it is attached already ('' otherwise)
    # same path, or the same file name (a folder name with accents can come back from hdiutil in another Unicode form)
    hdiutil info 2>/dev/null | awk -F'\t' -v img="$1" '
        function base(s) { sub(/.*\//, "", s); return s }
        /^=+$/ { inimg = 0 }
        /^image-path/ { p = $0; sub(/^image-path[ \t]*:[ \t]*/, "", p); inimg = (p == img || base(p) == base(img)) }
        inimg && /^\/dev\// && NF >= 3 && $NF ~ /^\// { print $NF; exit }'
}
DMG=""
DL=""
FROM_GITHUB=0
SRC_DIR=""                       # a folder holding EDSPRESSO.app (an image mounted already)
if [ "$#" -gt 0 ] && [ "$1" = "--from-github" ]; then
    shift
    FROM_GITHUB=1
fi
if [ "$#" -eq 0 ] && [ ! -f "$0" ]; then
    FROM_GITHUB=1                # piped from curl (curl ... | bash): no folder of ours, fetch the latest release
fi
if [ "$FROM_GITHUB" = "1" ]; then
    # github.com/<repo>/releases/latest redirects to .../releases/tag/v<version> (no API rate limit). Files that curl
    # downloads carry no quarantine attribute; the checksum of the release is required in this mode.
    REPO="sams808/EDSPRESSO"
    URL="$(curl -fsSLI -o /dev/null -w '%{url_effective}' "https://github.com/$REPO/releases/latest" || true)"
    V="${URL##*/tag/}"; V="${V#v}"
    case "$V" in ''|*[!0-9.]*) fail "could not find the latest EDSPRESSO release on github.com/$REPO (is this Mac online?)." ;; esac
    DL="$(mktemp -d "${TMPDIR:-/tmp}/edspresso-dl.XXXXXX")"
    BASE="https://github.com/$REPO/releases/download/v$V"
    say "Downloading EDSPRESSO $V for $CHIP ..."
    curl -fL --retry 3 --progress-bar -o "$DL/EDSPRESSO-$V-macos-$ARCH.dmg" "$BASE/EDSPRESSO-$V-macos-$ARCH.dmg"         || fail "the download of $BASE/EDSPRESSO-$V-macos-$ARCH.dmg failed."
    curl -fsSL --retry 3 -o "$DL/SHA256SUMS.txt" "$BASE/SHA256SUMS.txt" || fail "the download of SHA256SUMS.txt failed."
    grep -q "EDSPRESSO-$V-macos-$ARCH.dmg" "$DL/SHA256SUMS.txt" || fail "SHA256SUMS.txt of the release does not list the disk image."
    set -- "$DL/EDSPRESSO-$V-macos-$ARCH.dmg"
fi
if [ "$#" -gt 0 ] && [ -n "$1" ]; then
    [ -e "$1" ] || fail "no such file: $1"
    if [ -d "$1" ] && [ -d "$1/$APP_NAME" ]; then SRC_DIR="$(cd "$1" && pwd)"
    elif [ -d "$1" ] && [ "${1%.app}" != "$1" ]; then SRC_DIR="$(cd "$1/.." && pwd)"
    else DMG="$1"; fi
else
    DMG="$(newest "$HERE" "$ARCH")"
    [ -n "$DMG" ] || DMG="$(newest "$HOME/Downloads" "$ARCH")"
    if [ -z "$DMG" ] && [ -d "$HERE/$APP_NAME" ]; then SRC_DIR="$HERE"; fi
    if [ -z "$DMG" ] && [ -z "$SRC_DIR" ]; then
        OTHER="x86_64"; [ "$ARCH" = "x86_64" ] && OTHER="arm64"
        if [ -n "$(newest "$HERE" "$OTHER")$(newest "$HOME/Downloads" "$OTHER")" ]; then
            fail "only the $OTHER disk image was found, and this Mac needs EDSPRESSO-<version>-macos-$ARCH.dmg."
        fi
        fail "no EDSPRESSO-<version>-macos-$ARCH.dmg next to this script or in Downloads. Put the disk image there, or give its path: bash install_mac.sh /path/to/EDSPRESSO-<version>-macos-$ARCH.dmg"
    fi
fi

TMP="$(mktemp -d "${TMPDIR:-/tmp}/edspresso-install.XXXXXX")"
MNT="$TMP/mnt"
OURS=0                           # 1 while this script has the image mounted at $MNT (a Finder mount is left alone)
cleanup() {
    if [ "$OURS" = "1" ]; then
        hdiutil detach -quiet "$MNT" 2>/dev/null || hdiutil detach -force -quiet "$MNT" 2>/dev/null || true
    fi
    rm -rf "$TMP" 2>/dev/null || true
    if [ -n "$DL" ]; then rm -rf "$DL" 2>/dev/null || true; fi
}
trap cleanup EXIT

if [ -n "$DMG" ]; then
    DMG="$(cd "$(dirname "$DMG")" && pwd -P)/$(basename "$DMG")"
    NAME="$(basename "$DMG")"
    case "$NAME" in
        *-macos-"$ARCH".dmg) ;;
        *-macos-*.dmg) fail "$NAME is for another processor: this Mac needs the disk image ending in -macos-$ARCH.dmg." ;;
    esac
    say "Disk image: $DMG"
    SUMS="$(dirname "$DMG")/SHA256SUMS.txt"
    if [ -f "$SUMS" ]; then
        EXPECTED="$(awk -v f="$NAME" '$2 == f || $2 == "*" f {print $1}' "$SUMS")"
        if [ -n "$EXPECTED" ]; then
            ACTUAL="$(shasum -a 256 "$DMG" | awk '{print $1}')"
            [ "$EXPECTED" = "$ACTUAL" ] || fail "the disk image does not match SHA256SUMS.txt (expected $EXPECTED, got $ACTUAL): get it again."
            say "Checksum OK (SHA256SUMS.txt)."
        else
            say "SHA256SUMS.txt does not list $NAME: checksum not checked."
        fi
    else
        say "No SHA256SUMS.txt next to the disk image: checksum not checked (the signature is checked below)."
    fi
    mkdir -p "$MNT"
    SRC_DIR=""
    for attempt in 1 2 3; do
        if hdiutil attach -readonly -nobrowse -noautoopen -quiet -mountpoint "$MNT" "$DMG" 2>/dev/null \
                && [ -d "$MNT/$APP_NAME" ]; then
            SRC_DIR="$MNT"; OURS=1; break
        fi
        # opened in Finder already: hdiutil reuses that mount instead of mounting the image a second time
        OPENED="$(mounted_at "$DMG")"
        if [ -n "$OPENED" ] && [ -d "$OPENED/$APP_NAME" ]; then
            SRC_DIR="$OPENED"; say "The disk image is open in Finder already ($OPENED): using it."; break
        fi
        sleep $((attempt * 3))
    done
    [ -n "$SRC_DIR" ] || fail "the disk image could not be opened (is it complete? try downloading it again)."
fi
[ -d "$SRC_DIR/$APP_NAME" ] || fail "no $APP_NAME in $SRC_DIR."
codesign --verify --deep --strict "$SRC_DIR/$APP_NAME" 2>/dev/null || fail "the signature of the app in the disk image does not verify."
VERSION="$(/usr/libexec/PlistBuddy -c 'Print :CFBundleShortVersionString' "$SRC_DIR/$APP_NAME/Contents/Info.plist" 2>/dev/null || echo '?')"
say "Signature OK: EDSPRESSO $VERSION."

# ---------------------------------------------------------------------------------------------- install
DEST="${EDSPRESSO_INSTALL_DIR:-}"
if [ -z "$DEST" ]; then
    if [ -w /Applications ]; then DEST="/Applications"; else DEST="$HOME/Applications"; fi
fi
mkdir -p "$DEST" || fail "could not create the folder $DEST."
[ -w "$DEST" ] || fail "this account cannot write in $DEST. Run this from an administrator account, or set EDSPRESSO_INSTALL_DIR to a folder of your own."

if pgrep -x EDSPRESSO >/dev/null 2>&1; then          # asked, not forced: no Automation prompt, nothing cut short
    fail "EDSPRESSO is running: quit it first (menu EDSPRESSO > Quit EDSPRESSO, or Command-Q), then run this again."
fi

# a complete new copy next to the old one, then swapped in (never a half-written app)
NEW="$DEST/.EDSPRESSO-$VERSION-installing.app"
rm -rf "$NEW"
ditto "$SRC_DIR/$APP_NAME" "$NEW" || fail "could not copy EDSPRESSO into $DEST (is the disk full?)."
if [ "$OURS" = "1" ]; then hdiutil detach -quiet "$MNT" 2>/dev/null && OURS=0 || true; fi
if [ -e "$DEST/$APP_NAME" ]; then
    if ! rm -rf "$DEST/$APP_NAME" 2>/dev/null; then
        rm -rf "$NEW"
        fail "macOS did not let Terminal replace the EDSPRESSO already in $DEST. Allow it in System Settings > Privacy & Security > App Management (switch Terminal on), or drag the old EDSPRESSO to the Trash, then run this again."
    fi
fi
mv "$NEW" "$DEST/$APP_NAME" || fail "could not move EDSPRESSO into place in $DEST."
APP="$DEST/$APP_NAME"
# the copy inherits the disk image's quarantine attribute (a downloaded image has one): removed after the checks above
xattr -dr com.apple.quarantine "$APP" 2>/dev/null || true
if xattr -p com.apple.quarantine "$APP" >/dev/null 2>&1; then
    fail "the quarantine attribute could not be removed from $APP."
fi
codesign --verify --deep --strict "$APP" 2>/dev/null || fail "the installed copy's signature does not verify."
GOT="$("$APP/Contents/MacOS/EDSPRESSO" --version 2>/dev/null || true)"
[ -n "$GOT" ] || fail "the installed EDSPRESSO does not start (EDSPRESSO --version printed nothing)."
say "Installed: $APP ($GOT)."

if [ "${EDSPRESSO_SELFTEST:-0}" = "1" ]; then
    say "Running the self-test (under a minute) ..."
    "$APP/Contents/MacOS/EDSPRESSO" --selftest --out "$TMP/selftest.json" || fail "the self-test failed (see above)."
fi

if [ "${EDSPRESSO_NO_OPEN:-0}" != "1" ]; then
    say "Opening EDSPRESSO ..."
    open "$APP" || fail "EDSPRESSO is installed in $DEST but did not open: open it from there."
fi
say ""
say "Done. EDSPRESSO $VERSION is in $DEST: open it from there, or with Spotlight (Command-Space, EDSPRESSO)."
say "Double-click an .edaxh5 file in Finder to open it in EDSPRESSO."
say "To update later, run the same install command again."
