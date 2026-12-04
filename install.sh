#!/bin/sh
# pvcdo installer for Linux. No root needed: installs into its own virtual environment.
#   sh install.sh              viewer + command line
#   sh install.sh --cli-only   command line only (servers, Alpine, old systems)
#   sh install.sh --uninstall
# Variables: PVCDO_PYTHON (interpreter), PVCDO_HOME, PVCDO_BIN
set -eu

SRC=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
HOME_DIR=${PVCDO_HOME:-$HOME/.local/share/pvcdo}
BIN_DIR=${PVCDO_BIN:-$HOME/.local/bin}
VENV=$HOME_DIR/venv
MODE=full

for arg in "$@"; do
    case $arg in
        --cli-only) MODE=cli ;;
        --uninstall) MODE=uninstall ;;
        -h|--help) sed -n '2,6p' "$0"; exit 0 ;;
        *) echo "unknown option: $arg" >&2; exit 2 ;;
    esac
done

die() { echo "install.sh: $*" >&2; exit 1; }

remove_links() {
    for name in pvcdo pvcdo-gui; do
        link=$BIN_DIR/$name
        if [ -L "$link" ]; then
            case $(readlink "$link") in "$VENV"/*) rm -f "$link" ;; esac
        fi
    done
}

if [ "$MODE" = uninstall ]; then
    remove_links
    rm -rf "$VENV"
    echo "pvcdo removed."
    exit 0
fi

good_python() {
    "$1" -c 'import sys; sys.exit(sys.version_info < (3, 10))' >/dev/null 2>&1
}

PY=
if [ -n "${PVCDO_PYTHON:-}" ]; then
    good_python "$PVCDO_PYTHON" || die "$PVCDO_PYTHON is not Python 3.10 or newer"
    PY=$PVCDO_PYTHON
else
    for c in python3 python3.13 python3.12 python3.11 python3.10 python; do
        if command -v "$c" >/dev/null 2>&1 && good_python "$c"; then PY=$c; break; fi
    done
fi
[ -n "$PY" ] || die "Python 3.10 or newer not found. Install it, or use environment.yml with conda (see INSTALL.md)."

echo "Using $($PY --version 2>&1)"
mkdir -p "$HOME_DIR" "$BIN_DIR"
remove_links
rm -rf "$VENV"
"$PY" -m venv "$VENV" || die "cannot create a virtual environment (Debian/Ubuntu: sudo apt install python3-venv)"
"$VENV/bin/python" -m pip install --quiet --upgrade pip || echo "warning: could not upgrade pip"

try_install() {
    echo "Installing pvcdo $1 ..."
    "$VENV/bin/python" -m pip install "$SRC$1"
}

RESULT=
if [ "$MODE" = full ]; then
    if try_install "[gui,formats]"; then RESULT=full
    else echo "warning: the viewer could not be installed here; trying the command line only"
    fi
fi
if [ -z "$RESULT" ]; then
    if try_install "[formats]"; then RESULT=cli
    elif try_install ""; then RESULT=minimal
    else die "installation failed (see the pip messages above)"
    fi
fi

# GRIB and shapefiles: optional, so a failure here never costs you the rest
if [ "$RESULT" != minimal ]; then
    try_install "[grib]" || echo "warning: GRIB packages not installed; .grb files will not open"
fi
if [ "$RESULT" = full ]; then
    try_install "[gis]" || echo "warning: GIS packages not installed; shapefile overlays will not work"
fi

ln -s "$VENV/bin/pvcdo" "$BIN_DIR/pvcdo"
[ "$RESULT" = full ] && ln -s "$VENV/bin/pvcdo-gui" "$BIN_DIR/pvcdo-gui"

"$VENV/bin/pvcdo" --help >/dev/null || die "installed, but pvcdo does not start"

case $RESULT in
    full)
        echo "Installed: viewer and command line."
        "$VENV/bin/python" -c 'from PySide6 import QtWidgets' 2>/dev/null ||
            echo "warning: Qt cannot load. Install the system libraries listed in INSTALL.md." ;;
    cli) echo "Installed: command line (no viewer)." ;;
    minimal) echo "Installed: command line, NetCDF only (no Zarr, GeoTIFF or viewer)." ;;
esac
case ":$PATH:" in
    *":$BIN_DIR:"*) ;;
    *) echo "Add this to your shell profile:  export PATH=\"$BIN_DIR:\$PATH\"" ;;
esac
