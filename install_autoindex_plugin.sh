#!/bin/bash
# Installs the auto-indexing (unit-cell search) plugin into GSAS-II (Export menu) -- macOS/Linux
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
DEST="$HOME/.GSASII/exports"
mkdir -p "$DEST"
cp "$HERE/G2export_AutoIndex.py" "$HERE/g2_autoindex.py" "$DEST/"
echo "Files copied to: $DEST"
echo
if command -v Conograph >/dev/null 2>&1 || [ -n "$CONOGRAPH" ] || [ -x "$HOME/ProjectPowderConograph/Conograph/src/Conograph" ]; then
  echo "Conograph found."
else
  echo "Conograph not found automatically: give its path in the plugin window."
  echo "(The dichotomy, trial-and-error and GSAS-II methods work without it.)"
fi
echo
echo "Restart GSAS-II: Export -> Entire project as -> (user) Auto-index (find unit cell)"
