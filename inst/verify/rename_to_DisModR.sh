#!/bin/bash
# Rename the package from DisModR -> DisModR in place.
#
# Steps:
#   1. Bulk substitute "DisModR" -> "DisModR" in every text file (R, Rmd,
#      md, sh, py, DESCRIPTION, NAMESPACE, etc.).
#   2. Rename the three vignette files (DisModR-*.Rmd -> DisModR-*.Rmd).
#   3. Move the package directory itself.
#
# Run from the repo root (/Users/chris/Documents/Claude/Projects/DISMOD).
set -euo pipefail

ROOT="/Users/chris/Documents/Claude/Projects/DISMOD"
SRC="$ROOT/DisModR"
DST="$ROOT/DisModR"

if [ ! -d "$SRC" ]; then
  echo "Source $SRC does not exist; aborting."
  exit 1
fi
## macOS is case-insensitive by default, so $DST resolves to the same
## inode as $SRC. We do not refuse on case-insensitive filesystems; we
## just do a two-step rename below.

cd "$SRC"

## Strip generated artefacts that get regenerated anyway, to avoid them
## bloating the rename diff.
rm -rf doc Meta

## In-place text replace DisModR -> DisModR everywhere it occurs.
find . -type f \
  \( -name "*.R" -o -name "*.Rmd" -o -name "*.md" -o -name "*.sh" \
     -o -name "*.py" -o -name "*.csv" \
     -o -name "DESCRIPTION" -o -name "NAMESPACE" -o -name "LICENSE" \
     -o -name "*.Rd" \) \
  ! -path "./inst/verify/dismod_help_html/*" \
  -print0 | while IFS= read -r -d '' f; do
    if grep -q DisModR "$f"; then
      /usr/bin/sed -i '' 's/DisModR/DisModR/g' "$f"
      echo "  rewrote $f"
    fi
  done

## Rename the three vignettes.
for v in vignettes/DisModR-introduction.Rmd \
         vignettes/DisModR-validation.Rmd \
         vignettes/DisModR-assumptions.Rmd; do
  if [ -f "$v" ]; then
    new=$(echo "$v" | sed 's/DisModR/DisModR/')
    git mv "$v" "$new" 2>/dev/null || mv "$v" "$new"
    echo "  vignette $v -> $new"
  fi
done

## Rename the package directory. On case-insensitive macOS we have to
## do this in two steps: DisModR -> DisModR_tmp_ -> DisModR.
cd "$ROOT"
mv "$SRC" "${SRC}_tmp_"
mv "${SRC}_tmp_" "$DST"
echo "  directory DisModR/ -> DisModR/"

echo "Rename complete."
