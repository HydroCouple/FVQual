#!/bin/sh
# SPDX-License-Identifier: MIT
# Run the repository-root Doxyfile irrespective of the caller's directory.
set -eu
repo=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
cd "$repo"
for program in doxygen dot python3; do
    if ! command -v "$program" >/dev/null 2>&1; then
        echo "FVQual manual build needs $program on PATH." >&2
        exit 1
    fi
done
doxygen Doxyfile
html="$repo/docs/doxygen/html"
test -s "$html/index.html"
manual=$(find "$html" -name fvq_manuals.html -type f | head -n 1)
test -n "$manual" && test -s "$manual" || { echo "FVQual manual landing page missing" >&2; exit 1; }
printf 'FVQual documentation: %s/index.html\nFVQual manuals: %s\n' "$html" "$manual"
