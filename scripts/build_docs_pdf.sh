#!/bin/bash
# Rebuild the PDF version of each markdown doc in docs/, with horizontal
# rules between every table row (booktabs longtable + \hline). Needed
# because plain pandoc->PDF doesn't support row-separator lines directly
# for pipe tables; I insert \hline after each \tabularnewline in the
# intermediate .tex.
#
# Usage:  scripts/build_docs_pdf.sh [name ...]
# With no arguments, builds every doc listed in DOCS below. Otherwise
# builds only the named ones (basename, with or without the .md suffix).
#
# Requires pandoc, plus a XeTeX-based engine: either xelatex (from a full
# TeX Live / MacTeX install) or tectonic, which is self-contained and
# fetches only the packages each document needs. Either works -- the docs
# use fontspec/unicode-math via the mainfont setting in their YAML header,
# and tectonic is built on XeTeX, so both render identically.
set -e

DOCS_DIR="$(cd "$(dirname "$0")/../docs" && pwd)"
DOCS=(assumptions_and_placeholders sensitivity_analyses)

command -v pandoc >/dev/null 2>&1 || {
    echo "error: pandoc not found on PATH; cannot rebuild the PDFs." >&2
    exit 1
}

if command -v xelatex >/dev/null 2>&1; then
    ENGINE=xelatex
elif command -v tectonic >/dev/null 2>&1; then
    ENGINE=tectonic
else
    echo "error: neither xelatex nor tectonic found on PATH." >&2
    echo "       install one:  brew install tectonic" >&2
    exit 1
fi
echo "Using TeX engine: $ENGINE"

if [ "$#" -gt 0 ]; then
    DOCS=()
    for arg in "$@"; do DOCS+=("${arg%.md}"); done
fi

BUILD="$(mktemp -d)"
trap 'rm -rf "$BUILD"' EXIT

for name in "${DOCS[@]}"; do
    src="$DOCS_DIR/$name.md"
    [ -f "$src" ] || { echo "error: $src not found" >&2; exit 1; }

    # The docs' YAML sets mainfont: "Latin Modern Roman", which makes
    # fontspec resolve the font by its human-readable system name. That
    # needs a fontconfig database, which a full TeX Live install has but
    # tectonic does not, so tectonic errors with "font cannot be found".
    # Dropping the line for tectonic only costs nothing visually: pandoc's
    # template still loads lmodern.sty, so the typeface is Latin Modern
    # either way. The source .md is never modified -- this filters a copy.
    src_in="$src"
    if [ "$ENGINE" = "tectonic" ]; then
        src_in="$BUILD/$name.md"
        grep -v '^mainfont:' "$src" > "$src_in"
    fi

    pandoc "$src_in" -o "$BUILD/$name.tex" -s -V linkcolor:blue

    python3 - "$BUILD/$name.tex" <<'PY'
import re, sys
path = sys.argv[1]
with open(path) as f:
    txt = f.read()
txt = re.sub(r'\\tabularnewline\n(?!\\bottomrule)', '\\\\tabularnewline\n\\\\hline\n', txt)
with open(path, 'w') as f:
    f.write(txt)
PY

    if [ "$ENGINE" = "xelatex" ]; then
        # Twice, so longtable column widths settle.
        (cd "$BUILD" && xelatex -interaction=nonstopmode "$name.tex" > "$name.log" 2>&1)
        (cd "$BUILD" && xelatex -interaction=nonstopmode "$name.tex" > "$name.log" 2>&1)
    else
        # tectonic reruns to convergence on its own, so one invocation is enough.
        (cd "$BUILD" && tectonic --chatter minimal "$name.tex" > "$name.log" 2>&1) || {
            echo "error: tectonic failed for $name; log follows" >&2
            tail -30 "$BUILD/$name.log" >&2
            exit 1
        }
    fi

    [ -f "$BUILD/$name.pdf" ] || {
        echo "error: no PDF produced for $name; log follows" >&2
        tail -30 "$BUILD/$name.log" >&2
        exit 1
    }

    cp "$BUILD/$name.pdf" "$DOCS_DIR/$name.pdf"
    echo "Built $DOCS_DIR/$name.pdf"
done
