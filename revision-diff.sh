#!/usr/bin/env bash
# ===================================================================
# revision-diff.sh — content-only, change-marked (latexdiff) PDF
# between a reviewed baseline and the current revised manuscript.
#
# The manuscript source is manuscript.qmd and Quarto regenerates the
# whole .tex each render, so a naive latexdiff of the committed .tex
# would drown in format noise (and here the format also changed:
# two-column -> single-column). This script controls for that by
# rendering the OLD content with the CURRENT format config, so the
# marked-up PDF shows ONLY prose/citation changes.
#
# Usage:
#   ./revision-diff.sh [BASELINE_GIT_REF]     # default: reviewed-2026-07-13
#
# Output: _diff/manuscript-diff.pdf
# ===================================================================
set -euo pipefail

BASE="${1:-reviewed-2026-07-13}"
ROOT="$(git rev-parse --show-toplevel)"
export PATH="$HOME/Library/TinyTeX/bin/universal-darwin:$PATH"
WORK="$ROOT/_diff"
BASEWT="$WORK/base"

cleanup() { git -C "$ROOT" worktree remove --force "$BASEWT" >/dev/null 2>&1 || true; }
trap cleanup EXIT

command -v latexdiff >/dev/null 2>&1 || { echo "Installing latexdiff via tlmgr..."; tlmgr install latexdiff; }

rm -rf "$WORK"; mkdir -p "$WORK"

echo "[1/4] Rendering revised (current) manuscript -> new.tex"
( cd "$ROOT" && quarto render manuscript.qmd --to pdf >/dev/null )
cp "$ROOT/manuscript.tex" "$WORK/new.tex"

echo "[2/4] Rendering baseline content ($BASE) in the CURRENT format -> old.tex"
git -C "$ROOT" worktree add --quiet --detach "$BASEWT" "$BASE"
# Overlay the current format config + assets onto the baseline content,
# so only manuscript.qmd prose (and references.bib) differ.
cp "$ROOT/_quarto.yml" "$BASEWT/_quarto.yml"
rm -rf "$BASEWT/tex";         cp -r "$ROOT/tex"         "$BASEWT/tex"
rm -rf "$BASEWT/_extensions"; cp -r "$ROOT/_extensions" "$BASEWT/_extensions"
[ -d "$ROOT/figures" ] && { rm -rf "$BASEWT/figures"; cp -r "$ROOT/figures" "$BASEWT/figures"; }
cp "$ROOT/royal-society-of-chemistry.csl" "$BASEWT/" 2>/dev/null || true
( cd "$BASEWT" && quarto render manuscript.qmd --to pdf >/dev/null )
cp "$BASEWT/manuscript.tex" "$WORK/old.tex"
cleanup

echo "[3/4] latexdiff old.tex vs new.tex -> diff.tex"
latexdiff "$WORK/old.tex" "$WORK/new.tex" > "$WORK/diff.tex" 2>"$WORK/latexdiff.log" || true

echo "[4/4] Compiling diff.tex -> manuscript-diff.pdf"
# Compile from repo root so figures/ paths resolve; keep aux files in _diff.
( cd "$ROOT" && \
  lualatex -interaction=nonstopmode -output-directory="$WORK" "$WORK/diff.tex" >/dev/null 2>&1 || true; \
  lualatex -interaction=nonstopmode -output-directory="$WORK" "$WORK/diff.tex" >/dev/null 2>&1 || true )
if [ -f "$WORK/diff.pdf" ]; then
  mv "$WORK/diff.pdf" "$WORK/manuscript-diff.pdf"
  echo "Done -> _diff/manuscript-diff.pdf  (additions underlined/blue, deletions struck/red)"
else
  echo "diff.pdf not produced; inspect _diff/diff.log and _diff/latexdiff.log"
  exit 1
fi
