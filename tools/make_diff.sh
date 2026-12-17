#!/usr/bin/env bash
# === Workspace tool: marked-up comparison of two drafts ===
# Purpose: produce the two diff files that accompany a new draft, as for V10 against V08:
#          a PDF with added text in blue and removed text struck out in red (latexdiff), and a plain line-by-line
#          diff of the LaTeX sources.
# Method:  latexdiff --math-markup=coarse --graphics-markup=both on the two single-file sources, compiled with
#          latexmk inside paper/ so that the figures are found. Auxiliary files are removed afterwards.
# Run:     bash tools/make_diff.sh paper/CCGG_semiclassical_vacua_V11.tex paper/CCGG_semiclassical_vacua_V12.tex   (before V11 moved to previous/)
#          Output: paper/<NEW>_vs_<OLD>_diff.pdf and paper/<NEW>_vs_<OLD>.diff
set -euo pipefail
if [ $# -ne 2 ]; then
  echo "usage: bash tools/make_diff.sh OLD.tex NEW.tex"
  exit 1
fi
ROOT="$(dirname "$(readlink -f "$0")")/.."
OLD="$(readlink -f "$1")"
NEW="$(readlink -f "$2")"
o="$(basename "$OLD" .tex)"; n="$(basename "$NEW" .tex)"
name="${n}_vs_${o##*_}"                        # e.g. CCGG_semiclassical_vacua_V10_vs_V08
cd "$ROOT/paper"
latexdiff --math-markup=coarse --graphics-markup=both "$OLD" "$NEW" > "${name}_diff.tex"
# latexdiff may put \DIFaddendFL at the start of the line with \bottomrule after an added last table row, which
# stops pdflatex ("Misplaced \noalign", seen 10 Dec 2026): move the marker to the end of the row before it
perl -0pi -e 's/(\\tabularnewline|\\\\)\s*\n\\DIF(add|del)endFL\s*\\(bottomrule|midrule|hline)/\\DIF$2endFL $1\n\\$3/g' "${name}_diff.tex"
# the same after a changed tabular preamble (seen 16 Dec 2026): the empty marker moves in front of \begin{tabular}
perl -0pi -e 's/(\\begin\{tabular\}[^\n]*)\n\\DIF(add|del)endFL\s*\\(toprule|midrule|hline)/\\DIF$2endFL $1\n\\$3/g' "${name}_diff.tex"
latexmk -pdf -interaction=nonstopmode -halt-on-error "${name}_diff.tex" > /dev/null
latexmk -c "${name}_diff.tex" > /dev/null
diff -u --label "$o.tex" --label "$n.tex" "$OLD" "$NEW" > "${name}.diff" || true   # diff exits 1 when files differ
echo "wrote paper/${name}_diff.pdf and paper/${name}.diff"
