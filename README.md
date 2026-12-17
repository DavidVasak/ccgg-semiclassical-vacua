# Semiclassical vacua of Covariant Canonical Gauge Gravity: code and data

This repository holds the paper *Semiclassical vacua of Covariant Canonical Gauge Gravity* by D. Vasak (Frankfurt
Institute for Advanced Studies, FIAS), draft V12 of 17 December 2026, together with every symbolic and numerical
script behind its results and the intermediate data they produce.

Each script that produces a result of the paper starts with a header that names the place in the paper it serves
(section, equation, figure or table), the method, and the command that runs it.

## What is where

| Path | Content |
|---|---|
| `paper/CCGG_semiclassical_vacua_V12.pdf` | the paper (single-file LaTeX source next to it) |
| `paper/sv_main.tex`, `paper/s*.tex` | the same paper split into sections, with the figures `fig_*` |
| `paper/CCGG_semiclassical_vacua_V12_vs_V11_diff.pdf` | changes against the previous draft V11 |
| `paper/previous/` | earlier drafts V08 to V11 |
| `code/` | the scripts, in topic folders, with stored intermediate results (`*.pkl`) and run logs |
| `code/README.md` | index: every script, its place in the paper, what it does |
| `REPRODUCE.md`, `tools/reproduce.sh` | four benchmark results recomputed from the scripts alone |
| `setup.sh`, `requirements.txt` | the Python environment with the exact package versions used |
| `tools/` | helpers: environment check, single-file paper, diffs between drafts |

References in the script headers to `notes/...` and task labels (`Task: V101-L1326`, `V11-T5`, ...) point to the
author's working notes, which are not part of this deposit. They are not needed to run or check anything.

## Requirements

- Linux with bash and git.
- Python 3.13 with the package versions of `requirements.txt`. `bash setup.sh` creates the environment `.venv`
  (with `uv` if it is installed, otherwise with the system Python). Activate it with `source .venv/bin/activate`
  and check it with `python tools/check_env.py`.
- Maple 2026.2 to repeat the symbolic derivations (`*.mpl`) and for `tools/reproduce.sh`. The Python scripts do
  not call Maple; they use the stored results of the derivations.
- A LaTeX installation (pdflatex, latexmk, bibtex) only to rebuild the paper.

## Running a script

Start every script from its own folder, because scripts find their neighbours and data files by relative paths:

```
cd code/<folder>
python <script>.py <arguments>          # Python; the arguments are given in the header line "Run:"
maple -q <script>.mpl > <script>.out    # Maple
```

The `*.pkl` files hold derivations that take minutes to hours. The scripts load them instead of deriving again.
Units and conventions: reduced Planck mass M_p = 1, signature (+,-,-,-). The sample couplings of the paper are
g1 = 7/3, g3 = 5/7.

## Checking the code

```
bash tools/reproduce.sh
```

recomputes four results that carry the main claims of the paper (a plane-wave bound, a real and a complex growth
rate of small black holes, a static zero mode) from a clean copy of the scripts, starting from the Maple
derivations, and compares them with the expected values. It takes about two minutes. `REPRODUCE.md` lists the
inputs, the numerical settings, the tolerances and the expected output.

## Licence and citation

The code in `code/` and `tools/` is published under the MIT licence (`LICENSE`). The text and the figures of the
paper in `paper/` remain under the author's copyright until publication.

If you use the code, please cite the paper and this repository. Citation data are in `CITATION.cff` (GitHub shows
them under "Cite this repository").

Contact: D. Vasak, FIAS, vasak@fias.uni-frankfurt.de.

## Versions

The repository is updated in snapshots. Each commit corresponds to a draft of the paper and names it in its
message.
