# Semiclassical vacua of Covariant Canonical Gauge Gravity — draft V12, paper and code

D. Vasak (FIAS), 16 December 2026.

## Contents

```
paper/   CCGG_semiclassical_vacua_V12.tex / .pdf   single-file source and PDF of the current release;
         ..._V12_vs_V11_diff.pdf: changes against V11
         sv_main.tex + s*.tex                       the same paper split into sections
         fig_*.pdf, fig_decay_tikz.tex              figures
code/    all symbolic and numerical scripts behind the paper, with intermediate data (*.pkl)
         code/README.md                             index: every script, its place in the paper, how to run it
REPRODUCE.md                                        four benchmark results recomputed from the scripts alone:
                                                    inputs, settings, tolerances, expected output
                                                    (one command: bash tools/reproduce.sh)
```

## Licence and citation

The code in `code/` and `tools/` is published under the MIT licence (`LICENSE`). The text and figures of the paper
in `paper/` remain under the author's copyright until publication. Contact: D. Vasak, FIAS,
vasak@fias.uni-frankfurt.de. Citation data: `CITATION.cff`.

## Working on this folder locally (VSCodium on Linux)

```
SETUP_VSCODIUM.md    step-by-step guide: installation, first runs, the paper, Claude, long calculations
setup.sh             creates the Python environment .venv with the exact versions of requirements.txt
requirements.txt     Python packages and versions
.vscode/             VSCodium settings, tasks (Terminal > Run Task) and debug configurations
CLAUDE.md            context for Claude Code: conventions, style rules, how to run the code
notes/STATUS.md      state of the project and the open programme; notes/history/ has the earlier summaries
tools/               check_env.py (environment check), flatten_tex.py (single-file paper), make_diff.sh (diffs),
                     reproduce.sh (the four benchmarks of REPRODUCE.md from a clean copy of the code)
paper/previous/      single-file drafts V08 to V11 (V10 and V11 with PDF, V11 with its diff against V10) and the
                     author's edit file V101, for diffs
```

## New in V12 (16 December 2026)

Revision after the referee report on V11 (`notes/CCGG_V11_referee_report.pdf`, major revision); every point and its
resolution is in `notes/V11_referee_worklist.md`.

- **Corrections:** the scaling map of Sec. 2.8 was written in the inverse direction; torsion-free FLRW with a changing
  Hubble rate exists only at lambda = lambda_0/2, as H^2 = lambda/3 + C/a^4 (Sec. 3.2, eq. lamrad); the vacuum classes
  are a guide, not a classification; the bound on g1 is conditional on the universe being near a stable state; the
  VLTI bound for Sgr A* excludes hair with delta > 0.01 at one standard deviation; scope statements (coupling range
  0.2 <= g3/Mp^2 <= 1e3, e-folding times, M_* as the end of the instabilities found) in abstract, text and conclusions;
  "semiclassical" defined precisely, with what a renormalised quantum source would add (Sec. 1).
- **Ghosts in spin 1 and spin 2** (Sec. 4.4, App. D, `code/cosmo/ghost_kinetic.mpl`): the kinetic matrix after the
  multipliers are eliminated, in closed form; every de Sitter state has one negative direction in spin 2 and at least
  one in spin 1, also where the spin-1 multiplet is overdamped (near lambda_c), which the energy test of V11 missed.
- **Plane waves bounded for all initial data** (Sec. 4.5, Table 5, App. G, `code/cosmo/planewave_svd.py`): largest
  growth G <= 2.98 on all five backgrounds for x0 = 100 ... 1e4, in a measure that counts each component as it enters
  the energy of a short wave; up to x = 1e6 the high-frequency structure is that of a strongly hyperbolic system. A
  uniform bound and strong hyperbolicity still need a proof. V11's growing transient is a property of the measure.
- **No-go proved** (Proposition 7.1, proof in App. B, `code/mod/nogo_spin2.mpl`): with R.R as the only
  curvature-squared term, every torsion term leaves a ghost or a tachyon in spin 2, because the torsion contains no
  derivative of the connection; map to the couplings of Lin, Hobson and Lasenby.
- **Wald entropy** (Sec. 7.5): the first-order Noether charge of Jacobson and Mohd extended to the torsion term, tested
  by the first law; entropy at equal mass with an error estimate (`code/bhm/entropy_error_check.py`).
- **Earlier work compared** (Secs. 1, 3.4, 4.5, 6.1, 7.5, 9): the self-accelerating torsionful de Sitter solution of
  Nikiforova, Randjbar-Daemi and Rubakov and its gradient instability (absent on vacuum B), and the black holes of
  torsion bigravity.
- **Einstein-Cartan limit** (Sec. 4.2): g1 = g3 = 0 gives Einstein-Cartan theory and, in vacuum, GR (Hehl et al.); the
  limit is singular (no canonical form, torsionful vacua at infinite curvature, tachyons of flat spacetime growing
  ever faster). The paragraph on g3 -> 0 is corrected: modes with diverging negative squared mass do not freeze.
- **Consistent propagation** (Sec. 4.5, Sec. 9): the Velo-Zwanziger question (Fabbri and Tecchiolli, Yo and Nester).
  In CCGG the kinetic matrix of all spatial components has full rank, so the number of degrees of freedom (20) cannot
  change between backgrounds; causal propagation is checked on the vacua; the general characteristic analysis is open.
- **Referee recheck of V12** (`notes/CCGG_V12_referee_summary.pdf`, 16 Dec): the norm of App. G now is the one of the
  code (no constant factors g3, g1; they would change G by at most 1.8); plane-wave statements limited to the tested
  backgrounds and wavenumbers, proof of a uniform bound open; the kinetic-sign argument qualified where the multiplier
  block is singular (isolated points, two on the stable branch of B at the sample couplings); abstract states the
  evidence for each black-hole branch; "linear e-folding time" throughout; Huang and Ma's constant-torsion de Sitter
  solutions cited as the special case of A and B at g3 = 2 Mp^2, lambda = lambda_0; duplicate reference removed.
- **Reproduction recipe:** `REPRODUCE.md` and `bash tools/reproduce.sh [REV]` recompute four benchmark results from a
  clean copy of the code (plane-wave gain, a real and a complex small-hole mode, the zero mode behind M_*).
- **Code headers** renumbered to V12 by label (only Tables 5-10 became 6-11); repository cleaned (superseded snapshots
  removed, earlier drafts in `paper/previous/`).

## New in V11 (15 December 2026)

- **Author's review V101 carried out:** all 53 tags of the edit file (`notes/V101_worklist.md`) and the review items
  1-13 of 9 Dec 2026. Secs. 1-4 rewritten with every equation derived; Secs. 5-10 and the appendices revised for
  postgraduate readers; equation numbers by section; appendices, figures and tables numbered by first reference;
  the appendices start on a new page under the heading "Appendices".
- **Maple** as the symbolic engine (`code/_maple/ccgg_core.mpl` and the scripts listed in `code/README.md`): Secs. 3-5
  and Apps. D, H re-derived for arbitrary couplings and checked against the SymPy derivations of V10.
- **Scales made explicit:** the unit of length L = sqrt(g1)/Mp of the scaling symmetry (new eq. Lunit, Sec. 2.8);
  small and large black holes are defined relative to L; statements in Planck units made scale-free.
- **New results:**
  - the complete homogeneous spectrum in closed form (de Sitter and vacua A, B); V10's fitted slopes are exact;
    the stable ranges hold for Mp^2/2 <= g3 <= 8 Mp^2, with a narrow gap near lambda_c for g3 < Mp^2/2 and a new
    upper end lambda_1b for g3 > 8 Mp^2; stability chart for all signs of the couplings (Fig. chartall);
  - an unstable branch of vacua with vector and axial torsion (Fig. bif);
  - torsion-free non-Einstein vacua at special lambda (Einstein static universe, dS2 x S2, AdS2 x S2);
  - the observed cosmological constant requires g1 >~ 1e120 (new Sec. 6.1); the natural length is the Hubble radius;
  - plane-wave perturbations of the vierbein and the connection, of all helicities, integrated with their exact
    time dependence on de Sitter space and vacuum B: none grows (Sec. 4.5, App. G);
  - small black holes (all astrophysical ones) are radially unstable for every g3 computed (0.2 to 1000 Mp^2):
    small-hole limit r_h/L -> 0 of the radial equations (App. F), growth rates >= 0.7 kappa_h, real below
    g3 = 2.93 Mp^2 and a complex pair above (Fig. g3scan); exact static boost modes at g3 = 4/((n+2)^2 - 2) for
    every n (hypergeometric equation, Jacobi polynomials), g3* = 3.8316 Mp^2 of the slow mode; V10's statement that
    small holes are stable at g3 = 3 Mp^2 is corrected;
  - black holes inside vacuum B (g3 = 10 Mp^2, Sec. 5.5, Fig. bhB): a branch with strong hair that leaves
    Schwarzschild-de Sitter just below lambda_c, a minimum of lambda along it (0.2751 Mp^2 for r_h = 0.05 Mp^-1,
    0.3766 Mp^2 for 0.1 Mp^-1), and a growing complex radial mode on every computed member;
  - general quadratic torsion term: corrected spin-1 masses (eq. spectrummod); CCGG plus the teleparallel torsion
    scalar is tachyon-free for every g3 > 0 in the window max(g3/8, (2 Mp^2 - g3)/4) < Upsilon < (g3 + 4 Mp^2)/8;
    its vacua, ghosts and black holes (new Sec. 7.6);
  - an exact radiation condition at infinity for complex radial modes: no growing oscillating mode of Schwarzschild
    above M_* at the radii examined (Secs. 7.5, 7.6, App. F);
  - propagator (spin-projection) analysis of flat spacetime (Sec. 7.2, App. B): with the square of the curvature as
    the only curvature-squared term, no quadratic torsion term removes both ghosts and tachyons;
  - Fig. aura, a picture of the hairy black holes of the modified theory (Sec. 7.5);
  - the assessment of CCGG (cosmology viable, black holes decide) in abstract, introduction and conclusions.
- **One figure style** for all figures (`code/_tools/figstyle.py`).
- **Code:** every script carries a header with the V11 numbering (`code/_tools/headers.py`, converted from V10 by
  label); `code/README.md` lists every script. Licence (MIT) and citation data prepared for the public repository.
- Appendix "Comparison with the published equations" removed; new appendices "Methods and checks", "Constants and
  thresholds" and "Plane waves on de Sitter space and on vacuum B".

## New in V10

- **Table of contents** after the abstract.
- **Sec. 4.4 rewritten for postgraduate readers.** It explains what a ghost is, why a ghost can run away
  when modes interact, why the expansion acts as friction, and what a fixed point, linearisation,
  attractor and basin are.
- **Two explanatory figures in Sec. 4.4:**
  - Fig. 11, a toy model of a ghost and an ordinary oscillator, with and without expansion.
  - Fig. 12, a sketch of vacuum B and its coordinate copies as an attracting set with its basin.
- **Sec. 8:**
  - Plain explanations of continued fractions and of the post-Newtonian parameters.
  - New Fig. 26 showing where the hair lives in the Rezzolla-Zhidenko form, and why the coefficients have
    to be fitted rather than read off at the horizon.
- **App. G:** the temporal gauge and automatic differentiation are explained in plain terms.

## New in V09

- Nonlinear stability of the stable states against homogeneous perturbations (Sec. 4.4, Fig. 11, App. G).
  - A new, independent code (`code/ghost/`) evolves the full homogeneous field equations with a general
    tetrad and connection: 30 variables and 10 constraints, derived by automatic differentiation with JAX.
  - It reproduces the linear spectrum of vacuum B exactly.
  - It shows that B is an attractor: apart from nine coordinate modes, all modes decay, and the spin-1 ghost
    is damped by the expansion.
  - Basin of B at λ = 0: every perturbation whose three size measures (relative change of H, shear in units
    of H, relative change of S·S) were all below 1.1 returned to B.
- Appendices ordered by their first citation in the main text: A variation, B comparison with the published
  equations, C checks, D irreducible decomposition, E homogeneous equations, F static equations, G numerical
  methods.
- Style pass:
  - British spelling (parametrisation, parametrised).
  - No colons in headings.
- Code consolidated:
  - 186 scripts carry a header with title, place in the paper, method and run command.
  - The core engines carry inline comments.
  - 134 exploratory or superseded scripts were moved to `<directory>/archive/`.
  - `code/README.md` is the index.

## Earlier drafts

- **V08:** Rezzolla-Zhidenko parametrisation and comparison with the shadow measurements of the Event Horizon
  Telescope (Sec. 8); hair parameter χ; small black holes and a second torsion coupling; scaling symmetry.
- **V07:** radial stability of all black holes, Wald entropy and first law, interiors.
