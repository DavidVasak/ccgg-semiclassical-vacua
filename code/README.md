# Code of "Semiclassical vacua of Covariant Canonical Gauge Gravity", draft V12

Every script that produces a result of the paper carries a header with its title, the place in the paper
(section, figure, table or equation, numbering of V11), the method, and the command that runs it. The core
engines also carry inline comments on the key steps. Exploratory, diagnostic and superseded scripts of
earlier drafts were moved to `<directory>/archive/`. They are not needed to reproduce V11 and are kept for
the record, each with a short header of its own.

## Maple core (V11)

`_maple/ccgg_core.mpl` implements the definitions of Sec. 2 (field strengths, Lagrangian density, Euler-Lagrange
equations) with explicit index loops; every Maple script reads it. Run Maple scripts from their folder with
`maple -q script.mpl > script.out`. Each Maple header names the task it serves (`Task:`, see notes/V101_worklist.md).
`_maple/ccgg_quad.mpl` builds the Lagrangian truncated at second order in the perturbations (about 100 MB instead of
more than 5 GB for 20-28 perturbation functions); `_maple/test_quad.mpl` checks it against `ccgg_core.mpl`.

## Requirements

Python 3.13 with SymPy, NumPy, SciPy, mpmath, Matplotlib, dill and JAX (CPU is sufficient), in the exact
versions of `../requirements.txt`. `bash setup.sh` in the workspace folder installs them into `.venv` and checks
that every stored `.pkl` file loads.

## How to run

Run each script from its own directory, for example `cd code/bh; python3 polish.py ...`. Paths between
directories are relative (`../bh/...`). Figure scripts write into `paper/`. Most `.pkl` files are
intermediate results (derived equations, solved branches, scan outputs). They are included so that later steps
can be run without repeating the expensive symbolic derivations, which take minutes to hours.

## Conventions shared by all scripts

- Signature (+,-,-,-), Mp = 1 (reduced Planck mass), Lorentz indices i, j, k, coordinate indices mu, nu.
- omega_{ij mu} with lower Lorentz indices, R^i_{j mn} = d_m om_n - d_n om_m + [om_m, om_n],
  S^i_{mn} = (1/2)(d_n e^i_m - d_m e^i_n + om^i_{jn} e^j_m - om^i_{jm} e^j_n).
- Lagrangian L = det(e) [ -g1/4 R_ijkl R^ijkl - (1/2)(R + 2 lam) + c1 S_ikl S^ikl + c2 S_ikl S^lki + c3 v_i v^i ],
  with CCGG c1 = g3/2, c2 = c3 = 0. Sample couplings g1 = 7/3, g3 = 5/7. Modified theory g1 = 1, c1 = 3/2, c3 = -2.

## Pipelines in brief

1. Symbolic reductions (SymPy) produce `*.pkl` files with reduced Lagrangians and Euler-Lagrange equations:
   `tors/derive.py` (static), `cosmo/flrw.py` (homogeneous), `review/ds_spectrum.py` (quadratic action of all
   homogeneous perturbations), `bh/ef_derive_lam.py` and `bhm/ef_derive_mod.py` (horizon-regular static frame),
   `tdep/tdep_derive.py` (radial perturbations).
2. Spectra: `review/ds_eigs.py` solves det M(sigma) = 0 on any homogeneous background; `review/ghost_ds.py` adds the
   energy signs. `ghost/hom.py` is an independent check with the full nonlinear homogeneous system.
3. Black holes: horizon power series by FFT on a circle (`bh/bhL.py`), two-sided shooting (`bh/contL.py`), Newton or
   Broyden on the matching residual (`bh/newton_core.py`, `bhm/nonlin0.py`).
4. Radial stability: regular horizon solutions by FFT (`tdep/tdep_num.py`), outgoing solutions at r_c
   (`sds/sds_modes.py`), smallest singular value of the matching matrix.

## Index of scripts


### `tors/` - Static reduction, field equations and regular centres (Secs. 2, 5.1-5.4, App. H)

| Script | Paper | What it does |
|---|---|---|
| `analyse.py` | Sec. 5.2 | No torsion: Schwarzschild-de Sitter is the only static solution |
| `axial.py` | Sec. 5.3 (axial torsion), Table 7 | Axial-torsion sectors of the static equations |
| `covcheck.py` | Sec. 2.3, App. B | Covariant field equations against the reduced equations |
| `derive.py` | Sec. 5.1 (ansatz, Tables 6 and 7), App. H | Reduced action of static, spherically symmetric CCGG with general torsion |
| `el.py` | Sec. 5.1, App. H | Euler-Lagrange equations of the static reduction |
| `fe.py` | Sec. 5.2 (no torsion) | Torsion-free static field equations |
| `gb.py` | Sec. 5.3 | Groebner basis of the vector-sector series conditions |
| `gbn.py` | Sec. 5.3 | Groebner basis, numeric couplings |
| `gen.py` | Sec. 5.3 (tensor torsion, at most six parameters) | General static torsion with a regular centre: series analysis |
| `gen2.py` | Sec. 5.3 | General static torsion with a regular centre, extended orders |
| `gsolve.py` | Sec. 5.3 | Lowest-order conditions of the general regular centre |
| `hair.py` | Sec. 5.4 (torsion outside a horizon), App. H.5 | Linear torsion perturbations on Schwarzschild |
| `hair2.py` | Sec. 5.4, App. H.5 | Radial axial torsion on a torsion-free metric |
| `jac.py` | Sec. 5.3 (count of free parameters) | Rank of the linearised regular-centre conditions |
| `jac2.py` | Sec. 5.3 | Rank of the regular-centre conditions, all sectors |
| `ser2.py` | Sec. 5.3 (axial torsion) | Regular-centre series, axial sector |
| `ser3.py` | Sec. 5.3 (vector torsion, eq. staticdS) | Regular-centre series, vector sector (symbolic couplings) |
| `ser3n.py` | Sec. 5.3 | Regular-centre series, vector sector (sample couplings) |
| `series_ax.py` | Sec. 5.3 | Regular-centre series of the axial sector, higher orders |
| `solve_p.py` | Sec. 5.3, the conditions on f1, p0 and g3 | Radial axial torsion at a regular centre |
| `solve_q.py` | Sec. 5.3 | Timelike axial torsion at a regular centre |
| `special.py` | Sec. 5.3 | Axial sectors at the special couplings g3 = -Mp^2 and g3 = -3 Mp^2 |
| `symu.py` | Sec. 5.3, eq. (staticdS) | Radial vector torsion: the de Sitter solution at a regular centre |
| `vector.py` | Sec. 5.3 (vector torsion) | Vector-torsion sector of the static equations |
| `static_derive.mpl` (Maple, V11) | Sec. 5.1, App. H | The twelve static Euler-Lagrange equations |
| `static_compare.py` (V11) | App. H | Maple against SymPy (el.pkl); LaTeX of App. H with second derivatives on the left |
| `static_torsionfree.mpl` (Maple, V11) | Sec. 5.2, Eqs. abcd and E | Torsion-free static equations in the plane curvatures; Schwarzschild-de Sitter |

### `generic/` - Covariant field equations, Noether identities (Secs. 2.3-2.4, Apps. A and B)

| Script | Paper | What it does |
|---|---|---|
| `axcheck.py` | Sec. 2.3-2.4, App. A, App. B | Checks of the generic CCGG field equations (axcheck) |
| `axcheck2.py` | Sec. 2.3-2.4, App. A, App. B | Checks of the generic CCGG field equations (axcheck2) |
| `axcheck3.py` | Sec. 2.3-2.4, App. A, App. B | Checks of the generic CCGG field equations (axcheck3) |
| `bianchi.py` | Sec. 2.3-2.4, App. A, App. B | Checks of the generic CCGG field equations (bianchi) |
| `gencheck.py` | Sec. 2.3-2.4, App. A, App. B | Checks of the generic CCGG field equations |
| `torsionfree_nonEinstein.mpl` (Maple, V11) | Sec. 2.6 (torsion-free vacua) | Einstein static universe, dS2 x S2 and AdS2 x S2 as torsion-free vacua |

### `cosmo/` - Homogeneous isotropic vacua A and B (Secs. 3, 4.2-4.5, Apps. D and G)

| Script | Paper | What it does |
|---|---|---|
| `flow.py` | Sec. 4.2 (decay of flat space towards B) | Nonlinear isotropic flow between the vacua |
| `flrw.py` | Sec. 3.1-3.2, eq. (Lred), App. D | Reduced CCGG action for flat FLRW with homogeneous isotropic torsion |
| `stab.py` | Sec. 3.4 | Fixed points of the homogeneous equations |
| `stab2.py` | Sec. 4.3 (isotropic thresholds) | Linear homogeneous stability, block structure |
| `stab3.py` | Sec. 4.3, Table 11 | Isotropic thresholds lambda_c and lambda_ax |
| `vac.py` | Sec. 3.3-3.4 (vacua A and B, eqs. Hc, c2, kappa), Table 1 | Homogeneous vacua: vector and axial branches |
| `flrw_vacua.mpl` (Maple, V11) | Secs. 3.1-3.4, App. D | Field strengths, reduced Lagrangian, field equations, Noether identity, all vacua, for arbitrary couplings |
| `mixed_vacua.mpl` (Maple, V11) | Sec. 3.3, 4.3, Fig. bif, App. D | Branch of vacua with vector and axial torsion, end points, isotropic exponents |
| `iso_perturbations.mpl` (Maple, V11) | Sec. 4.3, App. D | Linearised isotropic equations, m_v, m_ax, sigma_1, sigma_2, axial mass of B |
| `heteroclinic_AB.mpl` (Maple, P1) | P1, notes/P1_literature.md sec. 2 | De Sitter metric with time-dependent vector torsion: Riccati flow at H^2 = kappa, exact heteroclinic A -> B for all couplings (Huang-Ma's family at g3 = 2Mp^2, lambda_0), relation to the exponents sigma_1, sigma_2 |
| `ds_aniso_masses.mpl` (Maple, V11) | Sec. 4.3 (anisotropic thresholds), Table Bspec, App. D | Exact spin-1 and spin-2 masses on torsion-free de Sitter and on A, B |
| `ghost_kinetic.mpl` (Maple, V12) | Sec. 4.4 (paragraph "Ghosts that do not oscillate", Eqs. kindS, kinB), App. D | Reduced kinetic matrix A_r = A - E^T D^-1 E per spin on de Sitter, A and B in closed form; negative directions in spin 2 (always one) and spin 1 (at least one) for g1, g3 > 0 |
| `ds_spectrum_general.mpl` (Maple, V11) | Sec. 7.6 (CCGG plus the teleparallel term), eq. dSlinesgen | General torsion term: FLRW equations = CCGG with g3 -> g_v, g_a (checked), closed-form spectrum on de Sitter and on A, B, thresholds in the whole CCGG+teleparallel window, spectra at T3 and T57 |
| `graviton_content.mpl` (Maple, V11) | Sec. 4.1, Table spincontent, App. D | Content of the massless graviton (no torsion) |
| `planewave_hel2.mpl`, `planewave_hel1.mpl`, `planewave_hel0.mpl` (Maple, V11) | Sec. 4.5, App. G | Plane waves of helicity 2, 1, 0: quadratic Lagrangian, blocks, frozen-p determinant; save M and the exact Euler-Lagrange equations (`*_M.m`, `planewave_hel0.m`). hel0 computes three gauges (longitudinal, flat, and the incomplete first attempt) |
| `planewave_wkb_check.mpl` (Maple, V11) | App. G | Adds the terms neglected by freezing p; shows which frozen roots are not determined |
| `planewave_exact.mpl` (Maple, V11) | Sec. 4.5, App. G | Exact time dependence: shuffle algorithm for the constraints, free data vs frozen degree, exports C and A = E^-1 F (`planewave_exact_<tag>{,_A}.txt`) |
| `planewave_exact.py` | App. G | Loader for the exported systems; integration of a basis of solutions (diagnostic) |
| `planewave_modes.py` | Sec. 4.5, Fig. planewaves | Follows each wave mode from x0 to x1 with the exact flow; amplitudes, transient, histories `planewave_modes_<tag>_x<x0>.pkl` |
| `planewave_battery.sh` | Sec. 4.5 | All blocks x 5 backgrounds x x0 = 100, 1000 (logs `planewave_battery_<tag>_x<x0>.log`) |
| `planewave_svd.py` (V12) | Sec. 4.5 (Table planewavesvd), App. G | Largest growth G of ALL initial data (singular values of the evolution map) in a chosen measure; `phys` = energy weights with the Douglis-Nirenberg weights x for components with a gradient along k; `energy`/`unit`/`dyn`/`w<alpha>` for comparison (equal weights give G ~ x0) |
| `planewave_svd_battery.sh` (V12) | Sec. 4.5, Table planewavesvd | planewave_svd.py, norm phys, all blocks x 5 backgrounds x x0 = 100, 1000, 3000, 10^4 (logs `planewave_svd_battery_<bg>_x<x0>.log`) |
| `planewave_highfreq.py` (V12) | App. G (high-frequency structure) | Condition number of the eigenvectors and max Re sigma of the scaled system at x = 1e2..1e6, equal vs physical weights: Jordan-like with equal weights, uniformly diagonalisable and damped with physical weights (`planewave_highfreq.out`) |

### `curved/` - Spatially curved slicings (Sec. 3.5)

| Script | Paper | What it does |
|---|---|---|
| `curved.py` | Sec. 3.5, App. D | Homogeneous configurations with spatial curvature k = +1, -1 |
| `flrw_curved.mpl` (Maple, V11) | Sec. 3.5, App. D | Reduced Lagrangian with spatial curvature K0 (dimension mass^2) |

### `review/` - Spectra of homogeneous perturbations, thresholds, energy signs (Sec. 4)

| Script | Paper | What it does |
|---|---|---|
| `ds_eigs.py` | Sec. 4.2-4.3, Tables 2 and 3, Fig. 9 | Exponents sigma of all homogeneous modes |
| `ds_lamb.py` | Sec. 4.3 | Spectrum of torsion-free de Sitter at given lambda |
| `ds_mod.py` | Sec. 7.2-7.3 | Homogeneous spectrum of the modified theory |
| `ds_scan.py` | Sec. 4.3, Fig. 10 | Stability scan of the torsionful vacua |
| `ds_scan2.py` | Sec. 4.3, Fig. 10 | Stability scan of torsion-free de Sitter and of B |
| `ds_spectrum.py` | Sec. 4.1, eqs. (pertansatz)-(L2) | Quadratic action of all homogeneous perturbations on FLRW backgrounds |
| `ds_thresh.py` | Sec. 4.3, Table 11 (lambda_2, lambda_1a, lambda_1b) | Thresholds of the multiplet masses on de Sitter |
| `ds_thresh2.py` | Table 11 | Fits of the thresholds |
| `ds_tors.py` | Sec. 3.4, eq. (kappa) | H and H_omega of the torsionful vacua |
| `ghost_ds.py` | Sec. 4.4, eq. (LY), Table 4 | Energy signs (Krein signatures) of the homogeneous modes |
| `kin_eff.py` | Sec. 4.4 (A has negative eigenvalues on every state) | Effective kinetic matrix after eliminating auxiliary components |
| `kinsign.py` | Sec. 4.4 (kinetic matrix) | Kinetic sign X^+AX of each mode |
| `kinsign2.py` | Sec. 4.4 | Kinetic signs, extended |
| `kinsign3.py` | Sec. 4.4 | Kinetic signs in the gauge-fixed basis |
| `modes_content2.py` | Sec. 4.1, Table 2, Fig. 5 | Field content of each multiplet |
| `spin2_vec.py` | Sec. 4.2 | Composition of the growing spin-2 mode of flat spacetime |

### `soliton/` - Spectrum around Minkowski, earlier route and energies (Secs. 4.2, 7.2)

| Script | Paper | What it does |
|---|---|---|
| `energies.py` | Sec. 4.2, Sec. 7.2 (ghosts 0+, 1a, 2b) | Spectral polynomial and energy signs on Minkowski |
| `energies2.py` | Sec. 7.2 | Energy signs with mode tracking |
| `energies_known.py` (V11) | Sec. 7.6 (ghosts of CCGG plus the teleparallel term) | Energy signs at the known masses (fast numerical variant of energies.py); reproduces the example point |
| `masses.py` | Sec. 4.2 (Yukawa masses) | Leading behaviour of the static equations at large r |
| `masses2.py` | Sec. 4.2 | Leading behaviour at large r, second variant |
| `spectrum.py` | Sec. 4.2 | Mass spectrum around Minkowski (first version, CCGG) |
| `spectrum2.py` | Sec. 4.2 | Mass spectrum around Minkowski, gauge-fixed |
| `spectrum2S.py` | Sec. 4.2 | Gauge-fixed spectrum, symbolic couplings |
| `spectrumG.py` | Sec. 4.2, Sec. 7.2 | Rest-frame mass spectrum around Minkowski, general torsion term |
| `spectrumS.py` | Sec. 7.2 (masses as functions of the weights) | Symbolic version of spectrumG |

### `evol/` - Reduced nonlinear homogeneous evolutions (Sec. 4.2-4.3)

| Script | Paper | What it does |
|---|---|---|
| `b6_cases.py` | Sec. 4.2-4.3 | Anisotropic decay runs with tensor torsion |
| `b6_check.py` | Sec. 4.2 | Late-time rates of the anisotropic runs |
| `bianchi.py` | Sec. 4.2-4.3 (anisotropic decays) | Axisymmetric Bianchi I reduction |
| `bianchi6.py` | Sec. 4.2-4.3 | Axisymmetric Bianchi I with tensor torsion |
| `bianchi6_run.py` | Sec. 4.2 | Integrator for bianchi6_EL.pkl |
| `bianchi_cases.py` | Sec. 4.2-4.3 (end states, vacuum C of the status report) | Anisotropic decay runs |
| `bianchi_run.py` | Sec. 4.2 | Integrator for bianchi_EL.pkl |
| `figs_new.py` | Figures of earlier drafts (decays of flat space and of the q = 0 state, kinetic matrix); not used in V09 | Figures of the nonlinear decays |
| `fixed.py` | Sec. 4.3 (status of anisotropic end states) | Anisotropic fixed point (vacuum C) |
| `iso.py` | Sec. 4.2 (nonlinear decay of flat space into B, Fig. 7) | Isotropic homogeneous evolution (H, H_omega, axial y) |

### `ghost/` - Full homogeneous nonlinear system and the ghost test (Sec. 4.4, App. F)

| Script | Paper | What it does |
|---|---|---|
| `evolve.py` | Sec. 4.4, App. F | Driver: projection onto the constraints, integration, invariants |
| `gauge_check.py` | Sec. 4.4 | The zero eigenvalues are coordinate gauge |
| `ghost_runs.py` | Sec. 4.4 (basin of B) | Nonlinear evolution of B with the spin-1 ghost excited |
| `ghost_series.py` | Fig. 14a | Time series of ghost-excited evolutions |
| `hom.py` | Sec. 4.4 (nonlinear stability), App. F | Full homogeneous nonlinear CCGG system (general tetrad and connection) |
| `mod_flat.py` | Sec. 4.4, Sec. 7.2 | Flat spacetime of the modified theory with its ghosts excited |
| `other_states.py` | Sec. 4.4 | Same test for torsion-free de Sitter and the q = 0 state |
| `spec.py` | Sec. 4.4 (reproduces the exponents of Table 3) | Linear spectrum of the full homogeneous system on vacuum B |
| `summarise.py` | Sec. 4.4 (bounds 1.15, 3.1, near lambda_c) | Basin of vacuum B from the battery of runs |
| `test_bg.py` | App. F | Check that B and de Sitter are exact fixed points |
| `battery.sh` | Sec. 4.4 (basin of B, Fig. 14b) | The battery of ghost_runs.py evolutions (lambda, kind of perturbation, seed); 1200 s per run, raise for extended runs |

### `mod/` - Modified torsion term, static and homogeneous, spin projection (Sec. 7)

| Script | Paper | What it does |
|---|---|---|
| `analyse.py` | Sec. 7.4 | Map of the scan outcomes |
| `boundary.py` | Sec. 7.4 | Boundaries between outcome classes |
| `build2.py` | Sec. 7.4 | Numerical right-hand side of the radial ODE, stored with dill (`odefun_1_3_-2.pkl`) |
| `centre.py` | Sec. 7.4 | Regular-centre expansion of the sector |
| `flrw_c3.py` | Sec. 7.3 | Homogeneous isotropic reduction with the general torsion term |
| `ode.py` | Sec. 7.4 | First-order radial ODE of the sector |
| `scan.py` | Sec. 7.4 (no asymptotically flat regular solution, 31 x 31 grid) | Scan of regular-centre data (k0, q0) |
| `sector.py` | Sec. 7.4 | Static parity-even sector of the modified theory |
| `series2.py` | Sec. 7.4 | Regular-centre series as functions |
| `shoot.py` | Sec. 7.4 | Shooting from a regular centre (first version) |
| `shoot2.py` | Sec. 7.4 | Shooting from a regular centre |
| `static_c3.py` | Sec. 5.1, Sec. 7.4, App. H | Static spherically symmetric reduction with the general torsion term |
| `flat_spectrum_general.mpl` (Maple, V11) | Sec. 7.2 (eq. spectrummod, tachyon-free region, CCGG plus the teleparallel term) | Six masses of flat spacetime for the general torsion term (V11-T7, corrected spin-1 masses), checked against ghost/hom.py |
| `spin_projection.mpl` (Maple, V11) | Sec. 7.2 (paragraph "Ghosts for every torsion term"), App. B (propagator residues) | Spin projection of flat spacetime: gauge-fixed saturated propagator, rest-frame and light-cone blocks, residue signs for all couplings, the line g_t = 2 Mp^2 (V11-T13). Run with a memory cap: `tools/run_job.sh -o spin_projection.out spinproj 4G code/mod maple -q spin_projection.mpl` |
| `nogo_spin2.mpl` (Maple, V12) | Sec. 7.2 (Proposition nogo), App. B (proof, map to Lin-Hobson-Lasenby) | No-go for flat spacetime from the spin-2 sector alone (V12-R-M4): spin-2 blocks depend only on g1, g_t; no gauge vector in spin 2; kinetic coefficients g_t, -4 g1, +4 g1; residues of 2a, 2b; the line g_t = 2 Mp^2 (O_2 = k^2 diag(Mp^2, -2 g1, 2 g1)); map to (lambda, r_i, t_i) of Lin, Hobson & Lasenby 2019 with their masses and no-ghost signs. 1 s |

### `bh/` - CCGG black holes with torsion hair (Secs. 5.4-5.5, App. F)

| Script | Paper | What it does |
|---|---|---|
| `ansatz.py` | Sec. 5.4 (vector torsion is a gradient) | Gradient ansatz of vector torsion in the static equations |
| `bhB.py` | Sec. 5.5, App. F (stalls) | Direct search for a black hole inside vacuum B |
| `bhB_nearzone.mpl` (V11, Maple) | V11-T5 (notes/T5_bhB.md) | Vacuum B near the centre = de Sitter + boost of the connection; horizon-regular boost of the static limit system (2F1, C1 = 2/Gamma(a)Gamma(b)); its prediction for the hair is NOT confirmed at finite size |
| `bhB_finite.py` (V11) | Sec. 5.5, App. F (V11-T5, notes/T5_bhB.md) | Static black holes with a B-like static region for any g1, g3 (Maple equations): multiple shooting, Gauss-Newton, fixed-hair profiles, branch lambda(chi) (BHB_LAMFREE=1); adaptive continuation `branch` in chi, g3 or g1 (secant predictor, step control, horizon-series re-expansion, remeshing); start from V10 points `fromv10`; validations on SdS (`check`, BHB_SDS=1) |
| `bhB_modes.py` (V11) | Sec. 5.5, Fig. bhB, App. F | Radial modes on a numerical background: regular solutions at r_h by FFT series, outgoing ones by inward QR from near r_c, analytic matching determinant + Muller; `validate` against the series condition at r_c on SdS |
| `bhB_branch_summary.py` (V11) | Sec. 5.5 (black hole inside vacuum B), V11-T5 | Table of the branch with B-like torsion: chi, lambda, beta0, chi/beta0, chi r_h, torsion at r_c against B, metric deviation from SdS |
| `bhB_diag.py` | App. F | Diagnostics of the search inside B |
| `bhL.py` | Sec. 5.5, App. F | Core module: residuals, series and frame conversion |
| `branch.py` | Sec. 5.5, App. F | Schwarzschild-de Sitter reference and bifurcation vector |
| `checkB.py` | Sec. 5.4, eq. (ABstatic) | Vacuum B in static form |
| `contL.py` | Sec. 5.5, App. F (Fig. shooting) | Two-sided shooting |
| `cont_clean.py` | Sec. 5.5 (Fig. 18a) | Branch points at prescribed alpha |
| `cont_clean2.py` | Sec. 5.5 | Branch points at prescribed alpha (second pass) |
| `cont_rh.py` | Sec. 5.5 (Fig. 18b) | Branch in the horizon radius |
| `cont_rh2.py` | Sec. 5.5 | Branch in the horizon radius (second pass) |
| `ef_Bbg.py` | Sec. 5.5 | Vacuum B as background for ef_count |
| `ef_check.py` | Sec. 5.5, App. F | Exact solutions in the horizon-regular frame |
| `ef_count.py` | Sec. 5.5 (parameter count 8 / 5 / 5) | Local dimension at a regular point or a Killing horizon |
| `ef_count2.py` | Sec. 5.5 | Parameter count, general backgrounds |
| `ef_count3.py` | Sec. 5.5 | Parameter count at the cosmological horizon of B |
| `ef_derive.py` | Sec. 5.5, App. F | Static reduction in Eddington-Finkelstein coordinates, lambda = 0 |
| `ef_derive_lam.py` | Sec. 5.5, eq. (EFframe), App. F | Static reduction in Eddington-Finkelstein coordinates, general lambda |
| `farfield2.py` | Sec. 5.5 (Fig. 18c) | Beyond the cosmological horizon |
| `figs_v04.py` | Fig. 9 (de Sitter masses); earlier layout of Figs. 18 and 19 | Figures of the CCGG hairy branch (V04 layout) |
| `figs_v08.py` | Figs. 18 and 19 | Figures of the CCGG hairy branch against chi |
| `guess.py` | Sec. 5.5 | Initial guesses for the black-hole search |
| `lamtest.py` | App. F | Is lambda determined at fixed alpha? |
| `lsqres.py` | App. F | Consistency of all nine equations |
| `newton_core.py` | App. F | Newton/Broyden corrector |
| `nullcount.py` | Sec. 5.4 (items 2, 3) | Local dimension of static solutions near B (gradient ansatz) |
| `nullcount2.py` | Sec. 5.4 (two-parameter family) | Local dimension near B, vector torsion |
| `nullcount3.py` | Sec. 5.4 (eleven-parameter family) | Local dimension near B, full parity-even sector |
| `polish.py` | Sec. 5.5, App. F | Re-convergence of branch points |
| `polish2.py` | App. F | Re-convergence from shifted lambda |
| `prof_acc.py` | Sec. 5.5 (Fig. 19) | Accurate profiles of hairy black holes |
| `robust.py` | App. F | Robustness of a branch point |
| `sds_test.py` | Sec. 5.4 (item 1) | Can the metric be Schwarzschild-de Sitter with vector torsion? |
| `sds_test2.py` | Sec. 5.4 (item 1) | Polynomial conditions r_s beta = 0, r_s = 0 |
| `sector6.py` | Sec. 5.4 (item 3) | Parity-even sector {F, G, w1, w2, w3, w5} |
| `testpart.py` | Sec. 5.5, Table 8 and Fig. 21 | Test-particle observables |
| `vec_eqs.py` | Sec. 5.4 (item 2) | Vector-torsion equations of the static sector |

### `bhm/` - Black holes of the modified theory, Wald entropy, Rezzolla-Zhidenko (Secs. 7.5, 8)

| Script | Paper | What it does |
|---|---|---|
| `asym_eigs.py` | Sec. 7.5 (m = 0.577, 0.500, 0.408) | Yukawa modes at large r |
| `bhL.py` | Sec. 7.5 | Core module (copy of bh/bhL.py for the modified theory) |
| `branch.py` | Sec. 7.5 | SdS reference (modified theory) |
| `check_mod.py` | Sec. 7.5 | Exact solutions of the modified theory |
| `contL.py` | Sec. 7.5 | Two-sided shooting (modified theory) |
| `ef_check.py` | Sec. 7.5 | Exact solutions, modified theory |
| `ef_derive_mod.py` | Sec. 7.5, App. F | Static EF reduction for the modified theory |
| `ent_derive.py` | Sec. 7.5, eq. (Wald) | Wald entropy density |
| `fig_mod.py` | Fig. 28 (earlier layout) | Figure of the modified-theory branch (V06 layout) |
| `fig_mod7.py` | Fig. 28 | Figure of the modified-theory branch against chi |
| `firstlaw0.py` | Sec. 7.5 | First law along the branch |
| `guess.py` | Sec. 7.5 | Initial guesses, modified theory |
| `lin0.py` | Sec. 7.5 (r_b = 0.804) | Static zero modes of Schwarzschild at lambda = 0 |
| `lin0_bisect.py` | Sec. 7.5 | Roots of the zero-mode determinant |
| `lin0_mode.py` | Sec. 7.5 | Profiles of the zero modes |
| `nl_redo.py` | Sec. 7.5, Fig. 28 | Extended hairy branch with corrected asymptotics |
| `nonlin0.py` | Sec. 7.5 | Nonlinear asymptotically flat hairy branch |
| `obs0.py` | Sec. 7.5 | Observables of the hairy branch (V06) |
| `obs1.py` | Sec. 7.5 (Figs. 28 b and 29 b-d, Wald entropy and first law) | Observables, Wald entropy and first law |
| `rz_fit.py` | Sec. 8, Table 10 | Global least-squares RZ coefficients |
| `rz_map.py` | Sec. 8, Fig. 31 | Rezzolla-Zhidenko coefficients and shadow |
| `svd_mod.py` | Sec. 7.5 | Stable de Sitter window of the modified theory: SdS matching operator |
| `svd_mod_rh.py` | Sec. 7.5 | Same in r_h |
| `thermo1.py` | Sec. 7.5 | Entropy at equal mass |
| `entropy_error_check.py` (V12) | Sec. 7.5 (Wald entropy and first law), App. F | Error estimate of the entropy at equal mass and of the first-law test (V12-R-S5): four far-field fits x three interpolations, sign stable in all twelve variants; drops points whose outer integration is not reproducible to 1e-5. Output `entropy_error_check.out` |

### `tdep/` - Radial perturbations of static black holes (Secs. 5.5, 7.5, 7.6, App. F)

| Script | Paper | What it does |
|---|---|---|
| `fam2_more.py` | Sec. 7.5 (Omega ~ 0.75 kappa) | Family 2 for small and large r_h |
| `hairy_det.py` | Sec. 7.5 | Radial modes of the hairy black holes (determinant) |
| `hairy_modes.py` | Sec. 7.5 | Backgrounds for hairy black holes |
| `modes_conv.py` | Sec. 7.5, Fig. 29 | Converged radial-mode scans |
| `sixth.py` | Sec. 7.5 (M_* = 4.11 M_b) | Second static zero mode r_* = 3.306 |
| `tdep_check.py` | App. F | Background residuals and the Omega = 0 limit |
| `tdep_count2.py` | App. F | Counts of regular solutions |
| `tdep_cx.py` | App. F | Smooth determinant (complex Omega) |
| `tdep_derive.py` | Sec. 5.5, Sec. 7.5, App. F | Linearised time-dependent spherically symmetric equations |
| `tdep_det.py` | Sec. 7.5 | Radial modes of Schwarzschild in the modified theory: det(Omega); environment TDEP_EQ selects tdep_<TDEP_EQ>.pkl (default mod) |
| `schw_general.py` (V11) | Sec. 7.6 | Real growth rates of Schwarzschild for any tdep_<NAME>.pkl (general torsion term); environment SG_GRID for refinements |
| `schw_cplx_general.py` (V11) | Sec. 7.6 | Complex growth rates of Schwarzschild: residual map in Omega/kappa_h, Muller refinement |
| `schw_asym.py` (V11) | Secs. 7.5, 7.6, App. F | Radial modes of Schwarzschild with the exact condition at infinity: adjoint solutions from an asymptotic (Riccati) series, inward QR span tracking; real and complex Omega (V11-T9) |
| `hunt_after_maps.sh` (V11) | Secs. 7.5, 7.6 | Starts the root hunts of schw_asym.py for each finished residual map, at most 15 processes |
| `tdep_gauge2.py` | App. F | The gauge mode |
| `tdep_num.py` | App. F | Numerics for radial perturbations |
| `tiny_f1.py` | Sec. 7.5 | Slow modes near r_b |
| `tdep_derive.mpl` (Maple, V11) | Sec. 5.5, App. F | Linearised radial equations with symbolic g1, g3 (output `tdep_derive_maple.txt`) |
| `tdep_from_maple.py` (V11) | Sec. 5.5 | Pickle of the radial equations for given g1, g3; `--check` against the V10 pickles |
| `schw_radcut.py` (V11) | Secs. 7.5, 7.6 | Complex rates of Schwarzschild with the condition at a finite radius r_h + D; shows that the oscillating candidates move with D (box modes) |
| `schw_cplx_track.py` (V11) | Secs. 7.5, 7.6 | Tracking of complex candidates; complex scaling (SC_THETA) attempt, superseded by schw_asym.py |

### `sds/` - Radial modes of Schwarzschild-de Sitter in CCGG (Sec. 5.5)

| Script | Paper | What it does |
|---|---|---|
| `ccgg_fill.py` | Sec. 5.5 | Refinement of selected modes |
| `ccgg_robust.py` | App. F | Robustness of the CCGG modes |
| `ccgg_robust2.py` | App. F | Robustness at r_h = 0.8 |
| `ccgg_scan.py` | Sec. 5.5 | CCGG mode scan at one horizon radius |
| `ccgg_scan2.py` | Sec. 5.5 (13 black holes, all unstable; g3 = 3) | CCGG mode scans for (r_h, lambda) pairs |
| `fine_g3.py` | Sec. 5.5 (second coupling), App. F | Fine scan in Omega/kappa_h |
| `refine_g3.py` | App. F | Refinement of the fine-scan minima |
| `sds_modes.py` | Sec. 5.5 (radial stability), App. F | Radial modes of Schwarzschild-de Sitter |
| `sds_test1.py` | App. F | Exponents at the cosmological horizon |
| `sds_test2.py` | App. F | Modified theory at lambda = 0.002 reproduces the flat families |
| `small_bh.py` | Sec. 5.5 (Omega/kappa_h -> 0.926, 1.930) | Small-black-hole limit of the fast CCGG modes |
| `g3_scan.py` (V11) | Sec. 5.5 (small black holes against g3) | Growing radial modes of small Schwarzschild-de Sitter holes for a given g3 |
| `g3_refine.py` (V11) | Sec. 5.5, Fig. g3scan | Fine check of a candidate mode (dense grid and Brent) |
| `sds_modes_c.py` (V11) | Sec. 5.5, App. F | Radial modes with complex Omega (complex SVD of the null spaces) |
| `mode_track.py` (V11) | Sec. 5.5 | Continuation of a mode in g3 in the complex Omega plane |
| `cplx_scan.py` (V11) | Sec. 5.5 | Grid search for complex modes at one g3, independent check of the tracks |
| `a1_jobs.sh` (V11) | Sec. 5.5 | Starts or resumes the A1 runs (tracks and scans of the complex pair near g3 = 2.93) |
| `smallhole_limit.mpl` (V11, Maple) | Sec. 5.5 (small-hole limit) | Limit r_h/L -> 0 of the radial equations: flat directions of the R^2 term, the regular 7th-order limit system (g3 only), its singular points; writes `smallhole_limit_matrices.txt` |
| `smallhole_modes.py` (V11) | Sec. 5.5, Fig. g3scan | Modes of the limit system: residual scans, analytic matching determinant and secant roots, tracks in g3, complex maps (`sh_track_*.pkl`, `sh_cmap_*.pkl`) |
| `smallhole_limit_tele.mpl` (V11, Maple) | Sec. 7.6 | Small-hole limit for CCGG plus the teleparallel term (symbolic g3, Ups); writes `smallhole_limit_tele_matrices.txt`, read by smallhole_modes.py with SH_MAT, SH_UPS (command utrack: continuation in Ups) |
| `smallhole_static.mpl` (V11, Maple) | Sec. 5.5 (zero crossings) | Static limit (Omega = 0): rank-2 split, regular 8th-order system, exponents at horizon and infinity, exact solutions (dM, time rescaling, rational zero modes at g3 = 4/((n+2)^2-2)); writes `smallhole_static_matrices.txt` |
| `../_tools/figstyle.py` (V11) | all figures | One matplotlib style for all figures, applied by every figure script |
| `../tdep/tdep_derive_general.mpl` (V11, Maple) | Sec. 7, P4 | Radial equations for the general torsion term c1 S.S + c2 S.S' + c3 v.v; checked against CCGG, the modified theory and the teleparallel GR point (`tdep_from_maple_general.py --check`) |
| `../tdep/nonlin_radial_derive.mpl` (V11, Maple) | not in V11 (V11-T11, preliminary) | Nonlinear time-dependent radial equations (ingoing null gauge) for the general torsion term, with their principal structure |
| `../tdep/nonlin_core.py`, `../tdep/nonlin_evolve.py` (V11) | not in V11 (V11-T11, preliminary) | Nonlinear radial evolution of a perturbed small SdS black hole: Chebyshev collocation, BDF2 in v, least squares on all nine equations; diagnostics (apparent horizon, Misner-Sharp mass). Linear phase validated; nonlinear phase not yet converged (notes/T11_nonlinear.md) |
| `../mod/torsion_hamiltonian.mpl` (V11, Maple) | Secs. 2.1, 7 (V11-T10) | De Donder-Weyl Hamiltonian of the general torsion term by inverse Legendre transformation; regularity g_t g_v g_a != 0; weights of the irreducible parts |
| `smallhole_tower.mpl` (V11, Maple) | Sec. 5.5 (eqs. betahyp, g3tower, betatower), App. F | Proof of the exact static zero modes for every n: boost subspace of the static limit system, hypergeometric equation, termination at g3 = 4/((n+2)^2-2), Jacobi polynomials, modes n <= 6 checked |
| `smallhole_limit_lam.mpl` (V11, Maple) | App. F (small-hole limit, g1 lambda) | Time-dependent small-hole limit with g1 lambda kept: the limit matrix depends on it (25 entries), the rates do not (8 digits at g1 lambda = 1, 2.6, 4, with smallhole_modes.py and SH_MAT=smallhole_limit_lam*_matrices.txt) |
| `smallhole_static_lam.mpl` (V11, Maple) | App. F, V11-T5 | Static small-hole limit with g1 lambda kept: regular limit persists, Ls depends on g1 lambda, the boost subspace closes with the unchanged hypergeometric equation (eq. betahyp) |
| `smallhole_static.py` (V11) | Sec. 5.5, App. F | Zero modes from the static system (zeros of the coefficient c_a, two-dimensional events), check of the boundary condition at infinity, tracks of the Omega-system to x = 0 with outgoing solutions started at r = 200/x (`smallhole_static_*.log`) |

### `interior/` - Black-hole interiors (Sec. 7.5)

| Script | Paper | What it does |
|---|---|---|
| `interior.py` | Sec. 7.5 (no regular core) | Interiors of the black holes |
| `interior_seg.py` | Sec. 7.5 | Interior segments |

### `figures/` - Figures of Secs. 3 and 4

| Script | Paper | What it does |
|---|---|---|
| `figs.py` | Figs. 8 (bifurcation diagram of CCGG), 10 (stability chart), 27 (modified theory) | Figures of the homogeneous vacua |
| `figs2.py` | Figs. 6 (masses), 7 (nonlinear evolution), 26 (stable window) | Figures of masses, evolution and window |

### `figures7/` - Figures of the radial stability (Secs. 5.5, 7.5)

| Script | Paper | What it does |
|---|---|---|
| `fig_ccggstab.py` | Fig. 22 | Radial stability of CCGG black holes |
| `fig_modstab.py` | Fig. 29 | Radial stability of the modified-theory black holes |
| `modes_mod_data.py` | Fig. 29 | Data of the modified-theory radial modes |

### `figures8/` - Rezzolla-Zhidenko figure (Sec. 8)

| Script | Paper | What it does |
|---|---|---|
| `fig_rz.py` | Fig. 31 | Rezzolla-Zhidenko figure |

### `figures9/` - Ghost figure (Sec. 4.4)

| Script | Paper | What it does |
|---|---|---|
| `fig_ghost.py` | Fig. 14 | Figure of the nonlinear ghost test |

### `figures11/` - Figures added in V11

| Script | Paper | What it does |
|---|---|---|
| `fig_g3scan.py` | Fig. g3scan (Sec. 5.5) | Growing radial modes of small holes against g3 |
| `fig_bhB.py` | Fig. bhB (Sec. 5.5) | Black holes inside vacuum B at g3 = 10: branch lambda(chi r_h), growing mode, near-zone hair |
| `fig_hairy_picture.py` | Fig. aura (Sec. 7.5) | Hairy black holes of the modified theory in an equatorial cut: torsion aura (boost contortion), horizon, photon sphere vs Schwarzschild (`paper/fig_aura.pdf`) |
| `fig_chart_all.py` | Fig. chartall (Sec. 4.3) | Stable homogeneous states for all signs of the couplings |
| `fig_planewaves.py` | Fig. planewaves (Sec. 4.5) | Amplitudes of all plane-wave modes on torsion-free de Sitter, exact time dependence |

### `figures10/` - Explanatory figures added in V10

| Script | Paper | What it does |
|---|---|---|
| `fig_ghost_toy.py` | Fig. 12 (Sec. 4.4) | Toy model of a ghost: runaway without expansion, decay with expansion |
| `fig_rz_profile.py` | Fig. 32 (Sec. 8.3) | Hair of the strongest black hole in Rezzolla-Zhidenko form (run from code/bhm) |

## Example runs

```
cd code/ghost && python3 spec.py                     # linear spectrum of vacuum B, about 1 minute
cd code/ghost && python3 ghost_runs.py 0 ghost 1 60 0.1,1,3   # B with the ghost excited
cd code/review && python3 ghost_ds.py B              # energy signs on vacuum B
cd code/bhm && python3 rz_map.py && python3 rz_fit.py # Rezzolla-Zhidenko coefficients
cd code/sds && python3 ccgg_scan2.py ccgg 0.3:0.40   # the two fast modes of CCGG, about 10 minutes
```

`bh/README.md` is the running log of the black-hole computations, including dead ends.

