# CCGG vacua: stability review and status (18 Nov 2026)

Units Mp = 1 in the numerics. Couplings g1, g3 > 0 unless stated. lambda = lambda0 + theta_vac/Mp^2, with lambda0 = 3 g2 = 3 Mp^2/(2 g1).

## New computation

Full homogeneous perturbation spectrum (all components of vierbein and spin connection, spin 0+, 0-, 1, 2) around isotropic de Sitter backgrounds with or without vector torsion (scripts `review/ds_spectrum.py`, `ds_eigs.py`, `ds_scan.py`, `ds_scan2.py`). Gauge fixed by keeping only the symmetric spatial vierbein perturbation. The six zero exponents are the constant linear coordinate transformations.

Check: at H = c = 0 the code reproduces all six Minkowski masses of eq:spectrum (sigma^2 = -36/49, 27/196, 891/980, 99/35, 27/70, 162/245 at g1 = 7/3, g3 = 5/7). On vacuum B it reproduces the isotropic exponents of V05 (-1.38, -1.36, -1.37 +- 0.48 i).

## Results

* Torsionful vacuum B (c < H) is stable against all homogeneous perturbations, including the anisotropic spin-1 and spin-2 sectors, at all 8 tested points with g1, g3 > 0 and lambda < lambda_c.
* Torsionful vacuum A is unstable at every tested point, with 5 growing modes (0+, a spin-1 triplet, 0-).
* Torsion-free de Sitter, H^2 = lambda/3, is stable against all homogeneous perturbations if and only if
  lambda_c < lambda < lambda_ax, with
  lambda_c = 3(4 Mp^2 + g3)/(16 g1)   (below: vector torsion grows, flows to B)
  lambda_ax = 3(Mp^2 + g3)/(4 g1)     (above: axial torsion grows)
  Thresholds derived from the isotropic formulas of V05 and confirmed numerically at 9 points.
* At lambda = lambda_c the torsion of B vanishes and B merges with torsion-free de Sitter (exchange of stability).
* The q = 0 state of [1] (lambda = lambda0, theta_vac = 0) is stable against all homogeneous perturbations for Mp^2 < g3 < 4 Mp^2. For g3 > 4 Mp^2 vacuum B is the stable state at lambda0. For g3 < Mp^2 no stable homogeneous state is known.
* Effective cosmological constant of B: Lambda_eff = 3 H_B^2 = lambda + (4 Mp^2 + g3)(lambda_c - lambda)/g3. The torsion term is positive exactly where B is stable.
* g1, g3 < 0 (one point): both torsionful vacua unstable.

## Status table

| Vacuum | Exists for | Homogeneous stability (all spins) | Status |
|---|---|---|---|
| Flat spacetime | lambda = 0 only | unstable for all g1 g3 != 0 | analytic, re-checked |
| Torsion-free dS, H^2 = lambda/3 | lambda > 0 | stable iff lambda_c < lambda < lambda_ax | analytic thresholds + 9 numerical points |
| q = 0 state of [1] (lambda = lambda0) | theta_vac = 0 | stable iff Mp^2 < g3 < 4 Mp^2 | 6 numerical points |
| Torsionful B | g1 g3 > 0, kappa > 0 | stable for lambda < lambda_c | 8 stable + 2 unstable points |
| Torsionful A | g1 g3 > 0, kappa > 0 | always unstable (5 modes) | 11 points |
| Axial vacuum | fine-tuned lambda | not computed | existence only |
| Einstein static universe | lambda = lambda0/2 | not computed | existence only |
| Schwarzschild-(A)dS, Kerr-dS | all couplings, K = lambda/3 | asymptotics as torsion-free dS | horizon region open |
| Static dS family with vector torsion | kappa > 0, b0 free | two members are A and B, rest not computed | series to 8th order |
| Static regular cores (CCGG) | none in torsion-free, axial, vector sectors | - | tensor sector open |
| Modified theory, flat | lambda = 0 | tachyon-free window, ghosts in 0+, 1a, 2b | analytic |
| Modified theory, static even sector | - | no asymptotically flat soliton | numerical scan |

Open for every row: inhomogeneous (k != 0) perturbations, ghost content and nonlinear stability.

## Modified theory (c3 v^2 added), g1 = 1, g3 = 3, c3 = -2 (Z = g3 + 3 c3 = -3, W = g3 = 3), Mp = 1
lambda_c = 3(4 Mp^2 + Z)/(16 g1) = 0.1875, lambda_kappa = 3(4 Mp^2 + Z)^2/(64 g1) = 0.047, lambda_ax = 3(Mp^2 + W)/(4 g1) = 3, lambda0 = 1.5
* flat (lambda = 0): stable against all homogeneous perturbations
* torsion-free dS: stable at lambda = 0.1, 0.15; unstable at 0.25 (1 mode), 0.5 (4), 2 (4), 4 (5)
* torsionful B branch (c > 0): unstable at 0.1, 0.15 (c > H, 1 mode); stable at 0.25, 0.5, 2, 4
* A branch: always unstable (4 or 5 modes)
=> exchange of stability at lambda_c with reversed order: torsion-free stable below lambda_c, B above.
   At lambda0 (theta_vac = 0) the stable state of the modified theory is B.
   Lambda_T = 3H_B^2 - lambda = (4 Mp^2 + Z)(lambda_c - lambda)/Z > 0 wherever B is stable.

## Content of the massive modes of flat spacetime (CCGG, sample couplings; eigenvectors of the k = 0 system)
0-: axial torsion only. 0+: vector torsion and spatial volume (trace of h). 1a, 1b: torsion only.
2a: tensor torsion only, metric unchanged. 2b: tensor torsion and traceless shear of the spatial metric.
Irreducible torsion content (fractions of |S|): 0-: axial 1. 0+: vector 1 (+ volume). 1a: axial 0.35, tensor 0.65.
1b: vector 0.28, tensor 0.72. 2a: tensor 1. 2b: tensor 1 (+ shear).

## Effective squared masses m^2 = sigma_+ sigma_- in vacuum B (sample couplings), each pair sums to -3H
0+: -1.3810, -1.3578 -> 1.875 | 0-: -1.3694 +- 0.4790 i -> 2.105 | spin 1: -1.3694 +- 0.2140 i -> 1.921 ; -1.8258, -0.9129 -> 1.667 (= 2H^2)
spin 2: -1.7428, -0.9959 -> 1.736 ; -1.9577, -0.7811 -> 1.529. Vacuum A: 0+ (+1.3578, m^2 = -5.56), 0- (+1.3154, -5.33), spin 1 (+1.3494, -5.52); other sectors as in B.
Analytic: torsion-free dS: sigma^2 + 3H sigma + m_v^2 = 0, m_v^2 = Mp^2 (16 g1 H^2 - 4 Mp^2 - g3)/(g1 g3); axial m_ax^2 = (Mp^2+g3)/g1 - 4H^2.
Vacuum A: sigma_2 = -(H + 2 Hw_A) = 2 sqrt(H^2/4 + (4Mp^2+g3)/(8 g1)) > 0 always.
