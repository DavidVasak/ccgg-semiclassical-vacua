# Reproducing four benchmark results

This file describes how to reproduce four numerical results that carry the main claims of the paper
"Semiclassical vacua of Covariant Canonical Gauge Gravity" (draft V12). Each is computed from the scripts alone. A
benchmark starts from Maple scripts that derive the equations, passes through intermediate files and ends with a
Python script that prints the number. The table gives what to expect.

| # | Result | Claim in the paper | Expected output | Run time |
|---|---|---|---|---|
| 1 | Plane-wave gain G | No plane-wave perturbation grows by more than a factor three (Sec. 4.5, Table planewavesvd) | G = 2.904 | 70 s |
| 2 | Real small-hole mode | Small black holes are radially unstable (Sec. 5.5) | Omega/kappa_h = 1.93031894 | 5 s |
| 3 | Complex small-hole mode | The same above g3 = 2.93 Mp^2, as a growing oscillation (Sec. 5.5) | Omega/kappa_h = 0.73418863 + 0.33317197 i | 5 s |
| 4 | Static zero mode r_* | Schwarzschild has growing radial modes below M_* = 41.5 sqrt(g1) Mp (Sec. 7.5) | r_* = 3.3057, M_* = 4 pi r_* = 41.54 | 5 s |

Units: M_p = 1 (reduced Planck mass), signature (+,-,-,-). The couplings are those of the paper: CCGG with g1 = 7/3,
g3 = 5/7 (sample couplings), and the modified theory at its example point g1 = 1, alpha_1 = 3/2, alpha_2 = 0,
alpha_3 = -2.

## Requirements

- Linux with bash and git.
- Python 3.13 with the exact package versions of `requirements.txt`. `bash setup.sh` creates the environment `.venv`.
- Maple 2026.2 (the derivations of the equations). Set `MAPLE=/path/to/maple` if it is not at `/opt/maple2026/bin/maple`.

## One command

```
bash tools/reproduce.sh [REV]
```

run from the project folder. The script exports the code of revision `REV` (default `HEAD`; use the tag of the
draft, e.g. `V12`, to check a release) with `git archive` into a temporary folder. It deletes there every
intermediate file that the four chains produce, runs the chains, compares the numbers with the expected values below
and prints PASS or FAIL for each. The repository itself is not changed. `KEEP=1` keeps the temporary folder with all
logs. Expected end of the output:

```
benchmark                                                      computed                     expected                 result
1 plane-wave gain G, helicity 0 even, dS H = 3/8, x0 = 1000    2.9040                       2.9040 +- 2e-03          PASS
2 real small-hole mode Omega/kappa_h, g3 = 5/7                 1.93031894-0.00000000i       1.93031894+0.00000000i +- 1e-07 PASS
3 complex small-hole mode Omega/kappa_h, g3 = 4                0.73418863+0.33317197i       0.73418863+0.33317197i +- 1e-07 PASS
4 static zero mode r_* (M_* = 4 pi r_*), modified theory       3.3056                       3.3057 +- 5e-04          PASS
M_* = 4 pi r_* = 41.54 sqrt(g1) Mp (paper: 41.5)
```

The scripts can also be run one by one, as below. Each must be started from its own folder, and it writes its output
next to itself. To keep the stored results of a release, run them in a copy, as the driver does.

Maple writes its results as text. Their byte content can differ from the stored files, because Maple does not fix the
order of terms or the basis in which it writes a constraint matrix. The equations are the same (checked for all 50
plane-wave files: the system matrices agree exactly, the constraint surfaces to 1e-14). Compare numbers, not files.

## 1. Plane-wave gain

**Claim.** Plane-wave perturbations of the vierbein and the connection on vacuum B and on torsion-free de Sitter space
stay bounded. Measured with weights that count each component as it enters the energy of a short wave, no initial
perturbation grows by more than a factor three, whatever its initial wavenumber (Sec. 4.5, App. G, Table
planewavesvd). The benchmark is the largest entry of the table.

**Input.** Torsion-free de Sitter space with H = 3/8 (lambda = 3H^2 = 27/64 Mp^2), g1 = 7/3, g3 = 5/7. Parity-even block
of helicity 0 in the longitudinal gauge (tag `hel0long_b1_dS_H0.375`), six free initial data. Physical wavenumber
p = x H, integrated from x0 = 1000 (deep inside the Hubble radius) to x1 = 0.3 (outside it).

**Chain** (in `code/cosmo`):
```
maple -q planewave_hel2.mpl > planewave_hel2.out    # exact Euler-Lagrange equations of each helicity block,
maple -q planewave_hel1.mpl > planewave_hel1.out    #   saved as planewave_hel2_M.m, planewave_hel1_M.m, planewave_hel0.m
maple -q planewave_hel0.mpl > planewave_hel0.out
maple -q planewave_exact.mpl > planewave_exact.out  # constraint reduction (shuffle algorithm); exact rational
                                                    #   systems planewave_exact_<tag>.txt and _A.txt, all blocks
python planewave_svd.py 1000 0.3 phys hel0long_b1_dS_H0.375
```

**Method and settings.** The exact system z' = A(x) z with constraints C(x) z = 0 is integrated for a basis of the
constraint surface (Radau, analytic Jacobian, 160 segments in ln x with projection back onto the constraints). The
basis is orthonormal at x0 in the norm of eq. (pwnorm) of App. G, with c_i = g3 for frame components, g1 for
connection components, and the weight d_i = x for the components with a gradient along the wave vector. G(x) is the
largest singular value of the evolution map in this norm.

**Expected output.**
```
hel0long_b1_dS_H0.375  x0 = 1000  norm phys  d = 6: max G = 2.904 at x = 504 (s = 0.685),
                       max after 1st Hubble time 2.696, final 0.00939
```
Tolerance: +-0.002. The same block gives 2.98, 2.90, 2.90 for x0 = 100, 3000, 1e4 (logs
`code/cosmo/planewave_svd_battery_*.log`): the gain does not grow with the wavenumber. With equal weights for all
components, `python planewave_svd.py 1000 0.3 unit hel0long_b1_dS_H0.375`, the same block gives G = 949.9, and the
gain grows like x0. The norm therefore has to be stated with the number (App. G).

## 2 and 3. Modes of small black holes

**Claim.** In the limit r_h/L -> 0 (L = sqrt(g1)/Mp), which covers all astrophysical black holes if g1 >~ 1e120, the
radial perturbations of Schwarzschild-de Sitter black holes obey a regular limit system that depends only on
x = Omega/kappa_h and g3. It has a growing mode for every g3 computed, 0.2 <= g3/Mp^2 <= 1e3: a real one (branch U)
below g3 = 2.93 Mp^2 and a complex pair (branch C1) above (Sec. 5.5, App. F).

**Input.** Benchmark 2: g3 = 5/7, start value x = 1.9. Benchmark 3: g3 = 4, start value x = 0.73 + 0.33 i.

**Chain** (in `code/sds`):
```
maple -q smallhole_limit.mpl > smallhole_limit.out  # limit system of order 7, smallhole_limit_matrices.txt (3 s)
python smallhole_modes.py root 5/7 1.9 0
python smallhole_modes.py root 4 0.73 0.33
```

**Method and settings.** Four solutions regular at the horizon (Frobenius series computed by FFT on a circle around
r = 1, 40 terms, 128 points on a circle that keeps away from the apparent singular point) and three outgoing solutions integrated inward from far away are matched at r = 3 + 0.6 i on a path
in the complex r plane, which avoids an apparent singular point of the limit system. A mode is a zero of the
determinant of the 7 x 7 matching matrix, found by the secant method.

**Expected output.**
```
g3=0.71429  x = 1.93031894 -0.00000000i  converged True (4 its)  depth 1.4e-12
g3=4.00000  x = 0.73418863 +0.33317197i  converged True (4 its)  depth 2.9e-12
```
Tolerance: 1e-7. Tests: matching radius 3, 4, 5 and path at Im r = 0.4, 0.6, 0.8 leave all eight digits unchanged.
Keeping g1 lambda = 0 ... 4 in the limit (`smallhole_limit_lam.mpl`) gives the same digits. At finite size,
`mode_track.py` (g1 = 7/3, lambda in the middle of the de Sitter window) gives 1.929 for benchmark 2 at r_h = 0.08,
and 0.73419 + 0.33026 i and 0.73418 + 0.33245 i for benchmark 3 at r_h = 0.08 and 0.04, converging to the limit
values.

## 4. Static zero mode behind M_*

**Claim.** In the modified theory (example point g1 = 1, alpha = (3/2, 0, -2)) asymptotically flat Schwarzschild has a
growing radial mode below the mass M_* = 4 pi Mp^2 r_* = 41.5 sqrt(g1) Mp = 4.11 M_b, and none was found above
(Sec. 7.5). At r_* the real growing mode passes through zero: a static perturbation that is regular at the horizon
and decays at infinity exists there.

**Chain** (in `code/tdep`):
```
maple -q tdep_derive_general.mpl > tdep_derive_general.out   # linearised radial equations for symbolic g1, c1, c2, c3
python tdep_from_maple_general.py modR 1 3/2 0 -2            # numbers inserted, tdep_modR.pkl
TDEP_EQ=modR python sixth.py
```

**Method and settings.** For each horizon radius r_h the static perturbations regular at the horizon (power series
with N + 1 = 21 and 29 terms, fitted on a circle of radius 0.4 r_h with 4(N + 1) points) are matched to those that decay at infinity. A static zero mode
exists where the sixth singular value of the matching matrix vanishes. It vanishes linearly, so r_* is found by
intersecting the two straight flanks on either side of the minimum.

**Expected output** (N = 28; N = 20 gives the same zero):
```
r_h=3.28  6th sv 8.71e-07
r_h=3.30  6th sv 1.95e-07
r_h=3.32  6th sv 4.77e-07
r_h=3.34  6th sv 1.14e-06
```
Intersection of the flanks: r_* = 3.3057 (both N), M_* = 4 pi r_* = 41.54. Tolerance: 5e-4 in r_*. The paper's value
was first obtained with the independent SymPy derivation of the same equations (`tdep_mod.pkl`, V10); this chain
uses the Maple derivation.

## Where the other results come from

`code/README.md` lists every script, the place in the paper it serves, its method and how to run it. Each script
names the same in its header.
