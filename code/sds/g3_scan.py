# === CCGG semiclassical vacua, draft V12 ===
# sds/g3_scan.py
# Radial stability of small Schwarzschild-de Sitter black holes as a function of the torsion coupling g3
# Paper:  Sec. 5.5 (small black holes, second coupling) and the discussion of the observed cosmological constant
#         (with g1 Lambda_obs = O(1) every astrophysical black hole is small, r_h << sqrt(g1)/Mp)
# Task:   programme step 3 (notes/STATUS.md): which g3 make small black holes radially stable?
# Method: For each g3 the linearised radial equations are generated from the Maple derivation
#         (../tdep/tdep_derive.mpl -> tdep_derive_maple.txt -> ../tdep/tdep_from_maple.py), at g1 = 7/3. The
#         background is Schwarzschild-de Sitter with lambda in the middle of the window in which torsion-free de
#         Sitter space is stable against all homogeneous perturbations, (max(lambda_c, lambda_1a), lambda_ax)
#         (code/cosmo/ds_aniso_masses.mpl). A mode exp(Omega v) with real Omega > 0 is a zero of the smallest
#         singular value of the matching matrix of sds_modes.match (regular at r_h, outgoing at r_c). We scan
#         x = Omega/kappa_h on a grid, refine the deepest local minima (at most 8, below 0.3 times the median; the
#         residual away from modes is noisy) on a dense local grid and then by Brent's method, and call it a growing mode if
#         the refined value lies more than three orders of magnitude below the median of the scan (the
#         criterion of draft V10, whose known modes at g3 = 5/7 have dips of four to five orders). Complex
#         Omega is not searched.
# Run:    python3 g3_scan.py G3 RH [NX]   (from code/sds/; one process per g3, OMP_NUM_THREADS=1)
import sys, os, time, pickle
import numpy as np
from scipy.optimize import minimize_scalar
sys.path.insert(0, '.'); sys.path.insert(0, '../tdep')
G1 = 7/3
g3 = float(sys.argv[1]); rh = float(sys.argv[2]); NX = int(sys.argv[3]) if len(sys.argv) > 3 else 150
name = 'g3s_%.4f' % g3

# equations for this g3 (pickle in ../tdep, made once)
if not os.path.exists('../tdep/tdep_%s.pkl' % name):
    cwd = os.getcwd(); os.chdir('../tdep')
    import sympy as sp
    from tdep_from_maple import make
    pickle.dump(make(sp.Rational(7, 3), sp.nsimplify(g3, rational=True, tolerance=1e-12)), open('tdep_%s.pkl' % name, 'wb'))
    os.chdir(cwd)
from sds_modes import match, horizons

# window of torsion-free de Sitter space (Mp = 1)
lam_c = 3*(4 + g3)/(16*G1); lam_ax = 3*(1 + g3)/(4*G1); lam_1a = 3*(2 - g3)*(1 + g3)/(8*G1)
lam_lo = max(lam_c, lam_1a); lam = 0.5*(lam_lo + lam_ax)
rc, kh, kc = horizons(rh, lam)
print('g3=%.4f rh=%.3f: window (%.4f, %.4f), lambda=%.4f, r_c=%.3f, kappa_h=%.3f, kappa_c=%.4f' %
      (g3, rh, lam_lo, lam_ax, lam, rc, kh, kc), flush=True)

def f(x):
    Om = x*kh
    if abs(Om/kc - round(Om/kc)) < 2e-3: Om *= 1.003          # avoid integer exponents at r_c
    try: return match(name, rh, lam, Om, Om/kc - 2)
    except Exception: return np.nan

t0 = time.time()
xs = np.linspace(0.03, 3.0, NX); vs = np.array([f(x) for x in xs])
med = np.nanmedian(vs)
pickle.dump(dict(g3=g3, rh=rh, lam=lam, xs=xs, vs=vs), open('g3_grid_%.4f_%.3f.pkl' % (g3, rh), 'wb'))
mins = [i for i in range(1, NX - 1) if vs[i] < vs[i - 1] and vs[i] < vs[i + 1]]
# the residual away from modes is noisy (many shallow local minima); a mode shows on the grid as a clear dip,
# so only the deepest candidates are refined: at most 8, each below 0.3 times the median
cand = sorted([i for i in mins if vs[i] < 0.3*med], key=lambda i: vs[i])[:8]
print('g3=%.4f rh=%.3f: grid done (%.0f s), median sv %.2e, %d local minima, %d candidates %s' %
      (g3, rh, time.time() - t0, med, len(mins), len(cand), ['%.3f:%.0e' % (xs[i], vs[i]/med) for i in cand]), flush=True)
found = []
for i in sorted(cand):
    # narrow dips: dense local grid first, then Brent around its best point
    loc = np.linspace(xs[i - 1], xs[i + 1], 13); lv = np.array([f(x) for x in loc]); j = int(np.nanargmin(lv))
    a, b = loc[max(j - 1, 0)], loc[min(j + 1, len(loc) - 1)]
    res = minimize_scalar(lambda x: np.log(f(x)), bounds=(a, b), method='bounded', options={'xatol': 1e-6})
    val = min(float(np.exp(res.fun)), float(lv[j])); x0 = float(res.x) if np.exp(res.fun) <= lv[j] else float(loc[j])
    found.append((x0, val, val/med))
modes = [m for m in found if m[2] < 1e-3]
print('g3=%.4f rh=%.3f: refined minima (x, ratio to median) %s' %
      (g3, rh, ['%.3f:%.0e' % (m[0], m[2]) for m in sorted(found, key=lambda m: m[2])]), flush=True)
print('g3=%.4f rh=%.3f: GROWING MODES Omega/kappa_h = %s  (%.0f s)' %
      (g3, rh, ['%.4f' % m[0] for m in modes] if modes else 'none', time.time() - t0), flush=True)
pickle.dump(dict(g3=g3, rh=rh, lam=lam, window=(lam_lo, lam_ax), kh=kh, kc=kc, xs=xs, vs=vs, found=found, modes=modes),
            open('g3_scan_%.4f_%.3f.pkl' % (g3, rh), 'wb'))
