# === CCGG semiclassical vacua, draft V12 ===
# sds/g3_refine.py
# Fine check of a candidate radial mode of a small Schwarzschild-de Sitter hole at given g3
# Paper:  Sec. 5.5 (small black holes against g3); support for g3_scan.py
# Task:   programme step 3 (g3 scan), check of under-resolved dips
# Method: Same setup as g3_scan.py (lambda in the middle of the stable de Sitter window, g1 = 7/3, equations from
#         the Maple derivation). The matching residual is evaluated on a dense grid in x = Omega/kappa_h between
#         X0 and X1, the best point is refined by Brent's method on log(residual), and the depth is reported as the
#         ratio to the median of the coarse scan stored in g3_grid_<g3>_<rh>.pkl.
# Run:    python3 g3_refine.py G3 RH X0 X1 [N [LAMBDA]]   (from code/sds/; default lambda mid-window)
import sys, time, pickle
import numpy as np
from scipy.optimize import minimize_scalar
sys.path.insert(0, '.')
from sds_modes import match, horizons
G1 = 7/3
g3, rh, x0, x1 = map(float, sys.argv[1:5]); N = int(sys.argv[5]) if len(sys.argv) > 5 else 41
LAM = float(sys.argv[6]) if len(sys.argv) > 6 else None
name = 'g3s_%.4f' % g3
lam_c = 3*(4 + g3)/(16*G1); lam_ax = 3*(1 + g3)/(4*G1); lam_1a = 3*(2 - g3)*(1 + g3)/(8*G1)
lam = 0.5*(max(lam_c, lam_1a) + lam_ax) if LAM is None else LAM
rc, kh, kc = horizons(rh, lam)
def f(x):
    Om = x*kh
    if abs(Om/kc - round(Om/kc)) < 2e-3: Om *= 1.003
    try: return match(name, rh, lam, Om, Om/kc - 2)
    except Exception: return np.nan

try:
    med = float(np.nanmedian(pickle.load(open('g3_grid_%.4f_%.3f.pkl' % (g3, rh), 'rb'))['vs'])) if LAM is None else None
except FileNotFoundError:
    med = None
if med is None:          # no coarse scan for this (g3, lambda): median of a reference grid away from the window
    med = float(np.nanmedian([f(x) for x in np.linspace(0.3, 2.9, 14)]))

t0 = time.time()
xs = np.linspace(x0, x1, N); vs = np.array([f(x) for x in xs]); j = int(np.nanargmin(vs))
a, b = xs[max(j - 1, 0)], xs[min(j + 1, N - 1)]
res = minimize_scalar(lambda x: np.log(f(x)), bounds=(a, b), method='bounded', options={'xatol': 1e-7})
best = min(np.exp(res.fun), vs[j]); xb = res.x if np.exp(res.fun) <= vs[j] else xs[j]
print('g3=%.4f rh=%.3f lam=%.3f [%.4f, %.4f] N=%d: grid min at x=%.4f ratio %.1e; refined x=%.5f ratio %.1e -> %s  (%.0f s)' %
      (g3, rh, lam, x0, x1, N, xs[j], vs[j]/med, xb, best/med, 'MODE' if best/med < 1e-3 else 'no mode', time.time() - t0), flush=True)
