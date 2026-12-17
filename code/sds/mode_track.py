# === CCGG semiclassical vacua, draft V12 ===
# sds/mode_track.py
# Continuation of a radial mode of a small Schwarzschild-de Sitter hole in g3, in the complex Omega plane
# Paper:  Sec. 5.5 (radial stability against g3, complex rates)
# Task:   programme step A1 (complex growth rates; notes/STATUS.md)
# Method: Start from a known mode x = Omega/kappa_h at g3 = G0 (from g3_scan.py / g3_refine.py). Step g3; at each
#         step minimise log(residual) of sds_modes_c.match_c over (Re x, Im x) by Nelder-Mead, starting from the
#         previous position (with a small imaginary offset so that the mode can leave the real axis after a
#         collision of two real modes). Modes come in complex-conjugate pairs; Im x >= 0 is used. The depth is
#         the residual divided by the median residual at six real points of the same g3 (the background). A
#         depth below 1e-3 counts as a mode, as in g3_scan.py. lambda lies in the middle of the stable de Sitter
#         window, g1 = 7/3; equations for each g3 from the Maple derivation (../tdep/tdep_from_maple.py).
#         A mode grows if Re x > 0.
# Run:    python3 mode_track.py G0 G1 STEP XRE XIM RH TAG   (from code/sds/; OMP_NUM_THREADS=1)
#         Every step is stored in track_<TAG>.pkl; if that file exists, the same command resumes after its last step.
import sys, os, time, pickle
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0, '.'); sys.path.insert(0, '../tdep')
import sympy as sp
from sds_modes_c import match_c, horizons
G1 = 7/3
g0, gend, step, xre, xim, rh = map(float, sys.argv[1:7]); tag = sys.argv[7]


def ensure(g3):
    name = 'g3s_%.4f' % g3
    if not os.path.exists('../tdep/tdep_%s.pkl' % name):
        cwd = os.getcwd(); os.chdir('../tdep')
        from tdep_from_maple import make
        # write to a private temporary file and rename, so that parallel tracks never read a half-written pickle
        tmp = 'tdep_%s.pkl.%d' % (name, os.getpid())
        pickle.dump(make(sp.Rational(7, 3), sp.nsimplify(g3, rational=True, tolerance=1e-12)), open(tmp, 'wb'))
        os.replace(tmp, 'tdep_%s.pkl' % name)
        os.chdir(cwd)
    return name


out = []; x = complex(xre, xim); xprev = None
g3 = g0
if os.path.exists('track_%s.pkl' % tag):
    # resume after an interruption: continue after the last stored step with the same extrapolation
    out = pickle.load(open('track_%s.pkl' % tag, 'rb'))
    x = out[-1][1]; xprev = out[-2][1] if len(out) > 1 else None
    g3 = round(out[-1][0] + step, 6)
    print('%s: resuming after g3 = %.3f (x = %.5f %+.5fi), %d steps stored' % (tag, out[-1][0], x.real, x.imag,
          len(out)), flush=True)
while (step > 0 and g3 <= gend + 1e-9) or (step < 0 and g3 >= gend - 1e-9):
    t0 = time.time(); name = ensure(round(g3, 4))
    lam = 0.5*(max(3*(4 + g3)/(16*G1), 3*(2 - g3)*(1 + g3)/(8*G1)) + 3*(1 + g3)/(4*G1))
    rc, kh, kc = horizons(rh, lam)
    def f(v):
        z = complex(v[0], abs(v[1]))*kh
        try: return np.log(match_c(name, rh, lam, z))
        except Exception: return 10.0
    bg = float(np.median([np.exp(f((xr, 0.0))) for xr in (0.3, 1.1, 2.1)]))
    # prediction by linear extrapolation, then a small grid around it (the dips are ~0.01 wide)
    pred = x if xprev is None else x + (x - xprev)
    best = None
    for dr in np.linspace(-0.03, 0.03, 7):
        for di in np.linspace(-0.03, 0.03, 7):
            v = (pred.real + dr, max(pred.imag + di, 0.0)); fv = f(v)
            if best is None or fv < best[1]: best = (v, fv)
    st = best[0]
    res = minimize(f, st, method='Nelder-Mead',
                   options={'xatol': 1e-7, 'fatol': 1e-4, 'maxiter': 200, 'initial_simplex':
                            [st, (st[0] + 0.004, st[1]), (st[0], st[1] + 0.004)]})
    xprev = x; x = complex(res.x[0], abs(res.x[1])); depth = float(np.exp(res.fun))/bg
    out.append((g3, x, depth))
    print('%s g3=%.3f lam=%.4f: x = %.5f %+.5fi  depth %.1e  %s  (%.0f s)' %
          (tag, g3, lam, x.real, x.imag, depth, 'MODE' if depth < 1e-3 else 'lost?', time.time() - t0), flush=True)
    pickle.dump(out, open('track_%s.pkl' % tag, 'wb'))
    g3 = round(g3 + step, 6)
