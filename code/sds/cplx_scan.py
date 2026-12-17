# === CCGG semiclassical vacua, draft V12 ===
# sds/cplx_scan.py
# Search for complex radial modes of a small Schwarzschild-de Sitter hole on a grid in the complex Omega plane
# Paper:  Sec. 5.5 (radial stability against g3, complex rates)
# Task:   programme step A1 (complex growth rates; notes/STATUS.md), independent check of mode_track.py
# Method: Same residual as mode_track.py (sds_modes_c.match_c, equations for each g3 from the Maple derivation,
#         g1 = 7/3, lambda in the middle of the stable de Sitter window). log(residual) is evaluated on a grid of
#         x = Omega/kappa_h in [RE0, RE1] x [IM0, IM1]; every grid point lower than its eight neighbours is refined
#         by Nelder-Mead. Depth = residual / median residual at three real points (the background), as in
#         mode_track.py; a depth below 1e-3 counts as a mode. Modes come in complex-conjugate pairs, Im x >= 0 is
#         searched. A mode grows if Re x > 0.
# Run:    python3 cplx_scan.py G3 RE0 RE1 IM0 IM1 DX RH TAG   (from code/sds/; OMP_NUM_THREADS=1)
#         e.g. python3 cplx_scan.py 3.0 0.3 1.1 0.0 0.3 0.01 0.08 g300
#         Output: cplx_scan_<TAG>.pkl (grid and refined minima). Checkpoint cplx_scan_<TAG>.part.pkl after each
#         grid row; the same command resumes an interrupted run.
import sys, os, time, pickle
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0, '.'); sys.path.insert(0, '../tdep')
import sympy as sp
from sds_modes_c import match_c, horizons
G1 = 7/3


def ensure(g3):
    # equations for this g3 from the Maple derivation, as in mode_track.py (written atomically)
    name = 'g3s_%.4f' % g3
    if not os.path.exists('../tdep/tdep_%s.pkl' % name):
        cwd = os.getcwd(); os.chdir('../tdep')
        from tdep_from_maple import make
        tmp = 'tdep_%s.pkl.%d' % (name, os.getpid())
        pickle.dump(make(sp.Rational(7, 3), sp.nsimplify(g3, rational=True, tolerance=1e-12)), open(tmp, 'wb'))
        os.replace(tmp, 'tdep_%s.pkl' % name)
        os.chdir(cwd)
    return name


g3, re0, re1, im0, im1, dx, rh = map(float, sys.argv[1:8]); tag = sys.argv[8]
t0 = time.time()
name = ensure(round(g3, 4))
lam = 0.5*(max(3*(4 + g3)/(16*G1), 3*(2 - g3)*(1 + g3)/(8*G1)) + 3*(1 + g3)/(4*G1))
rc, kh, kc = horizons(rh, lam)


def f(v):
    z = complex(v[0], abs(v[1]))*kh
    try:
        return np.log(match_c(name, rh, lam, z))
    except Exception:
        return 10.0


bg = float(np.median([np.exp(f((xr, 0.0))) for xr in (0.3, 1.1, 2.1)]))
RE = np.arange(re0, re1 + dx/2, dx); IM = np.arange(im0, im1 + dx/2, dx)
# the grid is computed row by row with a checkpoint after each row, so that an interrupted run resumes
part = 'cplx_scan_%s.part.pkl' % tag
rows = []
if os.path.exists(part):
    P = pickle.load(open(part, 'rb'))
    if np.allclose(P['RE'], RE) and np.allclose(P['IM'], IM) and P['g3'] == g3 and P['rh'] == rh:
        rows = P['rows']
        print('%s: resuming at row %d of %d' % (tag, len(rows), len(RE)), flush=True)
for r in RE[len(rows):]:
    rows.append([f((r, i)) for i in IM])
    pickle.dump(dict(g3=g3, rh=rh, RE=RE, IM=IM, rows=rows), open(part + '.tmp', 'wb'))
    os.replace(part + '.tmp', part)
G = np.array(rows)
print('%s g3=%.3f lam=%.4f: grid %d x %d done (%.0f s)' % (tag, g3, lam, len(RE), len(IM), time.time() - t0), flush=True)
found = []
for a in range(len(RE)):
    for b in range(len(IM)):
        nb = [G[a2, b2] for a2 in range(max(a - 1, 0), min(a + 2, len(RE)))
              for b2 in range(max(b - 1, 0), min(b + 2, len(IM))) if (a2, b2) != (a, b)]
        if G[a, b] < min(nb):
            st = (RE[a], IM[b])
            res = minimize(f, st, method='Nelder-Mead',
                           options={'xatol': 1e-7, 'fatol': 1e-4, 'maxiter': 300, 'initial_simplex':
                                    [st, (st[0] + dx/3, st[1]), (st[0], st[1] + dx/3)]})
            x = complex(res.x[0], abs(res.x[1])); depth = float(np.exp(res.fun))/bg
            found.append((x, depth, st))
            print('  start %.3f%+.3fi -> x = %.5f %+.5fi  depth %.1e  %s' %
                  (st[0], st[1], x.real, x.imag, depth, 'MODE' if depth < 1e-3 else '-'), flush=True)
pickle.dump(dict(g3=g3, lam=lam, rh=rh, RE=RE, IM=IM, G=G, bg=bg, found=found), open('cplx_scan_%s.pkl' % tag, 'wb'))
print('%s: modes (depth < 1e-3): %s  (%.0f s)' % (tag, ', '.join('%.4f%+.4fi' % (x.real, x.imag)
      for x, d, s in found if d < 1e-3) or 'none', time.time() - t0), flush=True)
