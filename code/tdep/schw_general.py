# === CCGG semiclassical vacua, draft V12 ===
# tdep/schw_general.py
# Radial modes of asymptotically flat Schwarzschild black holes for the general torsion term
# Paper:  Sec. 7.6 (CCGG plus the teleparallel term); basis of the focused paper P4
# Task:   V11-T4 follow-up (notes/V11_tasks.md), P4 (notes/publication_plan.md)
# Method: The linearised radial equations of tdep_<NAME>.pkl (tdep_from_maple_general.py, general c1, c2, c3) are
#         solved around Schwarzschild (lambda = 0) for perturbations exp(Omega v) with real Omega > 0, as in
#         modes_conv.py: three regular solutions at the horizon (pivot circle 0.1 r_h, N = 24), integrated to
#         R = r_h + L, projected on the three growing directions of the frozen system at R. A mode is a sign change
#         of the determinant with |det| at the refined point < 1e-2 of its neighbours (a pole has a large one).
#         L is an argument because the Yukawa lengths 1/m of the flat spectrum (eq. spectrummod) differ between
#         couplings; L should exceed about 5/m_min.
# Run:    python3 schw_general.py NAME L RH1,RH2,... [TAG]   (from code/tdep/; e.g. NAME = exgen, ctele3, ctele57;
#         TAG separates the result files of parallel runs, schw_general_<NAME>_L<L>[_TAG].pkl)
import sys, os, pickle, time
import numpy as np
NAME = sys.argv[1]; L = float(sys.argv[2]); RHS = [float(x) for x in sys.argv[3].split(',')]
os.environ['TDEP_EQ'] = NAME                     # read by tdep_det at import
sys.path.insert(0, '../tdep')
import tdep_cx; tdep_cx.RHO_F[0] = 0.1
tdep_cx.pivot_c.__defaults__ = ((('a1', 1), ('a2', 1), ('Q', 1)), (('s', 0),), 24, 0.2)
from tdep_cx import rhs_c, pivot_c
from tdep_num import bg_sds, solve_ivp

def det_bg(bgf, rh, Om, REF=None):
    # regular solutions at the horizon, integrated outwards
    Bp, r0 = pivot_c(rh, Om, 0.0, bgf); R = rh + L
    f = lambda x, y: np.column_stack([rhs_c(x, Om, 0.0, bgf(x), y.reshape(10, 3)[:, i]) for i in range(3)]).ravel()
    sol = solve_ivp(f, [r0, R], Bp.ravel().astype(complex), method='DOP853', rtol=1e-10, atol=1e-14)
    YR = sol.y[:, -1].reshape(10, 3)
    # growing directions of the frozen system at R (left eigenvectors), fixed normalisation REF
    A = np.array([rhs_c(R, Om, 0.0, bgf(R), e) for e in np.eye(10)]).T
    ev, V = np.linalg.eig(A); Wl = np.linalg.inv(V)
    o = sorted(np.argsort(-ev.real)[:3], key=lambda i: -ev[i].real); W = Wl[o]
    W = np.array([W[i]/W[i][REF[i]] for i in range(3)]) if REF is not None else W
    return (np.linalg.det(W @ YR)*np.exp(-np.sum(ev[o])*(R - r0))).real, [int(np.argmax(np.abs(W[i]))) for i in range(3)], ev[o]

def scan(bgf, rh, grid):
    _, REF, ev = det_bg(bgf, rh, grid[0]); d = [det_bg(bgf, rh, Om, REF=REF)[0] for Om in grid]; roots = []
    for i in range(len(grid) - 1):
        if np.sign(d[i]) != np.sign(d[i + 1]):
            a, b, fa = grid[i], grid[i + 1], d[i]
            for it in range(16):                        # bisection
                m = (a + b)/2; fm = det_bg(bgf, rh, m, REF=REF)[0]
                if np.sign(fm) == np.sign(fa): a, fa = m, fm
                else: b = m
            roots.append(((a + b)/2, abs(fm)/max(abs(d[i]), abs(d[i + 1]))))
    return d, roots, ev

# grid of real Omega: up to 2, or up to 1.5/r_h = 3 kappa_h for small holes (rates scale with kappa_h there)
#   environment SG_GRID = 'OMIN,OMAX,N' replaces it (refinements)
def grid(rh):
    if os.environ.get('SG_GRID'):
        a, b, n = os.environ['SG_GRID'].split(','); return list(np.geomspace(float(a), float(b), int(n)))
    return list(np.round(np.geomspace(5e-4, max(2.0, 1.5/rh), 40 if rh >= 0.4 else 52), 6))
if __name__ == '__main__':
    out = {}
    fn = 'schw_general_%s_L%g%s.pkl' % (NAME, L, '_' + sys.argv[4] if len(sys.argv) > 4 else '')
    if os.path.exists(fn): out = pickle.load(open(fn, 'rb'))
    for rh in RHS:
        t = time.time()
        d, roots, ev = scan(lambda x, rh=rh: bg_sds(x, rh), rh, grid(rh))
        good = [round(float(r), 7) for r, q in roots if q < 1e-2]; bad = [(round(float(r), 5), '%.0e' % q) for r, q in roots if q >= 1e-2]
        out[rh] = dict(roots=good, poles=bad, signs=''.join('+' if x > 0 else '-' for x in d))
        pickle.dump(out, open(fn, 'wb'))
        print('%s L=%g r_h=%.4f  growing Omega: %s   (poles %s; growth rates at R %s)  %.0fs' %
              (NAME, L, rh, good, bad, np.array2string(ev.real, precision=3), time.time() - t), flush=True)
