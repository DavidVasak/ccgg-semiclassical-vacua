# === CCGG semiclassical vacua, draft V12 ===
# tdep/schw_cplx_general.py
# Complex growth rates of asymptotically flat Schwarzschild black holes for the general torsion term
# Paper:  Sec. 7.6 (CCGG plus the teleparallel term); basis of the focused paper P4
# Task:   P4 (notes/publication_plan.md); complements schw_general.py, which finds real rates only
# Method: Same matching problem as schw_general.py (three regular solutions at r_h, pivot circle 0.1 r_h, N = 24,
#         integrated to R = r_h + L; three growing directions of the frozen system at R). Two measures:
#         resid(Omega) = smallest singular value of the 3x3 matrix W.Y(R) with normalised rows and columns (robust,
#         for the map), det(Omega) = determinant with normalisations fixed at the start of a search (analytic in
#         Omega, for Muller's method). The map covers x = Omega/kappa_h on a grid with Re x > 0, Im x >= 0 (modes
#         come in conjugate pairs); local minima of resid below 0.3 times the median are refined, and a root is
#         accepted if resid there is below 1e-3 times the median of the map. Valid where the Yukawa lengths 1/m
#         are much shorter than L and Re sqrt(m^2 + Omega^2) - Omega is not small, i.e. for r_h >~ sqrt(g1)/Mp.
# Run:    python3 schw_cplx_general.py NAME L RH RE0 RE1 IM0 IM1 NRE NIM TAG   (from code/tdep/)
#         -> schw_cplx_<NAME>_<TAG>.pkl
import sys, os, time, pickle
import numpy as np
NAME = sys.argv[1]; os.environ['TDEP_EQ'] = NAME
L = float(sys.argv[2]); RH = float(sys.argv[3])
RE0, RE1, IM0, IM1 = map(float, sys.argv[4:8]); NRE, NIM = int(sys.argv[8]), int(sys.argv[9]); TAG = sys.argv[10]
sys.path.insert(0, '../tdep')
import tdep_cx; tdep_cx.RHO_F[0] = 0.1
tdep_cx.pivot_c.__defaults__ = ((('a1', 1), ('a2', 1), ('Q', 1)), (('s', 0),), 24, 0.2)
from tdep_cx import rhs_c, pivot_c, muller
from tdep_num import bg_sds, solve_ivp
KH = 1/(2*RH); bgf = lambda x: bg_sds(x, RH)

def matching(Om):
    Bp, r0 = pivot_c(RH, Om, 0.0, bgf); R = RH + L
    f = lambda x, y: np.column_stack([rhs_c(x, Om, 0.0, bgf(x), y.reshape(10, 3)[:, i]) for i in range(3)]).ravel()
    sol = solve_ivp(f, [r0, R], Bp.ravel().astype(complex), method='DOP853', rtol=1e-10, atol=1e-14)
    YR = sol.y[:, -1].reshape(10, 3)
    A = np.array([rhs_c(R, Om, 0.0, bgf(R), e) for e in np.eye(10)]).T
    ev, V = np.linalg.eig(A); Wl = np.linalg.inv(V)
    o = sorted(np.argsort(-ev.real)[:3], key=lambda i: -ev[i].real)
    return Wl[o], YR, ev[o], r0, R

def resid(x):
    W, YR, ev, r0, R = matching(x*KH)
    M = (W/np.linalg.norm(W, axis=1)[:, None]) @ (YR/np.linalg.norm(YR, axis=0))
    sv = np.linalg.svd(M, compute_uv=False); return sv[-1]/sv[0]

def det_factory(x0):
    W, YR, ev, r0, R = matching(x0*KH); REF = [int(np.argmax(np.abs(W[i]))) for i in range(3)]
    def det(x):
        W, YR, ev, r0, R = matching(x*KH)
        W = np.array([W[i]/W[i][REF[i]] for i in range(3)])
        return np.linalg.det(W @ YR)*np.exp(-np.sum(ev)*(R - r0))
    return det

if __name__ == '__main__':
    t0 = time.time(); fn = 'schw_cplx_%s_%s.pkl' % (NAME, TAG)
    re = np.linspace(RE0, RE1, NRE); im = np.linspace(IM0, IM1, NIM); V = np.full((NIM, NRE), np.nan)
    for i, b in enumerate(im):
        for j, a in enumerate(re):
            try: V[i, j] = resid(complex(a, b))
            except Exception: pass
        print('row %d/%d (%.0f s)' % (i + 1, NIM, time.time() - t0), flush=True)
    lv = np.log10(V); med = np.nanmedian(V); cand = []
    for i in range(NIM):
        for j in range(NRE):
            nb = [lv[i + di, j + dj] for di in (-1, 0, 1) for dj in (-1, 0, 1) if (di or dj) and 0 <= i + di < NIM and 0 <= j + dj < NRE]
            if np.isfinite(lv[i, j]) and lv[i, j] < np.nanmin(nb) and V[i, j] < 0.3*med: cand.append((V[i, j], complex(re[j], im[i])))
    cand.sort(key=lambda c: c[0]); roots = []
    print('r_h=%.3f: median resid %.2e, %d candidates' % (RH, med, len(cand)), flush=True)
    dx = (re[1] - re[0]) if NRE > 1 else 0.05
    for v, xc in cand[:10]:
        try:
            det = det_factory(xc)
            x, res = muller(det, xc - 0.3*dx, xc + 0.3*dx, xc + 0.3j*dx, tol=1e-9, maxit=30)
            rr = resid(x); ok = rr < 1e-3*med and abs(x - xc) < 3*dx
        except Exception as e:
            x, rr, ok = xc, np.nan, False
        roots.append(dict(x=x, Omega=x*KH, resid=rr, ok=ok, start=xc))
        print('   start %.3f%+.3fi -> x = %.6f%+.6fi (Omega = %.6f%+.6fi) resid %.1e/median %s' %
              (xc.real, xc.imag, x.real, x.imag, (x*KH).real, (x*KH).imag, rr/med, 'MODE' if ok else '-'), flush=True)
    pickle.dump(dict(rh=RH, L=L, re=re, im=im, V=V, roots=roots), open(fn, 'wb'))
    print('done (%.0f s)' % (time.time() - t0))
