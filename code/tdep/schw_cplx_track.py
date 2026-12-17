# === CCGG semiclassical vacua, draft V12 ===
# tdep/schw_cplx_track.py
# Continuation of a complex growth rate of asymptotically flat Schwarzschild in the horizon radius
# Paper:  Sec. 7 (modified theory and CCGG plus the teleparallel term, radial stability of Schwarzschild)
# Task:   P4 (notes/P4_ccgg_tele.md): the oscillating growing family with Im Omega ~ 0.6 Mp found by
#         schw_cplx_general.py, and its end point in r_h
# Method: Matching of schw_cplx_general.py (pivot circle 0.1 r_h, N = 24, outer radius R = r_h + L, analytic
#         determinant with normalisation fixed at the start of each step). At each r_h Muller's method in Omega
#         (absolute units, not Omega/kappa_h) starts from the linear extrapolation of the previous two roots. A root is
#         accepted if the normalised smallest singular value is below 1e-10. The track stops when Re Omega < 0 (the
#         mode decays) or the root is lost.
#         Environment SC_CHUNK = c > 0: the regular solutions are integrated in chunks of length c and renormalised
#         after each chunk (needed for long L, where the fastest Yukawa growth would swamp the others).
#         SC_QR=1: the chunks are renormalised by QR instead (exact span, no poles, but not analytic in Omega, so only
#         the residual resid() is meaningful; used for cuts at large L, schw_radcut.py).
#         Environment SC_THETA = theta != 0 (with SC_RA = a, default 3): exterior complex scaling. The regular solutions
#         are integrated along the real axis to r0 + a and then along the ray r0 + a + exp(i theta) s, 0 <= s <= L; the
#         growing directions are taken along the ray. For modes above the lightest mass (radiating at infinity) the
#         real-axis condition at finite R partly reflects the waves and produces spurious box modes whose number grows
#         with L; with theta < 0 the outgoing waves decay along the ray and the condition becomes exact.
# Run:    python3 schw_cplx_track.py NAME L RH0 RH1 DRH OMRE OMIM TAG   (from code/tdep/)
#         -> schw_ctrack_<NAME>_<TAG>.pkl
import sys, os, time, pickle
import numpy as np
NAME = sys.argv[1]; os.environ['TDEP_EQ'] = NAME
L = float(sys.argv[2]); RH0, RH1, DRH = map(float, sys.argv[3:6]); OM0 = complex(float(sys.argv[6]), float(sys.argv[7]))
TAG = sys.argv[8]
sys.path.insert(0, '../tdep')
import tdep_cx; tdep_cx.RHO_F[0] = 0.1
tdep_cx.pivot_c.__defaults__ = ((('a1', 1), ('a2', 1), ('Q', 1)), (('s', 0),), 24, 0.2)
from tdep_cx import rhs_c, pivot_c, muller
from tdep_num import bg_sds, solve_ivp

CHUNK = float(os.environ.get('SC_CHUNK', '0'))      # > 0: integrate in chunks of this length and renormalise
THETA = float(os.environ.get('SC_THETA', '0'))      # != 0: exterior complex scaling, ray angle (rad) after RA
RA = float(os.environ.get('SC_RA', '3'))
QR = os.environ.get('SC_QR', '0') == '1'           # chunks renormalised by QR (span only, not analytic: use resid)
_KROW = {}
def matching(rh, Om):
    bgf = lambda x: bg_sds(x, rh)
    Bp, r0 = pivot_c(rh, Om, 0.0, bgf); R = rh + L
    f = lambda x, y: np.column_stack([rhs_c(x, Om, 0.0, bgf(x), y.reshape(10, 3)[:, i]) for i in range(3)]).ravel()
    if THETA != 0.0:
        # exterior complex scaling: real segment r0 -> r0 + RA, then the ray r = r0 + RA + exp(i THETA) s, 0 <= s <= L,
        # both in chunks with the analytic renormalisation below. Along the ray outgoing (radiating) waves decay and
        # ingoing ones grow, so the condition at the end is exact up to exponentially small terms.
        ra = r0 + RA; ph = np.exp(1j*THETA); Y = Bp.astype(complex)
        segs = [(lambda t: t, 1.0, r0, ra)] + [(None, ph, 0.0, L)]
        k = 0
        for (dummy, fac, a0, b0) in segs:
            n = max(1, int(np.ceil((b0 - a0)/max(CHUNK, 1.0))))
            for j in range(n):
                a = a0 + (b0 - a0)*j/n; b = a0 + (b0 - a0)*(j + 1)/n
                if fac == 1.0: g = f
                else: g = lambda t, y: fac*np.column_stack([rhs_c(ra + fac*t, Om, 0.0, bgf(ra + fac*t), y.reshape(10, 3)[:, i]) for i in range(3)]).ravel()
                sol = solve_ivp(g, [a, b], Y.ravel(), method='DOP853', rtol=1e-10, atol=1e-14); Y = sol.y[:, -1].reshape(10, 3)
                key = (round(rh, 6), k); k += 1
                if key not in _KROW:
                    import scipy.linalg as sl
                    _KROW[key] = sorted(sl.qr(Y.T, pivoting=True)[2][:3])
                Y = Y @ np.linalg.inv(Y[_KROW[key], :])
        YR = Y; Rc = ra + ph*L
        A = np.array([ph*rhs_c(Rc, Om, 0.0, bgf(Rc), e) for e in np.eye(10)]).T
        ev, V = np.linalg.eig(A); Wl = np.linalg.inv(V)
        o = sorted(np.argsort(-ev.real)[:3], key=lambda i: -ev[i].real)
        return Wl[o], YR, ev[o], r0, R
    if CHUNK <= 0:
        sol = solve_ivp(f, [r0, R], Bp.ravel().astype(complex), method='DOP853', rtol=1e-10, atol=1e-14)
        YR = sol.y[:, -1].reshape(10, 3)
    else:
        # chunks: after each one the three columns are recombined, Y -> Y inv(Y[K,:]) with a fixed set K of three
        # rows (best conditioned at the first chunk of a search). This keeps the span of the regular solutions, so
        # the subdominant directions are not lost to the fastest Yukawa growth, and it is analytic in Omega, so the
        # zeros of det(W Y) are unchanged.
        n = int(np.ceil((R - r0)/CHUNK)); Y = Bp.astype(complex); a = r0
        for k in range(n):
            b = r0 + (R - r0)*(k + 1)/n
            sol = solve_ivp(f, [a, b], Y.ravel(), method='DOP853', rtol=1e-10, atol=1e-14); Y = sol.y[:, -1].reshape(10, 3)
            key = (round(rh, 6), k)
            if key not in _KROW:
                import scipy.linalg as sl
                _KROW[key] = sorted(sl.qr(Y.T, pivoting=True)[2][:3])
            if QR: Y = np.linalg.qr(Y)[0]
            else: Y = Y @ np.linalg.inv(Y[_KROW[key], :])
            a = b
        YR = Y
    A = np.array([rhs_c(R, Om, 0.0, bgf(R), e) for e in np.eye(10)]).T
    ev, V = np.linalg.eig(A); Wl = np.linalg.inv(V)
    o = sorted(np.argsort(-ev.real)[:3], key=lambda i: -ev[i].real)
    return Wl[o], YR, ev[o], r0, R

def resid(rh, Om):
    W, YR, ev, r0, R = matching(rh, Om)
    M = (W/np.linalg.norm(W, axis=1)[:, None]) @ (YR/np.linalg.norm(YR, axis=0))
    sv = np.linalg.svd(M, compute_uv=False); return sv[-1]/sv[0]

def det_factory(rh, Om0):
    W, YR, ev, r0, R = matching(rh, Om0); REF = [int(np.argmax(np.abs(W[i]))) for i in range(3)]
    def det(Om):
        W, YR, ev, r0, R = matching(rh, Om)
        W = np.array([W[i]/W[i][REF[i]] for i in range(3)])
        return np.linalg.det(W @ YR)*(np.exp(-np.sum(ev)*(R - r0)) if (CHUNK <= 0 and THETA == 0.0) else 1.0)
    return det

if __name__ == '__main__':
    t0 = time.time(); out = []; prev = [OM0]
    rhs = np.arange(RH0, RH1 + 0.5*DRH*np.sign(RH1 - RH0), DRH)
    for rh in rhs:
        g = prev[-1] if len(prev) < 2 else 2*prev[-1] - prev[-2]
        try:
            det = det_factory(rh, g); h = 0.01*max(abs(g), 0.05)
            Om, _ = muller(det, g - h, g + h, g + 1j*h, tol=1e-11, maxit=40)
            rr = resid(rh, Om)
        except Exception as e:
            Om, rr = g, np.nan
        ok = rr < 1e-10
        out.append(dict(rh=rh, Omega=Om, resid=rr, ok=ok)); prev.append(Om)
        pickle.dump(out, open('schw_ctrack_%s_%s.pkl' % (NAME, TAG), 'wb'))
        print('%s %s r_h=%.3f  Omega = %.6f %+.6fi  (Omega/kappa_h = %.4f %+.4fi)  resid %.1e %s  (%.0f s)' %
              (NAME, TAG, rh, Om.real, Om.imag, 2*rh*Om.real, 2*rh*Om.imag, rr, 'ok' if ok else 'LOST', time.time() - t0), flush=True)
        if not ok or Om.real < 0: print('%s: stopped (%s)' % (TAG, 'decaying' if ok else 'lost')); break
