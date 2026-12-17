# === CCGG semiclassical vacua, draft V12 ===
# sds/smallhole_static.py
# Zero modes of small black holes: the couplings g3 at which a radial rate Omega/kappa_h of the small-hole limit
# crosses zero, from the static limit system; checks with the time-dependent limit system at small Omega
# Paper:  Sec. 5.5 (small black holes and the torsion coupling: zero crossings, g3* of the slow mode), appendix on
#         the radial numerics
# Task:   A2b (notes/STATUS.md): the exact g3* of the slow mode
# Method: Static limit system X' = Ls(r; g3) X of order 8 from smallhole_static.mpl, X = (ds, da1, dP, dQ, dP1, dQ1,
#         e1, e2), r_h = 1. A5 = the five solutions analytic at the horizon (Frobenius series, Taylor coefficients by
#         FFT on |r - 1| = 0.5, evaluated at r = 1.25, integrated to r_m = 3). At infinity, with X_j = r^p_j Z_j,
#         Z ~ r^nu; D4 = the four solutions with nu = -6, -4, -3a, -3b, integrated inward in ln r from r = 1e8 with
#         QR steps (columns ordered -6, -4, a, b, so that the a, b part of the transformation stays well conditioned).
#         Zero-mode condition. As Omega -> 0 the three outgoing solutions of the time-dependent limit system tend to
#         span{nu = -6, nu = -4, b + k dM} (checked here, command bc). The mass perturbation dM is analytic at the
#         horizon, so a static zero mode exists iff an analytic solution lies in span{dM, -6, -4, b}. Generically
#         A5 and D4 share one direction phi(g3); the condition is c_a(phi) = 0, its coefficient on solution a. If
#         A5 and D4 share two directions a combination with c_a = 0 always exists: this happens at the exact
#         rational modes g3 = 4/((n+2)^2 - 2) of smallhole_static.mpl (minima of the second principal angle).
#         Checks: the Omega-system with outgoing solutions started at |r| = K/x (K = 200, x = Omega/kappa_h, i.e.
#         |r| = 100/Omega at r_h = 1) on a ray arg r = 0.08, geometric steps (removes the old limit Re x >~ 0.01 of
#         smallhole_modes.py, which started at |r| <= 3000);
#         its modes reach x = 0 at the same g3 (slow mode: 3.8316458 from x = 5e-5 ... 5e-4, static 3.8316457).
# Run:    cd code/sds
#         python3 smallhole_static.py zeros G3A G3B N      zeros of c_a and two-dimensional events on a log grid
#         python3 smallhole_static.py root G3A G3B          one zero of c_a in [G3A, G3B]
#         python3 smallhole_static.py bc G3                 principal angles of the outgoing limit (x = 1e-3..1e-5)
#         python3 smallhole_static.py track TAG X0 G3_1 G3_2 ...   continuation of a mode of the Omega-system towards
#                                                                   x = 0 with the far-start basis -> sh_track_TAG.pkl
#                                                                   (TAG X0 G3A G3B -DG: steps DG from G3A to G3B)
#         (one process per core, OMP_NUM_THREADS=1)
import sys, time, pickle, numpy as np, sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import smallhole_modes as sm

# ---------------------------------------------------------------- static limit system
_r, _g3 = sp.symbols('r g3')
_L = [[0]*8 for _ in range(8)]; _E = []
for line in open('smallhole_static_matrices.txt'):
    if line.startswith('L '):
        _, i, j, ex = line.split(' ', 3)
        _L[int(i) - 1][int(j) - 1] = sp.sympify(ex.strip(), locals={'r': _r, 'g3': _g3})
    elif line.startswith('E '):
        _, nu, ex = line.split(' ', 2)
        _E.append((int(nu), sp.lambdify(_g3, sp.sympify(ex.strip(), locals={'g3': _g3}), 'numpy')))
_fL = sp.lambdify((_r, _g3), sp.Matrix(_L), 'numpy')
P = np.array([2, 0, 2, 1, 1, 0, 1, 0])                       # X_j = r^p_j Z_j at infinity

def Ls(r, g3): return np.array(_fL(float(r), g3), dtype=float)
def Az(r, g3):                                                # dZ/d ln r
    r = float(r); return r*Ls(r, g3)*r**(P[None, :] - P[:, None]) - np.diag(P).astype(float)

def asym_basis(g3):
    """leading vectors of Z for nu = -6, -4, -3a, -3b (a: the one with e2 != 0); the nu = -4 vector is scaled by
    (g3 - 2)/g3 so that it stays finite at g3 = 2"""
    v = {}
    for nu, f in _E:
        vec = np.array(f(g3), dtype=float).ravel()
        if nu == -3: v['a' if abs(vec[7]) > 0 else 'b'] = vec
        elif nu == -4: v[-4] = vec*(g3 - 2)/g3
        else: v[nu] = vec
    return np.array([v[-6], v[-4], v['a'], v['b']]).T

def _integ(fun, y0, a, b):
    sol = solve_ivp(fun, [a, b], y0.ravel(), method='DOP853', rtol=1e-12, atol=1e-14)
    if sol.status != 0: raise RuntimeError(sol.message)
    return sol.y[:, -1]

def horizon5(g3, rho=0.5, K=128, Nt=60, xs=1.25):
    """the five solutions analytic at r = 1, at r = xs"""
    w = np.exp(2j*np.pi*np.arange(K)/K)
    Ak = np.fft.fft(np.array([(z - 1)*np.array(_fL(z, g3), dtype=complex) for z in 1 + rho*w]), axis=0)/K
    Ak = [np.real(Ak[k])/rho**k for k in range(Nt)]; A0 = Ak[0]
    s, Vh = np.linalg.svd(A0)[1:]
    if not (s[-5] < 1e-10*s[0] and s[-6] > 1e-6*s[0]): raise RuntimeError('kernel of A0 is not 5-dim')
    Y = []
    for c0 in Vh[-5:]:
        cs = [c0]
        for n in range(1, Nt):
            cs.append(np.linalg.solve(n*np.eye(8) - A0, sum(Ak[k] @ cs[n - k] for k in range(1, n + 1))))
        Y.append(sum(c*(xs - 1)**n for n, c in enumerate(cs)))
    return np.array(Y).T, xs

def subspaces(g3, rm=3.0, R=1e8, nch=40):
    """A5 (8x5) and D4 (8x4, orthonormal in Z, columns -6, -4, a, b in Gram-Schmidt order) at r_m in X variables,
    and the 2x2 block T22 that maps the computed a, b columns back to the true a, b solutions"""
    Yh, xs = horizon5(g3)
    A = _integ(lambda r, y: (Ls(r, g3) @ y.reshape(8, 5)).ravel(), Yh, xs, rm).reshape(8, 5)
    Q = asym_basis(g3); T22 = np.eye(2); ss = np.linspace(np.log(R), np.log(rm), nch + 1)
    fi = lambda s, y: (Az(np.exp(s), g3) @ y.reshape(8, 4)).ravel()
    for k in range(nch):
        Q, Rk = np.linalg.qr(_integ(fi, Q, ss[k], ss[k + 1]).reshape(8, 4))
        T22 = Rk[2:4, 2:4] @ T22
    return A, rm**P[:, None]*Q, T22

def classify(g3, **kw):
    """(c_a, c_b) of the common direction of A5 and D4 (normalised), and the sines of the principal angles"""
    A, D, T22 = subspaces(g3, **kw)
    Vh = np.linalg.svd(np.column_stack([A/np.linalg.norm(A, axis=0), D]))[2]
    c = np.linalg.solve(T22, Vh[-1][7:9])
    An, Dn = np.linalg.qr(A)[0], np.linalg.qr(D)[0]
    cosv = np.linalg.svd(An.T @ Dn, compute_uv=False)
    return c/np.linalg.norm(c), np.sqrt(np.maximum(0, 1 - cosv**2))

def ca_ratio(g3, **kw):
    c = classify(g3, **kw)[0]; return c[0]/c[1]

# ---------------------------------------------------------------- Omega-system with far-start outgoing solutions
TH = 0.08                                                     # ray arg r = TH avoids the apparent point r ~ 2/Omega

def outgoing_far(S, x, K=200.0, end=None, mode='an'):
    """outgoing block of the Omega-system (rescaled variables of smallhole_modes), integrated inward from |r| = K/x"""
    end = complex(sm.RM, sm.H) if end is None else complex(end)
    Rf = max(K/abs(complex(x).real), 200.0); r0 = max(abs(end), 3.0)
    mods = np.geomspace(Rf, 2*r0, int(np.ceil(np.log(Rf/(2*r0))/np.log(1.25))) + 1)
    pts = list(mods*np.exp(1j*TH)) + [end]
    B = sm.B0.copy()
    for a, b in zip(pts[:-1], pts[1:]):
        B = sm._seg(S, B, a, b)
        if mode == 'qr': B = np.linalg.qr(B)[0]
        else:
            if sm._KOUT is None:
                import scipy.linalg as sl
                sm._KOUT = sorted(sl.qr(B.T, pivoting=True)[2][:3])
            B = B @ np.linalg.inv(B[sm._KOUT, :])
    return B

def _horizon_side(S, analytic=True):
    Yh, xs = sm.horizon(S, analytic=analytic)
    return sm._seg(S, sm._seg(S, Yh, xs, xs + 1j*sm.H), xs + 1j*sm.H, sm.RM + 1j*sm.H)

def det_far(x, g3, K=200.0, xref=None):
    S = sm.System(0.5*complex(x), g3)
    return np.linalg.det(np.column_stack([_horizon_side(S), outgoing_far(S, xref if xref else x, K)]))

def resid_far(x, g3, K=200.0):
    S = sm.System(0.5*complex(x), g3)
    A = _horizon_side(S, analytic=False); B = outgoing_far(S, x, K, mode='qr')
    sv = np.linalg.svd(np.column_stack([A/np.linalg.norm(A, axis=0), B/np.linalg.norm(B, axis=0)]), compute_uv=False)
    return sv[-1]/sv[0]

def root_far(g3, x0, K=200.0, tol=1e-10):
    """secant method on det_far with the path fixed by the start value (det is then one analytic function)"""
    f = lambda x: det_far(x, g3, K, xref=x0)
    xa, xb = complex(x0), complex(x0)*(1 + 1e-3); fa, fb = f(xa), f(xb)
    for it in range(40):
        xc = xb - fb*(xb - xa)/(fb - fa)
        if abs(xc - xb) < tol*max(1, abs(xc)): return xc, it
        xa, fa, xb, fb = xb, fb, xc, f(xc)
    return xb, -1

# ---------------------------------------------------------------- boundary condition at infinity (check)
def outgoing_static_limit(x, g3, rm=20.0, K=200.0):
    """the three outgoing solutions of the Omega-system at real r_m, in the static variables X (e1, e2 from the
    static rows of ds', dP1', dQ1'); returns 8x3 and the relative residual of that fit (-> 0 as x -> 0)"""
    S = sm.System(0.5*x, g3)
    B7 = outgoing_far(S, x, K, end=rm, mode='qr')*rm**sm.P[:, None]
    L7 = S.raw(complex(rm, 0)); Lst = Ls(rm, g3); cols, res = [], []
    for X7 in B7.T:
        dX = L7 @ X7
        X6 = np.array([X7[0], X7[1], X7[3], X7[4], -X7[2] - X7[5], X7[5]])
        der = np.array([dX[0], -(dX[2] + dX[5]), dX[5]])
        rows = [0, 4, 5]
        lhs = np.array([der[k] - Lst[i, :6] @ X6 for k, i in enumerate(rows)])
        e = np.linalg.lstsq(Lst[np.ix_(rows, [6, 7])], lhs, rcond=None)[0]
        cols.append(np.concatenate([X6, e])); res.append(np.linalg.norm(Lst[np.ix_(rows, [6, 7])] @ e - lhs)/np.linalg.norm(lhs))
    return np.array(cols).T, max(res)

def static_span(g3, rm, which):
    """orthonormal basis of the static solutions listed in which (from -6, -4, 'a', 'b', 'dM', 'tr') at r_m"""
    idx = {-6: 0, -4: 1, 'a': 2, 'b': 3}
    cols = []
    for w in which:
        if w in idx:
            q = asym_basis(g3)[:, [idx[w]]]; ss = np.linspace(np.log(1e8), np.log(rm), 41)
            fi = lambda s, y: (Az(np.exp(s), g3) @ y.reshape(8, 1)).ravel()
            for k in range(40): q = _integ(fi, q, ss[k], ss[k + 1]).reshape(8, 1); q /= np.linalg.norm(q)
            cols.append((rm**P[:, None]*q).ravel())
        elif w == 'dM': cols.append(np.array([0, -1/rm**2, -1/rm, 1/rm, 1/rm**2, -1/rm**2, 0, 0]))
        elif w == 'tr': cols.append(np.array([1., 0, 1, 0, 0, 0, 0, 0]))
    return np.linalg.qr(np.array(cols).T)[0]

def max_sine(U, V):
    U = np.linalg.qr(U)[0]; c = np.linalg.svd(U.conj().T @ V, compute_uv=False)
    return np.sqrt(max(0.0, 1 - min(c)**2))

# ---------------------------------------------------------------- main
if __name__ == '__main__':
    cmd = sys.argv[1]; t0 = time.time()
    if cmd == 'zeros':
        g3a, g3b, n = float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
        gs = np.geomspace(g3a, g3b, n); data = [classify(g) for g in gs]
        f = np.array([c[0]/c[1] for c, _ in data]); s2 = np.array([sn[1] for _, sn in data])
        for i in range(n - 1):
            if np.sign(f[i]) != np.sign(f[i + 1]):
                g = brentq(ca_ratio, gs[i], gs[i + 1], xtol=1e-13)
                kind = 'zero of c_a: ZERO MODE' if abs(ca_ratio(g)) < 1e-6 else 'pole (c_b = 0), no mode'
                print('sign change of c_a/c_b in [%.5f, %.5f]: g3 = %.10f  %s' % (gs[i], gs[i + 1], g, kind), flush=True)
        for i in range(1, n - 1):
            if s2[i] < s2[i - 1] and s2[i] < s2[i + 1] and s2[i] < 0.2*min(s2[i - 1], s2[i + 1]):
                print('minimum of the 2nd principal angle at g3 ~ %.5f (sin %.1e): candidate two-dimensional event'
                      % (gs[i], s2[i]), flush=True)
        print('done (%.0f s)' % (time.time() - t0))
    elif cmd == 'root':
        g = brentq(ca_ratio, float(sys.argv[2]), float(sys.argv[3]), xtol=1e-13)
        g2 = brentq(lambda q: ca_ratio(q, rm=5.0, R=1e9, nch=60), float(sys.argv[2]), float(sys.argv[3]), xtol=1e-13)
        print('zero of c_a: g3 = %.10f  (r_m = 5, R = 1e9: %.10f)  (%.0f s)' % (g, g2, time.time() - t0))
    elif cmd == 'bc':
        g3 = float(sys.argv[2]); rm = 20.0
        cand = [[-6, -4, 'b', 'dM'], [-6, -4, 'a', 'dM'], [-6, -4, 'b', 'tr'], [-6, -4, 'a', 'b'], [-6, -4, 'a', 'b', 'dM']]
        Vs = [static_span(g3, rm, c) for c in cand]
        for x in [1e-3, 1e-4, 1e-5]:
            O, res = outgoing_static_limit(x, g3, rm)
            print('g3=%.3f x=%.0e (e-fit %.0e)  max sine to: ' % (g3, x, res) + '  '.join(
                  '%s %.1e' % ('{' + ','.join(map(str, c)) + '}', max_sine(O, V)) for c, V in zip(cand, Vs)), flush=True)
    elif cmd == 'track':
        tag, x = sys.argv[2], complex(float(sys.argv[3])); gs = [float(a) for a in sys.argv[4:]]; prev = []; out = []
        if len(gs) == 3 and gs[2] < 0:                            # G3A G3B -DG: steps of DG from G3A to G3B
            gs = list(np.arange(gs[0], gs[1] + 0.5*abs(gs[2])*np.sign(gs[1] - gs[0]), abs(gs[2])*np.sign(gs[1] - gs[0])))
        for g3 in gs:
            guess = x if len(prev) < 2 else prev[-1][1] + (prev[-1][1] - prev[-2][1])*(g3 - prev[-1][0])/(prev[-1][0] - prev[-2][0])
            xx, it = root_far(g3, guess)
            d = resid_far(xx, g3)/np.median([resid_far(xx*(1 + s), g3) for s in (0.3, -0.3)]) if xx.real > 0 else np.nan
            print('%s g3=%.5f  x = %.9f %+.1ei  its %d  depth %.1e  (%.0f s)' % (tag, g3, xx.real, xx.imag, it, d, time.time() - t0), flush=True)
            prev.append((g3, xx)); x = xx
            if xx.real <= 0: break
            out.append(dict(g3=g3, x=complex(xx.real, 0.0) if abs(xx.imag) < 1e-8 else xx, ok=it >= 0, depth=d))
            pickle.dump(out, open('sh_track_%s.pkl' % tag, 'wb'))    # same format as smallhole_modes.py
