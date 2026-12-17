# === CCGG semiclassical vacua, draft V12 ===
# sds/smallhole_modes.py
# Radial modes of black holes much smaller than L = sqrt(g1)/Mp: growth rates Omega/kappa_h as functions of g3 alone
# Paper:  Sec. 5.5 (small black holes and the torsion coupling, threshold g3*, complex rates), appendix on the radial
#         numerics
# Task:   A2 (notes/STATUS.md): small-hole limit; also settles A1 (complex rates) in that limit
# Method: The limit system X' = L(r; Omega, g3) X of order 7 from smallhole_limit.mpl (Schwarzschild with r_h = 1,
#         Mp = 1, kappa_h = 1/2, so x = Omega/kappa_h = 2 Omega; the eta component is rescaled as eta = r^6 Z7 so that
#         L stays bounded at large r). A mode exp(Omega v) is regular at the horizon (four solutions, Frobenius series
#         with Taylor coefficients of (r-1) L by FFT on a circle around r = 1) and outgoing at infinity (three
#         solutions ~ exp(-2 Omega r); integrated inward from r_m + L_out they dominate, so any start converges to
#         them). Both sides are integrated along a path in the complex r plane at Im r = 0.6, which avoids the
#         apparent singular point of L (root of 2 Omega r^2 - 4 r + 1; it lies below the real axis for Im x > 0),
#         and matched at r_m + 0.6 i.
#         Two measures: resid(x) = smallest normalised singular value of the 7x7 matching matrix (QR on the outgoing
#         side; robust, used for scans, a mode is a dip of several orders) and det(x) = matching determinant with
#         normalisations that are analytic in Omega (fixed pivot columns at the horizon, the outgoing block
#         renormalised by a fixed 3x3 sub-block after each chunk), whose zeros are found by the secant method.
#         Complex modes come in conjugate pairs; Im x >= 0 is searched. A mode grows if Re x > 0.
#         Checks: at g3 = 5/7 it gives x = 0.92617, 1.93032 (finite r_h: 0.924/0.926 at r_h = 0.08/0.04);
#         at g3 = 3 the slow mode 0.08991 (finite r_h: 0.0961, 0.0925, 0.0906 at r_h = 0.08, 0.04, 0.02).
# Run:    python3 smallhole_modes.py root G3 XRE XIM                       one mode from a start value
#         python3 smallhole_modes.py track G3A G3B DG XRE XIM TAG          continuation in g3 -> sh_track_TAG.pkl
#                                          (DG = x1.2 for geometric steps)
#         python3 smallhole_modes.py scan G3 X0 X1 N                       residual on the real axis, dips refined
#         python3 smallhole_modes.py cmap G3 RE0 RE1 IM0 IM1 DX TAG        residual on a complex grid, local minima
#                                                                          refined -> sh_cmap_TAG.pkl
#         python3 smallhole_modes.py utrack G3 UA UB DU XRE XIM TAG        continuation in Upsilon (tele system only)
#                                                                          -> sh_utrack_TAG.pkl
#         (from code/sds/, one process per core, OMP_NUM_THREADS=1)
#         CCGG plus the teleparallel term (smallhole_limit_tele.mpl): environment SH_MAT=smallhole_limit_tele_matrices.txt
#         and SH_UPS=<Upsilon>; g3 as above. There the component ds grows like r at large r, so it is rescaled as
#         ds = r Z1 (besides eta = r^6 Z7), and the apparent singular point is the root of
#         2 Om g3 r^2 + (16 Ups - 4 g3) r + g3 - 8 Ups (= g3 (2 Om r^2 - 4 r + 1) for Ups = 0).
import sys, os, time, pickle, itertools
import numpy as np, sympy as sp
from scipy.integrate import solve_ivp

_r, _Om, _g3, _Ups = sp.symbols('r Om g3 Ups')
MATFILE = os.environ.get('SH_MAT', 'smallhole_limit_matrices.txt'); UPS = [float(os.environ.get('SH_UPS', '0'))]
TELE = 'tele' in MATFILE
def _load(fn=MATFILE):
    Lm = [[0]*7 for _ in range(7)]
    for line in open(fn):
        if line.startswith('L '):
            _, i, j, ex = line.split(' ', 3)
            Lm[int(i) - 1][int(j) - 1] = sp.sympify(ex.strip(), locals={'r': _r, 'Om': _Om, 'g3': _g3, 'Ups': _Ups})
    return sp.lambdify((_r, _Om, _g3, _Ups), sp.Matrix(Lm), 'numpy')
_fL = _load()
P = np.array([1 if TELE else 0, 0, 0, 0, 0, 0, 6])          # eta = r^6 Z7 (and ds = r Z1 for the tele system)
H = 0.6                                       # Im r of the integration path
RM = 3.0                                      # matching at RM + i H

class System:
    def __init__(self, om, g3):
        self.om, self.g3 = complex(om), float(g3)
        self.app = np.roots([2*self.om*self.g3, 16*UPS[0] - 4*self.g3, self.g3 - 8*UPS[0]])   # apparent singular points
    def raw(self, x):
        return np.array(_fL(x, self.om, self.g3, UPS[0]), dtype=complex)
    def A(self, x):                                              # matrix for the rescaled variables
        d = x**P
        return self.raw(x)*d[None, :]/d[:, None] - np.diag(P/x)

_KDEP, _KOUT = None, None                     # fixed pivots: keep det analytic along a search
B0 = np.linalg.qr(np.random.default_rng(7).standard_normal((7, 3)))[0] + 0j

def horizon(S, Nt=40, analytic=True):
    """Four regular solutions at r = 1 (Frobenius, exponent 0), evaluated at r = 1 + rho/2; rescaled variables."""
    global _KDEP
    dist = min([1.0] + [abs(a - 1) for a in S.app]); rho = 0.5*dist; K = 128
    w = np.exp(2j*np.pi*np.arange(K)/K)
    Ak = np.fft.fft(np.array([(x - 1)*S.raw(x) for x in 1 + rho*w]), axis=0)/K
    Ak = [Ak[k]/rho**k for k in range(Nt)]; A0 = Ak[0]
    if analytic:
        if _KDEP is None:
            _KDEP = list(max(itertools.combinations(range(7), 3),
                             key=lambda Kc: np.linalg.svd(A0[:, Kc], compute_uv=False)[-1]))
        J = [j for j in range(7) if j not in _KDEP]; c0s = []
        for k in range(4):
            c = np.zeros(7, complex); c[J[k]] = 1
            c[_KDEP] = -np.linalg.lstsq(A0[:, _KDEP], A0[:, J[k]], rcond=None)[0]; c0s.append(c)
    else:
        c0s = list(np.linalg.svd(A0)[2][-4:].conj())
    xs = 1 + 0.5*rho; Y = []
    for c0 in c0s:
        cs = [c0]
        for n in range(1, Nt):
            cs.append(np.linalg.solve(n*np.eye(7) - A0, sum(Ak[k] @ cs[n - k] for k in range(1, n + 1))))
        Y.append(sum(c*(xs - 1)**n for n, c in enumerate(cs)))
    return np.array(Y).T/xs**P[:, None], xs

class Wander(Exception):
    pass

def _seg(S, Y, a, b):
    # only the end point is stored (t_eval), so memory stays bounded however many steps the integrator takes
    # (10 Dec 2026: without it three map jobs reached their 1 GB caps on far-off secant iterates)
    n = Y.shape[1]; dx = b - a
    f = lambda t, y: (S.A(a + dx*t) @ y.reshape(7, n)*dx).ravel()
    sol = solve_ivp(f, [0, 1], Y.ravel(), method='DOP853', rtol=1e-11, atol=1e-16, t_eval=[1.0])
    if sol.status != 0: raise Wander('integration failed: %s' % sol.message)
    return sol.y[:, -1].reshape(7, n)

def outgoing(S, Lout, mode):
    """Outgoing block at RM + iH, integrated inward from RM + Lout + iH in chunks of length <= 5."""
    global _KOUT
    nch = max(1, int(np.ceil(Lout/5.0))); B = B0.copy(); fac = 1.0 + 0j
    for k in range(nch):
        a = RM + Lout*(1 - k/nch) + 1j*H; b = RM + Lout*(1 - (k + 1)/nch) + 1j*H
        B = _seg(S, B, a, b)
        if mode == 'qr':
            B = np.linalg.qr(B)[0]
        else:
            if _KOUT is None:                                    # best-conditioned rows, then fixed
                import scipy.linalg as sl
                _KOUT = sorted(sl.qr(B.T, pivoting=True)[2][:3])
            B = B @ np.linalg.inv(B[_KOUT, :])
    return B

def lout(om):
    return min(3000.0, max(60.0, 30.0/max(2*abs(complex(om).real), 1e-4)))

def resid(x, g3, info=False):
    om = 0.5*complex(x); S = System(om, g3)
    Yh, xs = horizon(S, analytic=False)
    A = _seg(S, _seg(S, Yh, xs, xs + 1j*H), xs + 1j*H, RM + 1j*H)
    B = outgoing(S, lout(om), 'qr')
    sv = np.linalg.svd(np.column_stack([A/np.linalg.norm(A, axis=0), B/np.linalg.norm(B, axis=0)]), compute_uv=False)
    return (sv[-1]/sv[0], sv) if info else sv[-1]/sv[0]

def det(x, g3, Lout=None):
    om = 0.5*complex(x); S = System(om, g3)
    Yh, xs = horizon(S)
    A = _seg(S, _seg(S, Yh, xs, xs + 1j*H), xs + 1j*H, RM + 1j*H)
    B = outgoing(S, Lout if Lout else lout(om), 'an')
    return np.linalg.det(np.column_stack([A, B]))

def root(g3, x0, x1=None, tol=1e-10, maxit=40, radius=None):
    """Secant method on det; Lout fixed from the start value so that det is one analytic function. The search
    gives up (converged = False) if an iterate leaves the disc of the given radius around the start value or the
    region Re x > -0.3, |Im x| < 3: far iterates are not the mode sought and can make the integration very long."""
    xs0 = complex(x0); rad = radius if radius else max(0.25, 0.3*abs(xs0))
    Lo = lout(0.5*xs0); f = lambda x: det(x, g3, Lo)
    x1 = x1 if x1 is not None else xs0*(1 + 1e-3) + 1e-4
    try:
        f0, f1 = f(xs0), f(x1); x0 = xs0
        for it in range(maxit):
            if f1 == f0: break
            x2 = x1 - f1*(x1 - x0)/(f1 - f0)
            if abs(x2 - xs0) > rad or x2.real < -0.3 or abs(x2.imag) > 3: return x2, it, False
            if abs(x2 - x1) < tol*max(1, abs(x2)): return x2, it, True
            x0, f0, x1, f1 = x1, f1, x2, f(x2)
    except Wander:
        return x1, -1, False
    return x1, maxit, abs(x1 - x0) < 1e-7

def depth(x, g3, d=0.03):
    """Residual at x over the median residual at four neighbours (a mode: << 1e-3)."""
    bg = np.median([resid(x + s, g3) for s in [d, -d, 1j*d, -1j*d] if (x + s).real > 0])
    return resid(x, g3)/bg

if __name__ == '__main__':
    cmd = sys.argv[1]; t0 = time.time()
    if cmd == 'root':
        g3 = float(eval(sys.argv[2])); x0 = complex(float(sys.argv[3]), float(sys.argv[4]))
        x, it, ok = root(g3, x0)
        print('g3=%.5f  x = %.8f %+.8fi  converged %s (%d its)  depth %.1e  (%.0f s)' %
              (g3, x.real, x.imag, ok, it, depth(x, g3), time.time() - t0), flush=True)
    elif cmd == 'track':
        g3a, g3b = map(float, sys.argv[2:4]); x0 = complex(float(sys.argv[5]), float(sys.argv[6])); tag = sys.argv[7]
        if sys.argv[4].startswith('x'):                          # geometric steps: DG = x<factor>
            fac = float(sys.argv[4][1:]); gs = g3a*fac**np.arange(0, int(np.log(g3b/g3a)/np.log(fac) + 1.5))
        else:
            dg = float(sys.argv[4]); gs = np.arange(g3a, g3b + 0.5*dg*np.sign(g3b - g3a), dg)
        out = []; xp = [x0]
        for g3 in gs:
            guess = xp[-1] if len(xp) < 2 or len(out) < 2 else 2*xp[-1] - xp[-2]
            x, it, ok = root(g3, guess)
            if abs(x.imag) < 1e-9: x = complex(x.real, 0.0)
            dp = depth(x, g3)
            out.append(dict(g3=g3, x=x, ok=ok, depth=dp)); xp.append(x)
            print('%s g3=%.4f  x = %.7f %+.7fi  %s depth %.1e  (%.0f s)' % (tag, g3, x.real, x.imag,
                  'ok ' if ok else 'NC ', dp, time.time() - t0), flush=True)
            pickle.dump(out, open('sh_track_%s.pkl' % tag, 'wb'))
            if x.real < 0 or (not ok and dp > 1e-3): print('%s: stopped (decaying or lost)' % tag); break
    elif cmd == 'utrack':
        g3 = float(eval(sys.argv[2])); ua, ub, du = map(float, sys.argv[3:6]); x0 = complex(float(sys.argv[6]), float(sys.argv[7]))
        tag = sys.argv[8]; us = np.arange(ua, ub + 0.5*du*np.sign(ub - ua), du); out = []; xp = [x0]
        for u in us:
            UPS[0] = u
            guess = xp[-1] if len(xp) < 3 else 2*xp[-1] - xp[-2]
            x, it, ok = root(g3, guess)
            if abs(x.imag) < 1e-9: x = complex(x.real, 0.0)
            dp = depth(x, g3)
            out.append(dict(g3=g3, ups=u, x=x, ok=ok, depth=dp)); xp.append(x)
            print('%s g3=%.4f Ups=%.4f  x = %.7f %+.7fi  %s depth %.1e  (%.0f s)' % (tag, g3, u, x.real, x.imag,
                  'ok ' if ok else 'NC ', dp, time.time() - t0), flush=True)
            pickle.dump(out, open('sh_utrack_%s.pkl' % tag, 'wb'))
            if x.real < 0 or (not ok and dp > 1e-3): print('%s: stopped (decaying or lost)' % tag); break
    elif cmd == 'scan':
        g3 = float(eval(sys.argv[2])); x0, x1 = map(float, sys.argv[3:5]); n = int(sys.argv[5])
        xs = np.linspace(x0, x1, n); vs = np.array([resid(x, g3) for x in xs]); med = np.median(vs)
        mins = [i for i in range(1, n - 1) if vs[i] < vs[i - 1] and vs[i] < vs[i + 1] and vs[i] < 0.5*med]
        print('g3=%.4f scan [%.3f, %.3f] n=%d: %d candidates' % (g3, x0, x1, n, len(mins)), flush=True)
        for i in mins:
            x, it, ok = root(g3, complex(xs[i]))
            print('   from %.4f: x = %.7f %+.7fi  %s depth %.1e' % (xs[i], x.real, x.imag, ok, depth(x, g3)), flush=True)
    elif cmd == 'cmap':
        g3 = float(eval(sys.argv[2])); re0, re1, im0, im1, dx = map(float, sys.argv[3:8]); tag = sys.argv[8]
        re = np.arange(re0, re1 + 1e-12, dx); im = np.arange(im0, im1 + 1e-12, dx)
        gfile = 'sh_cmap_%s.grid.pkl' % tag                     # grid checkpoint: a rerun resumes after it
        if os.path.exists(gfile):
            V = pickle.load(open(gfile, 'rb'))['V']; print('grid loaded from %s' % gfile, flush=True)
        else:
            V = np.full((len(im), len(re)), np.nan)
            for i, b in enumerate(im):
                for j, a in enumerate(re):
                    V[i, j] = resid(complex(a, b), g3)
                print('row %d/%d (%.0f s)' % (i + 1, len(im), time.time() - t0), flush=True)
            pickle.dump(dict(g3=g3, re=re, im=im, V=V), open(gfile, 'wb'))
        lv = np.log(V); cand = []
        for i in range(len(im)):
            for j in range(1, len(re) - 1):
                nb = [lv[ii, jj] for ii in (i - 1, i, i + 1) for jj in (j - 1, j, j + 1)
                      if 0 <= ii < len(im) and (ii, jj) != (i, j)]
                if lv[i, j] < min(nb): cand.append((lv[i, j], complex(re[j], im[i])))
        cand = [c for _, c in sorted(cand, key=lambda q: q[0])][:12]
        roots = []
        for c in cand:
            x, it, ok = root(g3, c, radius=3*dx)
            if not ok: continue
            x = complex(x.real, abs(x.imag)) if abs(x.imag) > 1e-9 else complex(x.real, 0)
            if any(abs(x - y['x']) < 1e-6 for y in roots): continue
            dp = depth(x, g3); roots.append(dict(x=x, depth=dp))
            print('   mode x = %.7f %+.7fi  depth %.1e' % (x.real, x.imag, dp), flush=True)
        pickle.dump(dict(g3=g3, re=re, im=im, V=V, roots=roots), open('sh_cmap_%s.pkl' % tag, 'wb'))
        print('g3=%.4f cmap done: %d modes with depth < 1e-3: %s  (%.0f s)' % (g3, sum(m['depth'] < 1e-3 for m in roots),
              ['%.5f%+.5fi' % (m['x'].real, m['x'].imag) for m in roots if m['depth'] < 1e-3], time.time() - t0), flush=True)
