# === CCGG semiclassical vacua, draft V12 ===
# bh/bhB_modes.py
# Radial modes (complex growth rate) of the black holes inside vacuum B, on the numerical background of bhB_finite.py
# Paper:  Sec. 5.5 (the black hole inside vacuum B, Fig. bhB b), App. F (radial modes on a numerical background)
# Task:   V11-T5 (notes/T5_bhB.md)
# Method: Perturbations exp(Omega v) of the nine radial equations (tdep LIN of the Maple derivation for the given g3,
#         ../tdep/tdep_g3s_<g3>.pkl), x = Omega/kappa_h. Background: the converged multiple-shooting solution (horizon
#         series near r_h, complex points allowed; segments re-integrated with dense output; the last segment in the
#         outgoing frame and converted, as in bhB_finite.py); second derivatives of sigma and a2 by central differences
#         of the static right-hand side. Regular solutions at r_h: Taylor series by FFT on a circle of radius 0.1 r_h
#         (sds_modes_c.series_space, four of them). Outgoing solutions: the ingoing-frame connection of B has poles at
#         r_c, so no series is taken there. Instead three random vectors in the constraint surface (null space of the
#         three combinations of the nine equations free of highest derivatives) are integrated inward from
#         R2 = r_c - 0.04 to the matching radius with QR re-orthonormalisation: the span converges to the outgoing
#         solutions, which grow inward like exp(2 Omega r*) relative to all others (error ~ exp(-2 Re Omega Dr*)).
#         Matching at r_m = sqrt(r_h r_c): analytic determinant (class Det: both spaces normalised on fixed state
#         components, seven fixed rows), zeros by Muller's method; checked by the smallest/largest singular value of
#         the normalised 10 x 7 matching matrix (residual) and its depth against six neighbouring points. Validation (command validate): on exact
#         Schwarzschild-de Sitter the inward-QR condition must reproduce the series condition at r_c of
#         sds_modes_c.match_c.
# Run:    python3 bhB_modes.py check BRFILE IDX                    background: static residual (tdep BG) along r
#         python3 bhB_modes.py validate G3 RH LAM XRE XIM          SdS: series at r_c against inward QR, mode positions
#         python3 bhB_modes.py mode BRFILE IDX XRE XIM             mode near x on one branch point
#         python3 bhB_modes.py track BRFILE XRE XIM I0 I1 STRIDE TAG   follow a mode along the branch -> bhB_mtrack_<TAG>.pkl
#         (from code/bh/; BRFILE = bhB_prof_*.pkl, bhB_br_*.pkl or bhB_g3t_*.pkl, IDX counts converged points)
import sys, os, time, pickle
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize
sys.path.insert(0, '.'); sys.path.insert(0, '../tdep'); sys.path.insert(0, '../sds')
import bhL
from bhB_finite import use_couplings, MShoot
from tdep_num import build, idx, KEYS, bg_sds, HIGH, STATE
from sds_modes_c import series_space, rhs_c, integrate_c
from sds_modes import horizons

G1 = 7/3
CF = {}


def tdep_name(g3, g1=7/3):
    """perturbation equations for (g1, g3), from the Maple derivation; g1 = 7/3 keeps the names of sds/mode_track.py"""
    name = 'g3s_%.4f' % g3 if abs(g1 - 7/3) < 1e-12 else 'g1s_%.6f_g3s_%.4f' % (g1, g3)
    if not os.path.exists('../tdep/tdep_%s.pkl' % name):
        import sympy as sp
        cwd = os.getcwd(); os.chdir('../tdep')
        from tdep_from_maple import make
        tmp = 'tdep_%s.pkl.%d' % (name, os.getpid())
        G1r = sp.Rational(7, 3) if abs(g1 - 7/3) < 1e-12 else sp.nsimplify(g1, rational=True, tolerance=1e-12)
        pickle.dump(make(G1r, sp.nsimplify(g3, rational=True, tolerance=1e-12)), open(tmp, 'wb'))
        os.replace(tmp, 'tdep_%s.pkl' % name); os.chdir(cwd)
    return name


def getCB(g3, g1=7/3):
    name = tdep_name(g3, g1)
    if name not in CF:
        Cf, Bf, order = build(name); CF[name] = (Cf, Bf)
    return CF[name]


def converged(fn):
    # converged points; adaptive branches far from their start have a floor of relative jumps ~1e-6 ... 1e-5 (small
    # far-zone torsion against its row weight, absolute error ~1e-9), accepted there with BHB_TOLR = 3e-5
    D = pickle.load(open(fn, 'rb')); L = D.get('prof', D.get('track'))
    return D, [e for e in L if e['R2'] < 3e-5]


class BGnum:
    """background b_{k,n} (k in KEYS, n = 0, 1, 2) of a converged branch point, ingoing frame"""
    def __init__(s, D, e):
        s.g3 = e.get('g3', D.get('G3')); s.g1 = e.get('g1', D['G1']); s.lam = e['lam']; s.rh = D['rh']; z = e['z']
        use_couplings(s.g1, s.g3); bhL.LAM[0] = s.lam
        N, K = e.get('N', D['N']), D['K']; s.rho_h = e.get('rho_h', D['rho_h']); rho_c = D['rho_c']
        s.ser = bhL.Series(s.rh, s.rho_h, N); s.rc = z[4]
        # the top three Taylor coefficients of the stored horizon series are not determined by its residual condition
        # (|d_19| ~ 1e-3, |d_20| ~ 0.1 against a geometric decay ~0.48^n): dropped, so that the series also holds on
        # the circle |r - r_h| = 0.1 r_h used for the perturbations (static residual 1e-8 there, 1e-3 with them)
        s.dh = e['dh'].copy(); s.dh[:, -3:] = 0
        # circle of the perturbation series: inside the radius of convergence of the background series (which shrinks
        # with the hair, see bhB_finite.series_ratio), at most 0.1 r_h
        from bhB_finite import series_ratio
        s.rconv = s.rho_h/series_ratio(e['dh']); s.rho_pert = min(0.1*s.rh, 0.35*s.rconv)
        s.nodes = np.array(e.get('nodes', D['nodes']))
        Yh = bhL.series_state(s.ser, s.dh, s.nodes[0]).real
        Ys = [Yh] + [z[9 + 10*j: 19 + 10*j] for j in range(K - 1)]
        s.sols = []
        for k in range(K - 1):
            s.sols.append(solve_ivp(bhL.derivs, [s.nodes[k], s.nodes[k + 1]], Ys[k], method='DOP853', rtol=1e-12,
                                    atol=1e-14, dense_output=True).sol)
        ser_c = bhL.Series(s.rc, rho_c, N); Yc = bhL.series_state(ser_c, e['dc'], s.rc - 0.2*rho_c).real
        s.rb = s.rc - 0.2*rho_c
        s.solc = solve_ivp(bhL.derivs, [s.rb, s.nodes[K - 1]], Yc, method='DOP853', rtol=1e-12, atol=1e-14,
                           dense_output=True).sol
        s.kh = s.state(s.rh)[1]/2/s.state(s.rh)[2]
        # the eighteen background values on a fine grid (geometric near r_h), splined: the perturbation integration
        # calls the background at every step, and three static right-hand sides per point would dominate the cost
        from scipy.interpolate import CubicSpline
        s.xg = np.unique(np.concatenate([s.nodes[0] + (s.rc - 0.03 - s.nodes[0])*np.linspace(0, 1, 6000)**2,
                                         np.geomspace(s.nodes[0], s.rc - 0.03, 6000)]))
        vals = np.array([sum(s.one_direct(x), []) for x in s.xg])
        s.spl = CubicSpline(s.xg, vals, axis=0)
    def state(s, x):
        """ten-component state (h, h', sigma, a1, a1', a2, P, P', Q, Q') at real x, ingoing frame"""
        if x <= s.nodes[0]:
            return bhL.series_state(s.ser, s.dh, x).real
        if x >= s.nodes[-1]:
            return bhL.conv_out_to_in(s.solc(min(x, s.rb)))
        k = min(np.searchsorted(s.nodes, x) - 1, len(s.sols) - 1); return s.sols[k](x)
    def one(s, x):
        if np.iscomplexobj(x) or x <= s.nodes[0]:
            # Taylor series around r_h (complex x allowed)
            w = (x - s.rh)/s.rho_h; d = s.dh; n = np.arange(d.shape[1])
            f0 = d @ (w**n); f1 = (d[:, 1:]*n[1:]) @ (w**(n[1:] - 1))/s.rho_h
            f2 = (d[:, 2:]*(n[2:]*(n[2:] - 1))) @ (w**(n[2:] - 2))/s.rho_h**2
            return [[f0[i], f1[i], f2[i]] for i in range(6)]
        if hasattr(s, 'spl') and s.xg[0] <= x <= s.xg[-1]:
            v = s.spl(x); return [list(v[3*i: 3*i + 3]) for i in range(6)]
        return s.one_direct(x)
    def one_direct(s, x):
        X = s.state(x); dX = bhL.derivs(x, X); dl = 1e-5*x
        dXp = bhL.derivs(x + dl, s.state(x + dl)); dXm = bhL.derivs(x - dl, s.state(x - dl))
        s2 = (dXp[2] - dXm[2])/(2*dl); a22 = (dXp[5] - dXm[5])/(2*dl)
        return [[X[0], X[1], dX[1]], [X[2], dX[2], s2], [X[3], X[4], dX[4]], [X[5], dX[5], a22],
                [X[6], X[7], dX[7]], [X[8], X[9], dX[9]]]
    def __call__(s, x):
        if np.ndim(x) == 0:
            v = s.one(x); return [v[i][n] for i in range(6) for n in range(3)]
        vs = [s.one(xx) for xx in x]
        return [np.array([v[i][n] for v in vs]) for i in range(6) for n in range(3)]


def cons_null(Cf, x, Om, lam, bv):
    """orthonormal basis (10 x 7) of the constraint surface at x: states for which the nine equations are consistent"""
    C = np.array(Cf(x, Om, lam, *bv), dtype=complex)
    A = C[:, [idx(k, n) for k, n in HIGH]]; Bm = C[:, [idx(k, n) for k, n in STATE]]
    U, S, Vh = np.linalg.svd(A); Up = U[:, 6:]
    W = Up.conj().T @ Bm; U2, S2, V2 = np.linalg.svd(W)
    return V2[3:].conj().T


def outgoing_space(Cf, Om, lam, bgf, R2, R, k=3, nchunk=12, seed=7):
    """span of the solutions that grow fastest inward (the outgoing ones), integrated from R2 to R with QR"""
    rng = np.random.default_rng(seed)
    V = cons_null(Cf, R2, Om, lam, bgf(R2)); Y = V @ (rng.normal(size=(7, k)) + 1j*rng.normal(size=(7, k)))
    Y, _ = np.linalg.qr(Y)
    xs = R2 + (R - R2)*(np.arange(nchunk + 1)/nchunk)**0.7
    for a, b in zip(xs[:-1], xs[1:]):
        Y = integrate_c(Cf, Y, a, b, Om, lam, bgf); Y, _ = np.linalg.qr(Y)
    return Y


def match_qr(Cf, rh, rc, lam, Om, bgf, kreg=4, N=20, R2=None, rm=None, retsv=False):
    R2 = rc - 0.04 if R2 is None else R2; rm = np.sqrt(rh*rc) if rm is None else rm
    Yh, svh, x0 = series_space(Cf, rh, Om, lam, bgf, 0, kreg, N=N, rho=getattr(bgf, "rho_pert", 0.1*rh), start=0.2, side=+1)
    A = integrate_c(Cf, Yh, x0, rm, Om, lam, bgf); B = outgoing_space(Cf, Om, lam, bgf, R2, rm)
    Mt = np.column_stack([A/np.linalg.norm(A, axis=0), B/np.linalg.norm(B, axis=0)])
    sv = np.linalg.svd(Mt, compute_uv=False)
    return (sv[-1]/sv[0], svh) if retsv else sv[-1]/sv[0]


class Det:
    """analytic matching function: both solution spaces at r_m normalised on fixed state components (the four regular
    solutions on rows hp, the three outgoing ones on rows cp), then the determinant of seven fixed rows of
    [A | B]. Unlike the smallest singular value (cusp at a mode, and a nearly singular matching matrix makes its
    landscape flat and non-smooth) this is an analytic function of Omega with simple zeros at the modes. The rows are
    chosen once, by pivoted QR at the starting point."""
    def __init__(s, Cf, rh, rc, lam, bgf, kh, kreg=4, N=20, R2=None, rm=None):
        s.Cf, s.rh, s.rc, s.lam, s.bgf, s.kh, s.kreg, s.N = Cf, rh, rc, lam, bgf, kh, kreg, N
        s.R2 = rc - 0.04 if R2 is None else R2; s.rm = np.sqrt(rh*rc) if rm is None else rm; s.rows = None
    def spaces(s, x):
        Om = x*s.kh
        rho = getattr(s.bgf, 'rho_pert', 0.1*s.rh)
        Yh, svh, x0 = series_space(s.Cf, s.rh, Om, s.lam, s.bgf, 0, s.kreg, N=s.N, rho=rho, start=0.2, side=+1)
        A = integrate_c(s.Cf, Yh, x0, s.rm, Om, s.lam, s.bgf); B = outgoing_space(s.Cf, Om, s.lam, s.bgf, s.R2, s.rm)
        return A, B
    def __call__(s, x):
        from scipy.linalg import qr
        A, B = s.spaces(x)
        if s.rows is None:
            s.hp = list(qr(A.T, pivoting=True)[2][:s.kreg]); s.cp = list(qr(B.T, pivoting=True)[2][:3])
            M = np.column_stack([A @ np.linalg.inv(A[s.hp]), B @ np.linalg.inv(B[s.cp])])
            s.rows = sorted(qr(M.T, pivoting=True)[2][:s.kreg + 3])
        M = np.column_stack([A @ np.linalg.inv(A[s.hp]), B @ np.linalg.inv(B[s.cp])])
        return np.linalg.det(M[s.rows])


def muller(f, x0, dx=0.01, tol=1e-9, maxit=40):
    """Muller's method for a zero of the analytic function f near x0; returns x and |f(x)|/|f(x0)|"""
    xs = [x0 - dx, x0 + dx, x0 + 1j*dx]; fs = [f(x) for x in xs]; f0 = abs(fs[0])
    for it in range(maxit):
        x0_, x1, x2 = xs; f0_, f1, f2 = fs
        h1, h2 = x1 - x0_, x2 - x1; d1, d2 = (f1 - f0_)/h1, (f2 - f1)/h2; a = (d2 - d1)/(h2 + h1)
        b = a*h2 + d2; D = np.sqrt(b*b - 4*f2*a); den = b + D if abs(b + D) > abs(b - D) else b - D
        dxn = -2*f2/den if den != 0 else 1e-3
        if abs(dxn) > 0.2: dxn *= 0.2/abs(dxn)
        x3 = x2 + dxn; xs = [x1, x2, x3]; fs = [f1, f2, f(x3)]
        if abs(dxn) < tol: break
    return xs[-1], abs(fs[-1])/f0


def find(fun, x0, scale=0.02, tol=1e-8, maxit=30):
    """zero of the residual near x0. Near a simple zero x* the smallest singular value is |a (x - x*)| to first
    order, so its square is a quadratic bowl in (Re x, Im x): fit a quadratic to six points around the current
    point, jump to its minimum, shrink the stencil, repeat (Nelder-Mead on log residual stalls on this cusp: on
    Schwarzschild-de Sitter, r_h = 0.1, it stopped 4e-4 from the mode with residual 2e-7 against 3e-10 at the mode)"""
    x = complex(x0); h = scale; best = (fun(x), x)
    for it in range(maxit):
        pts = [x, x + h, x - h, x + 1j*h, x - 1j*h, x + h*(1 + 1j)/np.sqrt(2)]
        vals = [best[0] if p == x else fun(p) for p in pts]
        for v, p in zip(vals, pts):
            if v < best[0]: best = (v, p)
        u = np.array([(p - x).real for p in pts])/h; w = np.array([(p - x).imag for p in pts])/h
        Mq = np.column_stack([np.ones(6), u, w, u*u, w*w, u*w]); c = np.linalg.solve(Mq, np.array(vals)**2)
        Hq = np.array([[2*c[3], c[5]], [c[5], 2*c[4]]])
        try:
            d = -np.linalg.solve(Hq, c[1:3])
        except np.linalg.LinAlgError:
            d = np.zeros(2)
        if not np.all(np.isfinite(d)) or np.linalg.eigvalsh(Hq).min() <= 0 or np.hypot(*d) > 3:
            x = best[1]; h *= 0.5; continue          # not a bowl here: move to the best point, smaller stencil
        xn = x + h*complex(d[0], d[1]); fn = fun(xn)
        if fn < best[0]: best = (fn, xn)
        step = abs(xn - x); x = best[1]; h = min(h, max(2*step, h/20))
        if step < tol: break
    return best[1], float(best[0])


def depth(fun, x):
    """residual at x relative to the median residual at six nearby points (as mode_track.py)"""
    ref = [fun(x + d) for d in (0.05, -0.05, 0.05j, -0.05j, 0.04 + 0.04j, -0.04 - 0.04j)]
    return fun(x)/np.median(ref)


if __name__ == '__main__':
    cmd = sys.argv[1]; T0 = time.time()
    if cmd == 'check':
        D, L = converged(sys.argv[2]); e = L[int(sys.argv[3])]; bg = BGnum(D, e); Cf, Bf = getCB(bg.g3, bg.g1)
        print('g3 = %.4f, lambda = %.8f, chi = %.5f, r_h = %.4f, r_c = %.6f, kappa_h = %.6f' % (bg.g3, bg.lam, e['chi'], bg.rh, bg.rc, bg.kh))
        for x in np.concatenate([bg.rh*(1 + np.array([0.02, 0.04])), np.geomspace(bg.nodes[0], bg.rc - 0.04, 12)]):
            bv = bg(x); r = np.array(Bf(x, bg.lam, *bv), dtype=float)
            print('  r = %.5f: max |BG| = %.2e   (a2 = %+.5f, h = %+.5f)' % (x, np.abs(r).max(), bv[9], bv[0]))
        xs = bg.rh + 0.1*bg.rh*np.exp(2j*np.pi*np.arange(8)/8); bv = bg(xs)
        r = np.array([np.array(Bf(x, bg.lam, *[b[j] for b in bv]), dtype=complex) for j, x in enumerate(xs)])
        print('  circle |r - r_h| = 0.1 r_h: max |BG| = %.2e' % np.abs(r).max())
    if cmd == 'validate':
        g3, rh, lam, xre, xim = map(float, sys.argv[2:7]); Cf, Bf = getCB(g3)
        rc, kh, kc = horizons(rh, lam); bgf = lambda x: bg_sds(x, rh, lam)
        from sds_modes_c import match_c
        name = tdep_name(g3)
        f1 = lambda x: match_c(name, rh, lam, x*kh); f2 = lambda x: match_qr(Cf, rh, rc, lam, x*kh, bgf)
        x0 = complex(xre, xim)
        x, res = find(f1, x0); print('%-14s x = %.7f%+.7fi  residual %.2e  depth %.1e  (%.0f s)' % ('series at r_c', x.real, x.imag, res, depth(f1, x), time.time() - T0), flush=True)
        Dt = Det(Cf, rh, rc, lam, bgf, kh); x, rel = muller(Dt, x0)
        print('%-14s x = %.7f%+.7fi  |D|/|D0| %.1e, residual of the series condition there %.2e  (%.0f s)' % ('inward QR', x.real, x.imag, rel, f1(x), time.time() - T0), flush=True)
    if cmd == 'mode':
        D, L = converged(sys.argv[2]); e = L[int(sys.argv[3])]; x0 = complex(float(sys.argv[4]), float(sys.argv[5]))
        bg = BGnum(D, e); Cf, Bf = getCB(bg.g3, bg.g1)
        f = lambda x: match_qr(Cf, bg.rh, bg.rc, bg.lam, x*bg.kh, bg)
        print('g3 = %.4f, lambda = %.8f, chi = %.5f (chi r_h = %.4f), r_h = %.4f, r_c = %.6f, kappa_h = %.6f, background series radius %.3f r_h'
              % (bg.g3, bg.lam, e['chi'], e['chi']*bg.rh, bg.rh, bg.rc, bg.kh, bg.rconv/bg.rh), flush=True)
        Dt = Det(Cf, bg.rh, bg.rc, bg.lam, bg, bg.kh); x, rel = muller(Dt, x0); res = f(x)
        print('x = %.7f%+.7fi  |D|/|D0| %.1e, singular-value residual %.2e, depth %.1e  (%.0f s)' % (x.real, x.imag, rel, res, depth(f, x), time.time() - T0), flush=True)
        r2, svh = match_qr(Cf, bg.rh, bg.rc, bg.lam, x*bg.kh, bg, retsv=True)
        print('horizon series: six smallest singular values / largest %s (four regular solutions: gap after the fourth)'
              % ' '.join('%.1e' % v for v in svh[::-1]), flush=True)
    if cmd == 'track':
        fn = sys.argv[2]; x = complex(float(sys.argv[3]), float(sys.argv[4])); i0, i1, st = map(int, sys.argv[5:8]); TAG = sys.argv[8]
        D, L = converged(fn); out = []; xprev = None
        for i in range(i0, min(i1, len(L)), st):
            e = L[i]; bg = BGnum(D, e); Cf, Bf = getCB(bg.g3, bg.g1)
            f = lambda y: match_qr(Cf, bg.rh, bg.rc, bg.lam, y*bg.kh, bg)
            xg = x if xprev is None else x + (x - xprev)*0.5
            Dt = Det(Cf, bg.rh, bg.rc, bg.lam, bg, bg.kh); xn, rel = muller(Dt, xg); res = f(xn); dp = depth(f, xn)
            out.append(dict(i=i, g3=bg.g3, lam=bg.lam, chi=e['chi'], rh=bg.rh, kh=bg.kh, x=xn, rel=rel, res=res, depth=dp))
            print('i = %3d: g3 = %.4f, lambda = %.6f, chi r_h = %+.4f: x = %.7f%+.7fi  |D|/|D0| %.1e, residual %.1e, depth %.1e  (%.0f s)'
                  % (i, bg.g3, bg.lam, e['chi']*bg.rh, xn.real, xn.imag, rel, res, dp, time.time() - T0), flush=True)
            pickle.dump(dict(fn=fn, track=out), open('bhB_mtrack_%s.pkl' % TAG, 'wb'))
            xprev, x = x, xn
