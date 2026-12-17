# === CCGG semiclassical vacua, draft V12 ===
# bh/bhB_finite.py
# Static black holes inside vacuum B at finite size, for any g3, started from the near-zone boost hair
# Paper:  Sec. 5.5 (the black hole inside vacuum B)
# Task:   V11-T5 (notes/V11_tasks.md)
# Method: Multiple shooting between the horizon series at r_h (ingoing frame) and at r_c (outgoing frame, converted to
#         the ingoing frame as in contL.py): K segments on a geometric grid, the states at the inner nodes are
#         unknowns, Levenberg-Marquardt on the relative jumps plus sigma(r_h) = 1 (Jacobian by grouped finite
#         differences). The nine static
#         equations taken from the Maple derivation (BG of ../tdep/tdep_derive_general.txt, CCGG: c1 = g3/2,
#         c2 = c3 = 0), so that any g1, g3 can be used. The initial guess is Schwarzschild-de Sitter with the Hubble
#         rate and torsion of B (bh/guess.pkl) whose connection near the black hole is boosted, without the frame, by
#         the rapidity delta(r) = beta_h(r) - beta0 r, where beta_h = (beta0 r_h/C1) t^2 2F1(a, b; 1; 1 - t),
#         t = r_h/r, is the horizon-regular boost hair of the small-hole limit (bhB_nearzone.mpl), C1 =
#         2/(Gamma(a) Gamma(b)), a, b = 2 -+ sqrt(2 + 4 Mp^2/g3). Single shooting (contL.py) fails here: over
#         r_c/r_h ~ 30 the torsion modes grow like powers of r and amplify any error of the guess by 1e3-1e4.
#         Output: hair chi = a2(r_h) - a2_LC(r_h) (ingoing frame; a2_LC = 0 in this frame) against the near-zone
#         prediction chi = 2 Gamma(a) Gamma(b) beta0/g3.
#         check: the Maple equations against the V10 SymPy equations (ef_EL_lam.pkl) at g1 = 7/3, g3 = 5/7.
# Run:    python3 bhB_finite.py check
#         python3 bhB_finite.py solve G1 G3 LAM RH [NFEV] [TAG]     -> bhB_fin_<TAG>.pkl
#         python3 bhB_finite.py profile G1 G3 LAM RH CHI1 CHI2 NCHI TAG  -> bhB_prof_<TAG>.pkl (residual against fixed hair;
#         BHB_LAMFREE=1: lambda solved for, i.e. the branch lambda(chi); BHB_PSTART=<pkl>: continue a profile)
#         BHB_PSTART=<prof pkl> python3 bhB_finite.py g3track G1 RH CHI G3A G3B NSTEPS TAG  -> bhB_g3t_<TAG>.pkl
#         (continuation in g3 at fixed r_h and hair, lambda solved for)
#         BHB_PSTART=<pkl> python3 bhB_finite.py branch chi|g3 G1 RH P1 DP DPMAX TAG [STOPLAM]  -> bhB_br_<TAG>.pkl
#         (adaptive continuation in the hair or in g3 with secant predictor and step halving, lambda solved for)
#         Environment: BHB_N (series order, default 20), BHB_RHO (circle radius / r_h, default 0.25), BHB_HAIR (factor
#         of the hair in the guess, default 1), BHB_FITPH=1 (fit the horizon data to the guess first),
#         BHB_SDS=1 (validation: de Sitter instead of B, must give Schwarzschild-de Sitter), BHB_RTOL, BHB_FDH, BHB_CENTRAL=1, BHB_METHOD=gn (Gauss-Newton with line search instead of LM)
#         (integration tolerance, relative FD step; the hair is a soft direction, sigma_min ~ 1e-7, see notes/T5_bhB.md),
#         BHB_START=<pkl> (restart from a stored state with the same r_h and lambda). (from code/bh/)
import sys, os, time, pickle
import numpy as np, sympy as sp, mpmath as mp
sys.path.insert(0, '../bh'); sys.path.insert(0, '../tdep')
import bhL
from scipy.optimize import least_squares, brentq

# ---------------------------------------------------------------------------------------------------------------
# static equations from the Maple derivation
# ---------------------------------------------------------------------------------------------------------------
def maple_res(G1, G3):
    import tdep_from_maple_general as TG
    BG, _ = TG.read('../tdep/tdep_derive_general.txt')
    r = sp.Symbol('r'); lam = sp.Symbol('lam')
    fn = [sp.Function(n)(r) for n in ('h0', 's0', 'a10', 'a20', 'P0', 'Q0')]
    Y = sp.symbols('y0:6'); Y1 = sp.symbols('yp0:6'); Y2 = sp.symbols('ypp0:6')
    sub = {sp.Symbol('g1'): sp.nsimplify(G1), sp.Symbol('c1'): sp.nsimplify(G3)/2, sp.Symbol('c2'): 0, sp.Symbol('c3'): 0}
    out = []
    for nm in ('E00', 'E01', 'E10', 'E11', 'rho', 'a1', 'a2', 'P', 'Q'):
        ex = BG[nm].subs(sub)
        ex = ex.subs({sp.Derivative(f, (r, 2)): s for f, s in zip(fn, Y2)}).subs({sp.Derivative(f, r): s for f, s in zip(fn, Y1)})
        ex = ex.subs({f: s for f, s in zip(fn, Y)})
        out.append(ex)
    f = sp.lambdify([r, Y, Y1, Y2, lam], out, 'numpy', cse=True)
    return f

def use_couplings(G1, G3):
    f = maple_res(G1, G3)
    bhL.RES = lambda rr, y, yp, ypp: f(rr, y, yp, ypp, bhL.LAM[0])
    bhL.G1, bhL.G3 = G1, G3

def vacB(G1, G3, lam):
    kap = (3*(4 + G3)**2 - 64*G1*lam)/(48*G1*G3); H = np.sqrt(kap)
    Hw = -H/2 + np.sqrt(H**2/4 + (4 + G3)/(8*G1)); return H, Hw, Hw - H

# ---------------------------------------------------------------------------------------------------------------
# near-zone boost hair
# ---------------------------------------------------------------------------------------------------------------
def hair_consts(G3):
    nu = mp.sqrt(2 + 4/mp.mpf(G3)); a, b = 2 - nu, 2 + nu
    C1 = 2/(mp.gamma(a)*mp.gamma(b)); return a, b, C1

def beta_h(r, rh, beta0, G3):
    """horizon-regular boost rapidity and its r-derivative (r may be complex)"""
    a, b, C1 = hair_consts(G3); K = beta0*rh/C1; t = rh/r
    u = mp.hyp2f1(a, b, 1, 1 - t); up = -a*b*mp.hyp2f1(a + 1, b + 1, 2, 1 - t)
    bt = K*t**2*u; dbt = K*(2*t*u + t**2*up)*(-t**2/rh)
    return bt, dbt

def taylor_fft(fun, x0, rho, N, K=64):
    w = np.exp(2j*np.pi*np.arange(K)/K)
    vals = np.array([[complex(v) for v in fun(x0 + rho*wk)] for wk in w])      # K x 6
    c = np.fft.fft(vals, axis=0)/K
    return c[:N + 1].T.real                                                      # 6 x (N+1), scaled coefficients

def guess_h(rh, rho, N, H, beta0, M, G3, hair=1.0):
    # Schwarzschild-de Sitter with the Hubble rate of B, its connection boosted (frame unchanged) by the rapidity
    # hair*beta_h(r). A boost of the connection alone leaves every g1 term invariant (R transforms covariantly), so the
    # guess fails only in the O(1) terms; the SdS+B formula of V10 is not a pure boost (it lacks the beta M terms).
    g = bhL._gf['in']
    def fun(x):
        hh = bhL._hf(x, H, 0, M)
        A1 = g['a1'](x, H, 0, M); A2 = g['a2'](x, H, 0, M); P_ = g['P'](x, H, 0, M); Q_ = g['Q'](x, H, 0, M)
        bt, dbt = beta_h(x, rh, beta0, G3)
        d = hair*bt; dd = hair*dbt
        ch, sh = mp.cosh(d), mp.sinh(d)
        return [hh, 1, A1, A2 - dd, P_*ch - Q_*sh, Q_*ch - P_*sh]
    return taylor_fft(fun, rh, rho, N)

def series_homotopy(ser, d0, d1, fixed, steps=10, tol=1e-9):
    """regular series with the fixed data of d1, reached from the converged series of d0 by moving the fixed data in
    steps (the local Newton of bhL.Series does not converge from a guess with strong hair)"""
    d, err = ser.solve(d0, fixed); s = 0.0; ds = 1.0/steps
    while s < 1 and ds > 1e-4:
        s1 = min(1.0, s + ds); dt = d.copy()
        for (f_, n) in fixed: dt[f_, n] = (1 - s1)*d0[f_, n] + s1*d1[f_, n]
        dn, errn = ser.solve(dt, fixed)
        if errn < tol: d, err, s = dn, errn, s1; ds = min(2*ds, 0.1)
        else: ds /= 2
    return d, err, s

def guess_c(rc, rho, N, H, beta0, M):
    g = bhL._gf['out']
    def fun(x):
        return [bhL._hf(x, H, beta0, M), -1, g['a1'](x, H, beta0, M), g['a2'](x, H, beta0, M), g['P'](x, H, beta0, M), g['Q'](x, H, beta0, M)]
    return taylor_fft(fun, rc, rho, N)


# ---------------------------------------------------------------------------------------------------------------
# multiple shooting between the horizons
# ---------------------------------------------------------------------------------------------------------------
from scipy.integrate import solve_ivp
from scipy.sparse import lil_matrix
# free series data (function index, order): at the black-hole horizon sigma_1, a1_0, a2_0 (the hair), Q_1 (the chart
# sigma_1, a1_1, a2_1, Q_1 of contL.py folds before strong hair is reached); at the cosmological horizon as contL.py
PH = [(1, 1), (2, 0), (3, 0), (5, 1)]; PC = [(0, 1), (3, 1), (2, 1), (4, 0)]
FAIL = 1e3
RTOL = float(os.environ.get('BHB_RTOL', '1e-11'))     # segment integration tolerance
FDH = float(os.environ.get('BHB_FDH', '1e-7'))        # relative finite-difference step of the Jacobian
CENTRAL = os.environ.get('BHB_CENTRAL', '0') == '1'   # central differences
class MShoot:
    """Unknowns z = (ph[4], r_c, pc[4], Y_1 .. Y_{K-1}); nodes r_0 = r_h + 0.2 rho_h < r_1 < ... < r_{K-1} (geometric),
    r_K = r_c - 0.2 rho_c. Residual: the state integrated over each segment minus the state at the next node (ten each,
    the first from the horizon series; on the last segment the cosmological series is integrated inward in the
    outgoing frame and then converted to the ingoing frame), plus
    sigma(r_h) - 1. The ten components include the constraint directions, so the system is consistent but
    overdetermined; least squares."""
    def __init__(s, rh, rho_h, rho_c, N, K, dh, dc, rc0):
        s.rh, s.rho_h, s.rho_c, s.N, s.K = rh, rho_h, rho_c, N, K
        s.ra = rh + 0.2*rho_h; rb0 = rc0 - 0.2*rho_c; s.rc0 = rc0
        s.nodes = s.ra*(rb0/s.ra)**(np.arange(K)/K)
        s.dh, s.dc = dh.copy(), dc.copy(); s.segc = {}; s.w = None
        s.tol = 1e-8*max(1.0, (0.1/rh)**3)   # residual scale of the horizon series ~ r_h^-3 below r_h ~ 0.1 (floor ~1e-13 rel.)
        s.dh_ref = dh.copy()
    def Sh(s, ph):
        ser = bhL.Series(s.rh, s.rho_h, s.N)
        for start in (s.dh, s.dh_ref):          # last solution first, then the reference (keeps R a function of z)
            d = start.copy(); d[0, 0] = 0
            for (f_, n), v in zip(PH, ph): d[f_, n] = v
            d, err = ser.solve(d, [(0, 0)] + PH, tol=s.tol/20)
            if err <= s.tol: break
        if err > s.tol: raise RuntimeError('h-series %g' % err)
        s.dh = d; return bhL.series_state(ser, d, s.ra).real, d[1, 0]
    def Sc(s, rc, pc):
        ser = bhL.Series(rc, s.rho_c, s.dc.shape[1] - 1); d = s.dc.copy(); d[0, 0] = 0     # own order (s.N may change, rescale_series)
        for (f_, n), v in zip(PC, pc): d[f_, n] = v
        d, err = ser.solve(d, [(0, 0)] + PC)
        if err > 1e-8: raise RuntimeError('c-series %g' % err)
        s.dc = d; rb = rc - 0.2*s.rho_c
        return bhL.series_state(ser, d, rb).real, rb
    def seg(s, k, Y, r0, r1):
        key = (k, Y.tobytes(), r0, r1)
        if key in s.segc: return s.segc[key]
        cnt = [0]
        def f(x, y):
            cnt[0] += 1
            if cnt[0] > 400000: raise RuntimeError('ode: too many steps')
            return bhL.derivs(x, y)
        sol = solve_ivp(f, [r0, r1], Y, method='DOP853', rtol=RTOL, atol=RTOL*1e-2)
        if sol.status != 0: raise RuntimeError('ode')
        if len(s.segc) > 4000: s.segc.clear()
        s.segc[key] = sol.y[:, -1]; return sol.y[:, -1]
    def residual(s, z):
        K = s.K; out = np.full(10*K + 1, FAIL)
        try:
            Yh, sig0 = s.Sh(z[:4]); Yc, rb = s.Sc(z[4], z[5:9])
        except Exception:
            return out
        Ys = [Yh] + [z[9 + 10*j: 19 + 10*j] for j in range(K - 1)]
        for k in range(K - 1):
            try: out[10*k: 10*k + 10] = s.seg(k, np.ascontiguousarray(Ys[k]), s.nodes[k], s.nodes[k + 1]) - Ys[k + 1]
            except Exception: pass
        # last segment: the cosmological series inward in the outgoing frame (the ingoing-frame connection diverges
        # at r_c), then the frame conversion of App. numerics
        try: out[10*(K - 1): 10*K] = bhL.conv_out_to_in(s.seg(K - 1, np.ascontiguousarray(Yc), rb, s.nodes[K - 1])) - Ys[K - 1]
        except Exception: pass
        out[-1] = sig0 - 1.0
        return out if s.w is None else out/s.w
    def set_weights(s, z):
        """rows scaled by the size of the state at the node they compare (relative jumps)"""
        K = s.K; s.w = None; w = np.ones(10*K + 1)
        Ys = [z[9 + 10*j: 19 + 10*j] for j in range(K - 1)]
        for k in range(K):
            Y = Ys[k] if k < K - 1 else Ys[K - 2]
            w[10*k: 10*k + 10] = np.maximum(np.abs(Y), 1e-3*np.abs(Y).max())
        s.w = w
    def jac_dense(s, z):
        """finite-difference Jacobian; columns with disjoint row supports are perturbed together (segments that do not
        change are taken from the cache)"""
        if not hasattr(s, 'groups'):
            S = s.sparsity().tocsc(); rows = [set(S[:, j].nonzero()[0]) for j in range(S.shape[1])]; s.groups = []
            for j in range(S.shape[1]):
                for g in s.groups:
                    if not (g['rows'] & rows[j]): g['cols'].append(j); g['rows'] |= rows[j]; break
                else: s.groups.append({'cols': [j], 'rows': set(rows[j])})
            s.rows = rows
        R0 = s.residual(z); J = np.zeros((len(R0), len(z)))
        for g in s.groups:
            dz = np.zeros(len(z)); h = {}
            for j in g['cols']: h[j] = FDH*max(1.0, abs(z[j])); dz[j] = h[j]
            R1 = s.residual(z + dz)
            if CENTRAL: R2 = s.residual(z - dz)
            for j in g['cols']:
                rr = sorted(s.rows[j])
                J[rr, j] = (R1[rr] - R2[rr])/(2*h[j]) if CENTRAL else (R1[rr] - R0[rr])/h[j]
        s.residual(z)        # restore the series states of z
        return J
    def sparsity(s):
        K = s.K; S = lil_matrix((10*K + 1, 10*K - 1), dtype=int)
        col = lambda k: list(range(9 + 10*(k - 1), 19 + 10*(k - 1)))     # columns of Y_k, k = 1 .. K-1
        for i in range(10):
            for c in list(range(4)) + col(1): S[i, c] = 1
            for k in range(1, K - 1):
                for c in col(k) + col(k + 1): S[10*k + i, c] = 1
            for c in col(K - 1) + list(range(4, 9)): S[10*(K - 1) + i, c] = 1
        for c in range(4): S[10*K, c] = 1
        return S
    def z_guess(s, H, beta0, M, G3):
        """series data from s.dh, s.dc; interior nodes from a blend of the boosted SdS (near zone) and SdS plus the
        torsion of B (far zone), weight 1/(1 + (r/r_x)^4), r_x = sqrt(r_h r_c)"""
        g = bhL._gf['in']; rc = s.rc0; rx = np.sqrt(s.rh*rc)
        b0n = getattr(s, 'b0near', beta0)
        def near(x):
            P_ = g['P'](x, H, 0, M); Q_ = g['Q'](x, H, 0, M); bt, dbt = beta_h(x, s.rh, b0n, G3)
            return [bhL._hf(x, H, 0, M), 1, g['a1'](x, H, 0, M), -dbt, P_*mp.cosh(bt) - Q_*mp.sinh(bt), Q_*mp.cosh(bt) - P_*mp.sinh(bt)]
        def far(x):
            return [bhL._hf(x, H, beta0, M), 1, g['a1'](x, H, beta0, M), g['a2'](x, H, beta0, M), g['P'](x, H, beta0, M), g['Q'](x, H, beta0, M)]
        def bl(x, i):
            w = 1/(1 + (x/rx)**4); return w*near(x)[i] + (1 - w)*far(x)[i]
        def state(r):
            v = [bl(mp.mpf(r), i) for i in range(6)]; dv = [mp.diff(lambda x: bl(x, i), mp.mpf(r)) for i in (0, 2, 4, 5)]
            return [float(mp.re(q)) for q in (v[0], dv[0], v[1], v[2], dv[1], v[3], v[4], dv[2], v[5], dv[3])]
        if os.environ.get('BHB_FITPH', '0') == '1':
            # horizon data fitted to the guess at the first node: the g1 terms do not fix the flat directions (boost,
            # Weyl), so first-order data taken from an approximate guess give O(1) errors there (sigma(r_h) = 0.86)
            Yt = np.array(state(s.ra)); sc = np.maximum(np.abs(Yt), 1e-2)
            def f(ph):
                try: Y, _ = s.Sh(ph)
                except Exception: return np.full(10, 1e3)
                return (Y - Yt)/sc
            ph0 = np.array([s.dh[f_, n] for (f_, n) in PH]); r0 = np.abs(f(ph0)).max()
            sol = least_squares(f, ph0, method='lm', x_scale='jac', max_nfev=300); s.Sh(sol.x)
            print('horizon data fitted to the guess at the first node: max rel. deviation %.2e -> %.2e, sigma(r_h) = %.5f'
                  % (r0, np.abs(sol.fun).max(), s.dh[1, 0]), flush=True)
        z = [s.dh[f_, n] for (f_, n) in PH] + [rc] + [s.dc[f_, n] for (f_, n) in PC]
        for r in s.nodes[1:]:
            z += state(r)
        return np.array(z, dtype=float)


def gauss_newton(resf, jacf, z0, maxit, report=None, log=print):
    """Gauss-Newton with the SVD of the column-scaled Jacobian and backtracking (the hair is a soft direction)"""
    z = z0.copy(); R = resf(z); n0 = np.linalg.norm(R)
    for it in range(maxit):
        nprev = n0
        J = jacf(z); c = np.maximum(np.linalg.norm(J, axis=0), 1e-30)
        U, S, Vt = np.linalg.svd(J/c, full_matrices=False); keep = S > 1e-12*S[0]
        dz = -(Vt[keep].T @ ((U[:, keep].T @ R)/S[keep]))/c
        acc = False
        for t in (1.0, 0.5, 0.25, 0.1, 0.05, 0.02, 0.01, 0.003, 0.001):
            Rn = resf(z + t*dz); nn = np.linalg.norm(Rn)
            if nn < n0:
                z, R, n0, acc = z + t*dz, Rn, nn, True
                if report: report(z, R)
                break
        log('  GN %d: step %.3g, |R|_2 = %.3e, max %.3e, sigma_min %.2e' % (it, t if acc else 0, n0, np.abs(R).max(), S[-1]))
        if not acc or np.abs(R).max() < 1e-10: break
        if np.abs(R).max() < 1e-8 and n0 > 0.5*nprev: break      # at the noise floor (1e-10 ... 1e-9): no more gain
    gauss_newton.nit = it + 1
    return z, R


def series_ratio(d):
    """geometric decay rate per order of the horizon Taylor coefficients (orders 4 ... N-4): the radius of convergence
    is rho_h/ratio. Along the branch the radius shrinks with the hair, about r_h/(1.07 + 3.0 |chi r_h|) at g3 = 10
    (the same function of chi r_h at r_h = 0.1 and 0.05), so the circle rho_h has to follow."""
    m = np.abs(d[:, 4:d.shape[1] - 3]).max(axis=0); n = np.arange(4, d.shape[1] - 3)
    return float(np.exp(np.polyfit(n, np.log(m), 1)[0]))


def remesh(ms, z):
    """move the shooting nodes to the geometric grid between r_h + 0.2 rho_h and the current r_c - 0.2 rho_c (the
    grid of MShoot.__init__); the states at the new nodes are taken from the current solution (segments integrated
    with dense output, the last one in the outgoing frame and converted). Needed when r_c has moved far from its
    value at the start of a continuation: the last segment grows long and the jumps there reach a floor."""
    K = ms.K; rc = z[4]; Yh, _ = ms.Sh(z[:4]); Yc, rb = ms.Sc(rc, z[5:9])
    Ys = [Yh] + [z[9 + 10*j: 19 + 10*j] for j in range(K - 1)]
    sols = [solve_ivp(bhL.derivs, [ms.nodes[k], ms.nodes[k + 1]], Ys[k], method='DOP853', rtol=RTOL, atol=RTOL*1e-2,
                      dense_output=True).sol for k in range(K - 1)]
    solc = solve_ivp(bhL.derivs, [rb, ms.nodes[K - 1]], Yc, method='DOP853', rtol=RTOL, atol=RTOL*1e-2, dense_output=True).sol
    new = ms.ra*(rb/ms.ra)**(np.arange(K)/K); new[0] = ms.nodes[0]
    def state(r):
        if r >= ms.nodes[K - 1]: return bhL.conv_out_to_in(solc(r))
        k = min(np.searchsorted(ms.nodes, r) - 1, K - 2); return sols[max(k, 0)](r)
    z = z.copy()
    for j in range(K - 1): z[9 + 10*j: 19 + 10*j] = state(new[j + 1])
    ms.nodes = new; ms.segc.clear(); ms.set_weights(z)
    return z


def node_shift(ms, rc):
    """largest relative distance of the nodes from the geometric grid that belongs to r_c"""
    rb = rc - 0.2*ms.rho_c; new = ms.ra*(rb/ms.ra)**(np.arange(ms.K)/ms.K)
    return float(np.max(np.abs(new[1:]/np.asarray(ms.nodes)[1:] - 1)))


def rescale_series(ms, z, rho_new, N_new):
    """re-expand the horizon series of ms on a circle rho_new with order N_new (coefficients scaled by
    (rho_new/rho)^n, the undetermined top three dropped, then solved again with the same horizon data); moves the
    first node to r_h + 0.2 rho_new. Returns the unknowns z with the order-one horizon data rescaled."""
    q = rho_new/ms.rho_h; d = np.zeros((6, N_new + 1)); nk = min(ms.dh.shape[1] - 3, N_new + 1)
    d[:, :nk] = ms.dh[:, :nk]*q**np.arange(nk); z = z.copy()
    for i, (f_, n) in enumerate(PH):
        z[i] *= q**n
    ms.rho_h, ms.N = rho_new, N_new; ms.ra = ms.rh + 0.2*rho_new; ms.nodes = np.array(ms.nodes, dtype=float).copy()
    ms.nodes[0] = ms.ra; ms.dh = d; ms.dh_ref = d.copy(); ms.segc.clear()
    ser = bhL.Series(ms.rh, rho_new, N_new); d0 = d.copy(); d0[0, 0] = 0
    for (f_, n), v in zip(PH, z[:4]): d0[f_, n] = v
    d1, err = ser.solve(d0, [(0, 0)] + PH, tol=ms.tol/20); ms.dh = d1; ms.dh_ref = d1.copy()
    return z, err


def continuation(ms, zr, p0, p1, dp, dpmax, mkfun, maxit, on_point, log=print, tolR=1e-6, dpmin=None, adapt=None, pred1=None):
    """Natural-parameter continuation of a converged solution zr (at parameter p0) toward p1. Secant predictor from the
    last two converged points; a failed step (|R|_2 > tolR) restores the series data of the last converged point and
    halves the step; quick convergence (<= 4 Gauss-Newton iterations) lets the step grow by 1.5 up to dpmax.
    mkfun(p) -> (resf, jacf, full) at parameter p; on_point(p, zr, R) records a converged point."""
    dpmin = dpmin if dpmin else abs(dp)/64
    hist = [(p0, zr.copy())]; saved = (ms.dh.copy(), ms.dc.copy()); p = p0; sgn = np.sign(p1 - p0); dp, dpmax = abs(dp), abs(dpmax)
    while sgn*(p1 - p) > 1e-12:
        pn = p + sgn*min(dp, abs(p1 - p))
        if len(hist) >= 2:
            (pa, za), (pb, zb) = hist[-2], hist[-1]; zg = zb + (zb - za)*(pn - pb)/(pb - pa)
        else:
            zg = hist[-1][1].copy() if pred1 is None else pred1(pn, hist[-1][0], hist[-1][1])
        resf, jacf, full = mkfun(pn)
        zn, R = gauss_newton(resf, jacf, zg, maxit, log=log); R2 = float(np.linalg.norm(R))
        if R2 < tolR:
            p = pn; hist.append((p, zn.copy())); ms.residual(full(zn)); saved = (ms.dh.copy(), ms.dc.copy())
            on_point(p, zn, R)
            if gauss_newton.nit <= 4: dp = min(1.5*dp, dpmax)
            if adapt is not None:
                za = adapt(p, zn)          # e.g. a new horizon circle: restart the secant history from this point
                if za is not None:
                    hist = [(p, za.copy())]; saved = (ms.dh.copy(), ms.dc.copy())
        else:
            ms.dh, ms.dc = saved[0].copy(), saved[1].copy(); ms.segc.clear(); dp /= 2
            log('  step to %.6g failed (|R|_2 = %.3e), step -> %.4g' % (pn, R2, dp))
            if dp < dpmin:
                log('  step below %.3g: stop' % dpmin); break
    return hist

# ---------------------------------------------------------------------------------------------------------------
if __name__ == '__main__':
    cmd = sys.argv[1]
    if cmd == 'check':
        rng = np.random.default_rng(1); f = maple_res(7/3, 5/7); worst = 0
        for trial in range(5):
            rr = rng.uniform(0.3, 2); y = rng.uniform(-1, 1.5, 6); yp = rng.uniform(-1, 1, 6); ypp = rng.uniform(-1, 1, 6)
            lam = rng.uniform(0, 0.6); bhL.LAM[0] = lam
            a = np.array(bhL._RES(rr, list(y), list(yp), list(ypp), lam), dtype=float)
            b = np.array(f(rr, list(y), list(yp), list(ypp), lam), dtype=float)
            print('  trial %d: ratio Maple/V10 per equation: %s' % (trial, ' '.join('%.12f' % q for q in b/a)))
        sys.exit()
    if cmd == 'solve':
        G1, G3, lam, rh = map(float, sys.argv[2:6])
        NFEV = int(sys.argv[6]) if len(sys.argv) > 6 else 60
        TAG = sys.argv[7] if len(sys.argv) > 7 else 'g%.3g_l%.3g_rh%.3g' % (G3, lam, rh)
        START = os.environ.get('BHB_START', '')
        use_couplings(G1, G3); bhL.LAM[0] = lam
        N = int(os.environ.get('BHB_N', '20')); RHOF = float(os.environ.get('BHB_RHO', '0.25')); K = int(os.environ.get('BHB_K', '16'))
        H, Hw, beta0 = vacB(G1, G3, lam)
        B0NEAR = None
        if os.environ.get('BHB_SDS', '0') == '1':
            # validation: torsion-free de Sitter instead of B, the solution must be Schwarzschild-de Sitter (chi = 0);
            # BHB_TESTHAIR = b puts the near-zone hair of a vacuum with beta0 = b into the guess (soft-direction test)
            H, beta0 = np.sqrt(lam/3), 0.0
            B0NEAR = float(os.environ.get('BHB_TESTHAIR', '0'))
            print('VALIDATION RUN: vacuum de Sitter (H = sqrt(lam/3)), expected Schwarzschild-de Sitter; hair in the guess %g' % B0NEAR)
        M = rh*(1 - H**2*rh**2)/2
        rc = brentq(lambda x: 1 - 2*M/x - H**2*x**2, rh*1.5, 1/H)
        a, b, C1 = hair_consts(G3); chi_nz = float(2*mp.gamma(a)*mp.gamma(b)*beta0/G3)
        print('g1 = %.6g, g3 = %.6g, lam = %.6g: B has H = %.6f, beta0 = %.6f, lam_c = %.6f' % (G1, G3, lam, H, beta0, 3*(4 + G3)/(16*G1)))
        print('r_h = %.4f, r_c(guess) = %.5f, hair rapidity at the horizon beta0 r_h/C1 = %.4f, chi(near zone) = %.5f; N = %d, rho = %.2f r_h, %d segments'
              % (rh, rc, float(beta0*rh/C1), chi_nz, N, RHOF, K), flush=True)
        rho_h, rho_c = RHOF*rh, 0.12
        T0 = time.time()
        if START:
            S0 = pickle.load(open(START, 'rb'))
            ms = MShoot(rh, rho_h, rho_c, N, K, S0['dh'], S0['dc'], S0['z'][4]); z0 = S0['z'].copy(); ms.nodes = S0['nodes']
            if abs(S0['rh'] - rh) > 1e-12 or abs(S0['lam'] - lam) > 1e-12:
                raise SystemExit('BHB_START must have the same r_h and lambda (continuation: use cont)')
        else:
            b0n = beta0 if B0NEAR is None else B0NEAR
            dh = guess_h(rh, rho_h, N, H, b0n, M, G3, 1.0); dc = guess_c(rc, rho_c, N, H, beta0, M)
            dh0 = guess_h(rh, rho_h, N, H, b0n, M, G3, 0.0); dh0[0, 0] = 0; dh[0, 0] = 0; dc[0, 0] = 0
            dh, err, sreach = series_homotopy(bhL.Series(rh, rho_h, N), dh0, dh, [(0, 0)] + PH, 20, 1e-9*(0.1/rh)**3)
            print('horizon series with the hair data: err %.1e, reached %.2f of the homotopy, a2(r_h) = %.5f  (%.0f s)'
                  % (err, sreach, dh[3, 0], time.time() - T0), flush=True)
            ms = MShoot(rh, rho_h, rho_c, N, K, dh, dc, rc); ms.b0near = b0n
            z0 = ms.z_guess(H, beta0, M, G3)
        best = [np.inf]
        def report(z, R):
            n = np.abs(R).max()
            if n < best[0]:
                best[0] = n
                print('   |F| = %.3e  r_c = %.6f  chi = a2(r_h) = %.6f  sigma(r_h) = %.6f  (%.0f s)'
                      % (n, z[4], ms.dh[3, 0], ms.dh[1, 0], time.time() - T0), flush=True)
                pickle.dump(dict(G1=G1, G3=G3, lam=lam, rh=rh, rho_h=rho_h, rho_c=rho_c, N=N, K=K, z=z.copy(), dh=ms.dh.copy(),
                                 dc=ms.dc.copy(), nodes=ms.nodes, F=n, H=H, beta0=beta0, chi_nz=chi_nz), open('bhB_fin_%s.pkl' % TAG, 'wb'))
        def fun(z):
            R = ms.residual(z); report(z, R); return R
        ms.set_weights(z0)
        R0 = ms.residual(z0); print('initial |F| (relative jumps) = %.3e, per segment: %s' % (np.abs(R0).max(), ' '.join('%.1e' % np.abs(R0[10*k:10*k + 10]).max() for k in range(K))), flush=True)
        if os.environ.get('BHB_METHOD', 'lm') == 'gn':
            # Gauss-Newton with SVD of the column-scaled Jacobian and backtracking: the hair is a soft direction
            # (sigma_min 1e-4 ... 1e-7), along which the damped LM steps stall although the residual lies along it
            z = z0.copy(); R = ms.residual(z); n0 = np.linalg.norm(R)
            for it in range(NFEV):
                J = ms.jac_dense(z); c = np.maximum(np.linalg.norm(J, axis=0), 1e-30)
                U, S, Vt = np.linalg.svd(J/c, full_matrices=False); keep = S > 1e-12*S[0]
                dz = -(Vt[keep].T @ ((U[:, keep].T @ R)/S[keep]))/c
                acc = False
                for t in (1.0, 0.5, 0.25, 0.1, 0.05, 0.02, 0.01, 0.003, 0.001):
                    Rn = ms.residual(z + t*dz); nn = np.linalg.norm(Rn)
                    if nn < n0: z, R, n0, acc = z + t*dz, Rn, nn, True; report(z, R); break
                print('  GN %d: step %.3g, |R|_2 = %.3e, max %.3e, sigma_min %.2e, chi = %.6f' % (it, t if acc else 0, n0,
                      np.abs(R).max(), S[-1], ms.dh[3, 0]), flush=True)
                if not acc or np.abs(R).max() < 1e-10: break
            print('least_squares: GN finished', flush=True)
        else:
            sol = least_squares(fun, z0, jac=ms.jac_dense, method='lm', x_scale='jac', xtol=1e-15, ftol=1e-15, gtol=1e-15,
                                max_nfev=NFEV)
            print('least_squares: %s' % sol.message, flush=True)
        D = pickle.load(open('bhB_fin_%s.pkl' % TAG, 'rb'))
        print('final |F| = %.3e: chi = a2(r_h) = %.6f (near zone %.6f, ratio %.4f), sigma(r_h) = %.6f, r_c = %.6f (1/H_B = %.6f)  (%.0f s)'
              % (D['F'], D['dh'][3, 0], chi_nz, D['dh'][3, 0]/chi_nz, D['dh'][1, 0], D['z'][4], 1/H, time.time() - T0))
    if cmd == 'profile':
        # r(chi): minimal residual with the hair a2(r_h) = chi held fixed, all other unknowns converged by Gauss-Newton;
        # a solution of the full problem is a zero of r. Steps chi from CHI1 to CHI2 (NCHI values), each solve started
        # from the previous one.
        G1, G3, lam, rh, chi1, chi2 = map(float, sys.argv[2:8]); nchi = int(sys.argv[8]); TAG = sys.argv[9]
        MAXIT = int(os.environ.get('BHB_MAXIT', '12'))
        use_couplings(G1, G3); bhL.LAM[0] = lam
        N = int(os.environ.get('BHB_N', '20')); RHOF = float(os.environ.get('BHB_RHO', '0.25')); K = int(os.environ.get('BHB_K', '16'))
        H, Hw, beta0 = vacB(G1, G3, lam)
        if os.environ.get('BHB_SDS', '0') == '1':
            H, beta0 = np.sqrt(lam/3), 0.0       # validation on the V10 hairy branch (de Sitter vacuum, hair fixed)
            print('VALIDATION: de Sitter vacuum (hairy branch of V10)')
        M = rh*(1 - H**2*rh**2)/2
        rc = brentq(lambda x: 1 - 2*M/x - H**2*x**2, rh*1.5, 1/H)
        a, b, C1 = hair_consts(G3); chi_nz = float(2*mp.gamma(a)*mp.gamma(b)*beta0/G3)
        print('profile: g1 = %.6g, g3 = %.6g, lam = %.6g, r_h = %.4f, B: H = %.6f, beta0 = %.6f, chi(near zone) = %.6f'
              % (G1, G3, lam, rh, H, beta0, chi_nz), flush=True)
        rho_h, rho_c = RHOF*rh, 0.12; T0 = time.time()
        dh = guess_h(rh, rho_h, N, H, beta0, M, G3, 1.0); dc = guess_c(rc, rho_c, N, H, beta0, M)
        dh0 = guess_h(rh, rho_h, N, H, beta0, M, G3, 0.0); dh0[0, 0] = 0; dh[0, 0] = 0; dc[0, 0] = 0
        dh, err, sreach = series_homotopy(bhL.Series(rh, rho_h, N), dh0, dh, [(0, 0)] + PH, 20, 1e-9*max(1.0, (0.1/rh)**3))
        ms = MShoot(rh, rho_h, rho_c, N, K, dh, dc, rc); z = ms.z_guess(H, beta0, M, G3); ms.set_weights(z)
        PSTART = os.environ.get('BHB_PSTART', '')
        if PSTART:
            # continue from the last converged point of an earlier profile (same couplings and r_h); weights as there
            P0 = pickle.load(open(PSTART, 'rb')); e0 = [e for e in P0['prof'] if e['R2'] < 1e-6][-1]
            ms = MShoot(rh, rho_h, rho_c, N, K, e0['dh'], e0['dc'], e0['z'][4]); ms.nodes = P0['nodes']
            z = e0['z'].copy(); ms.set_weights(P0['prof'][0]['z']); lam = e0['lam']; bhL.LAM[0] = lam
            print('continued from %s: chi = %.5f, lambda = %.8f' % (PSTART, e0['chi'], lam), flush=True)
        free = [i for i in range(len(z)) if i != 2]; out = []
        LFREE = os.environ.get('BHB_LAMFREE', '0') == '1'     # lambda as an additional unknown (codimension test)
        lamv = [bhL.LAM[0]]
        def setlam(l):
            if l != bhL.LAM[0]: bhL.LAM[0] = l; ms.segc.clear()
        for chi in np.linspace(chi1, chi2, nchi):
            z[2] = chi
            def full(zr, chi=chi):
                zz = np.empty(len(z)); zz[free] = zr[:len(free)]; zz[2] = chi
                if LFREE: setlam(zr[-1])
                return zz
            resf = lambda zr: ms.residual(full(zr))
            def jacf(zr):
                J = ms.jac_dense(full(zr))[:, free]
                if LFREE:
                    h = 1e-6; zp = zr.copy(); zp[-1] += h; zm = zr.copy(); zm[-1] -= h
                    col = (resf(zp) - resf(zm))/(2*h); resf(zr); J = np.column_stack([J, col])
                return J
            z0r = np.concatenate([z[free], [lamv[0]]]) if LFREE else z[free]
            zr, R = gauss_newton(resf, jacf, z0r, MAXIT, log=lambda m: print(m, flush=True))
            if LFREE: lamv[0] = zr[-1]; print('   lambda = %.8f' % zr[-1], flush=True)
            z = full(zr); ms.residual(z)
            out.append(dict(chi=chi, lam=bhL.LAM[0], R2=float(np.linalg.norm(R)), Rmax=float(np.abs(R).max()), z=z.copy(), dh=ms.dh.copy(), dc=ms.dc.copy()))
            print('chi = %.5f: min |R|_2 = %.4e, max %.3e, r_c = %.6f, sigma(r_h) = %.6f  (%.0f s)'
                  % (chi, out[-1]['R2'], out[-1]['Rmax'], z[4], ms.dh[1, 0], time.time() - T0), flush=True)
            pickle.dump(dict(G1=G1, G3=G3, lam=lam, rh=rh, chi_nz=chi_nz, nodes=ms.nodes, N=N, K=K, rho_h=rho_h, rho_c=rho_c, prof=out),
                        open('bhB_prof_%s.pkl' % TAG, 'wb'))
    if cmd == 'g3track':
        # continuation in g3 at fixed r_h and hair chi (lambda solved for), from the last converged point of a profile
        # (BHB_PSTART, required): follows the branch of black holes with B-like torsion to other torsion couplings
        G1, rh, chi, g3a, g3b = map(float, sys.argv[2:7]); nst = int(sys.argv[7]); TAG = sys.argv[8]
        MAXIT = int(os.environ.get('BHB_MAXIT', '20'))
        P0 = pickle.load(open(os.environ['BHB_PSTART'], 'rb')); e0 = [e for e in P0['prof'] if e['R2'] < 1e-6][-1]
        N, K, rho_h, rho_c = P0['N'], P0['K'], P0['rho_h'], P0['rho_c']
        use_couplings(G1, g3a); bhL.LAM[0] = e0['lam']
        ms = MShoot(rh, rho_h, rho_c, N, K, e0['dh'], e0['dc'], e0['z'][4]); ms.nodes = P0['nodes']
        z = e0['z'].copy(); z[2] = chi; ms.set_weights(P0['prof'][0]['z'])
        free = [i for i in range(len(z)) if i != 2]; out = []; T0 = time.time()
        print('g3track from %s (chi = %.5f, lambda = %.8f), hair fixed at %.5f, r_h = %.4f' % (os.environ['BHB_PSTART'], e0['chi'], e0['lam'], chi, rh), flush=True)
        def setlam(l):
            if l != bhL.LAM[0]: bhL.LAM[0] = l; ms.segc.clear()
        def full(zr):
            zz = np.empty(len(z)); zz[free] = zr[:len(free)]; zz[2] = chi; setlam(zr[-1]); return zz
        resf = lambda zr: ms.residual(full(zr))
        def jacf(zr):
            J = ms.jac_dense(full(zr))[:, free]
            h = 1e-6; zp = zr.copy(); zp[-1] += h; zm = zr.copy(); zm[-1] -= h
            col = (resf(zp) - resf(zm))/(2*h); resf(zr); return np.column_stack([J, col])
        zr = np.concatenate([z[free], [bhL.LAM[0]]])
        g3prev = g3a
        for g3 in np.linspace(g3a, g3b, nst):
            zr[-1] += 3*(g3 - g3prev)/(16*G1); g3prev = g3          # predictor: lambda - lambda_c kept
            use_couplings(G1, g3); ms.segc.clear(); bhL.LAM[0] = -1.0; setlam(zr[-1])
            zr, R = gauss_newton(resf, jacf, zr, MAXIT, log=lambda m: print(m, flush=True))
            zz = full(zr); ms.residual(zz); lam = zr[-1]
            H, Hw, b0 = vacB(G1, g3, lam); lamc = 3*(4 + g3)/(16*G1)
            out.append(dict(g3=g3, chi=chi, lam=lam, R2=float(np.linalg.norm(R)), z=zz.copy(), dh=ms.dh.copy(), dc=ms.dc.copy()))
            print('g3 = %.5f: lambda = %.8f (lambda_c = %.6f), |R|_2 = %.3e, r_c = %.6f, a2_out(r_c) = %+.6f (B: %+.6f), chi/beta0 = %.2f  (%.0f s)'
                  % (g3, lam, lamc, out[-1]['R2'], zz[4], ms.dc[3, 0], b0/(1 + H*zz[4]), chi/b0 if b0 else np.nan, time.time() - T0), flush=True)
            pickle.dump(dict(G1=G1, rh=rh, chi=chi, nodes=ms.nodes, N=N, K=K, rho_h=rho_h, rho_c=rho_c, track=out),
                        open('bhB_g3t_%s.pkl' % TAG, 'wb'))
            if out[-1]['R2'] > 1e-6: print('lost'); break
    if cmd == 'fromv10':
        # start at the sample coupling g3 = 5/7 from a converged point of the V10 hairy branch (r_h = 0.3, horizon
        # circle 0.4 r_h with N = 12, single matching at r_m = 1; bh/acc_all.pkl): horizon series re-expanded on
        # 0.25 r_h with N = 20, node states integrated from the horizon (r < r_m) and from the cosmological horizon
        # (r > r_m, outgoing frame, converted); then Gauss-Newton with the hair fixed and lambda free.
        G1 = float(sys.argv[2]); IDX = int(sys.argv[3]); TAG = sys.argv[4]; G3 = 5/7; rh, rm = 0.3, 1.0
        V = pickle.load(open('acc_all.pkl', 'rb'))['pts'][IDX]; lam = V['lam']
        use_couplings(G1, G3); bhL.LAM[0] = lam
        import branch as BR10
        u_s = BR10.sds(lam)[0]; rc = u_s[4] + V['w'][4]
        N = 20; K = int(os.environ.get('BHB_K', '16')); rho_c = 0.12
        ms = MShoot(rh, 0.4*rh, rho_c, V['dh'].shape[1] - 1, K, V['dh'], V['dc'], rc)
        z = np.zeros(9 + 10*(K - 1)); z[:4] = [V['dh'][f, n] for (f, n) in PH]; z[4] = rc; z[5:9] = [V['dc'][f, n] for (f, n) in PC]
        ms.dh = V['dh'].copy(); ms.dh_ref = V['dh'].copy()
        z, err = rescale_series(ms, z, 0.25*rh, N)
        ms.nodes = ms.ra*((rc - 0.2*rho_c)/ms.ra)**(np.arange(K)/K)
        Yh, _ = ms.Sh(z[:4]); Yc, rb = ms.Sc(rc, z[5:9])
        solh = solve_ivp(bhL.derivs, [ms.nodes[0], rm], Yh, method='DOP853', rtol=1e-12, atol=1e-14, dense_output=True).sol
        solc = solve_ivp(bhL.derivs, [rb, rm], Yc, method='DOP853', rtol=1e-12, atol=1e-14, dense_output=True).sol
        for j in range(K - 1):
            r = ms.nodes[j + 1]; z[9 + 10*j: 19 + 10*j] = solh(r) if r <= rm else bhL.conv_out_to_in(solc(r))
        ms.set_weights(z); free = [i for i in range(len(z)) if i != 2]; chi = z[2]
        print('from V10 point A = %+.3f: chi = %.5f, lambda = %.6f, r_c = %.5f (series error after re-expansion %.1e)'
              % (V['A'], chi, lam, rc, err), flush=True)
        def full(zr):
            zz = np.empty(len(z)); zz[free] = zr[:-1]; zz[2] = chi
            if zr[-1] != bhL.LAM[0]: bhL.LAM[0] = zr[-1]; ms.segc.clear()
            return zz
        resf = lambda zr: ms.residual(full(zr))
        def jacf(zr):
            J = ms.jac_dense(full(zr))[:, free]; h = 1e-6; zp = zr.copy(); zp[-1] += h; zm = zr.copy(); zm[-1] -= h
            col = (resf(zp) - resf(zm))/(2*h); resf(zr); return np.column_stack([J, col])
        zr = np.concatenate([z[free], [lam]]); print('initial |R|_2 = %.3e' % np.linalg.norm(resf(zr)), flush=True)
        zr, R = gauss_newton(resf, jacf, zr, int(os.environ.get('BHB_MAXIT', '15')), log=lambda m: print(m, flush=True))
        zz = full(zr); ms.residual(zz)
        out = [dict(g3=G3, chi=chi, lam=zr[-1], R2=float(np.linalg.norm(R)), Rmax=float(np.abs(R).max()), z=zz.copy(),
                    dh=ms.dh.copy(), dc=ms.dc.copy(), rho_h=ms.rho_h, N=ms.N, nodes=np.array(ms.nodes).copy())]
        print('chi = %.5f: lambda = %.8f (V10 %.6f), |R|_2 = %.3e, r_c = %.6f' % (chi, zr[-1], lam, out[0]['R2'], zz[4]), flush=True)
        pickle.dump(dict(G1=G1, G3=G3, rh=rh, nodes=ms.nodes, N=ms.N, K=K, rho_h=ms.rho_h, rho_c=rho_c, prof=out),
                    open('bhB_prof_%s.pkl' % TAG, 'wb'))
    if cmd == 'branch':
        # adaptive continuation of the branch (lambda solved for) from the last converged point of a profile, g3 track
        # or branch file (BHB_PSTART, required), in the hair chi (PAR = chi, g3 fixed) or in g3 (PAR = g3, hair fixed);
        # stops at P1, when the step falls below DP/64, or (PAR = chi) when lambda < STOPLAM
        PAR = sys.argv[2]; G1, rh, p1, dp, dpmax = map(float, sys.argv[3:8]); TAG = sys.argv[8]
        STOPLAM = float(sys.argv[9]) if len(sys.argv) > 9 else -np.inf
        MAXIT = int(os.environ.get('BHB_MAXIT', '10'))
        P0 = pickle.load(open(os.environ['BHB_PSTART'], 'rb')); L0 = P0.get('prof', P0.get('track'))
        TOLR = float(os.environ.get('BHB_TOLR', '1e-6'))      # acceptance of a continuation step (|R|_2)
        e0 = [e for e in L0 if e['R2'] < max(1e-6, TOLR)][-1]; g3_0 = e0.get('g3', P0.get('G3'))
        N, K, rho_h, rho_c = e0.get('N', P0['N']), P0['K'], e0.get('rho_h', P0['rho_h']), P0['rho_c']
        G1 = e0.get('g1', P0.get('G1', G1))            # g1 of the start point (after a g1 continuation it differs)
        use_couplings(G1, g3_0); bhL.LAM[0] = e0['lam']
        ms = MShoot(rh, rho_h, rho_c, N, K, e0['dh'], e0['dc'], e0['z'][4]); ms.nodes = np.array(e0.get('nodes', P0['nodes']))
        z = e0['z'].copy(); chi0 = e0['chi']
        # row weights: from the first point of the start file (as in its run), or (BHB_REWEIGHT=1) from the start point
        # itself, when the solution has moved far (components that were small get noisy relative residuals)
        ms.set_weights(e0['z'] if os.environ.get('BHB_REWEIGHT', '0') == '1' else L0[0]['z'])
        QMAX = float(os.environ.get('BHB_QMAX', '0.6'))     # largest decay rate per order of the horizon series
        free = [i for i in range(len(z)) if i != 2]; out = []; T0 = time.time(); cur = dict(g3=g3_0, chi=chi0, g1=G1)

        print('branch in %s from %s (g3 = %.5f, chi = %.5f, lambda = %.8f), r_h = %.4f, to %s = %g'
              % (PAR, os.environ['BHB_PSTART'], g3_0, chi0, e0['lam'], rh, PAR, p1), flush=True)
        def setlam(l):
            if l != bhL.LAM[0]: bhL.LAM[0] = l; ms.segc.clear()
        def mkfun(p):
            if PAR == 'g3':
                use_couplings(cur['g1'], p); ms.segc.clear(); bhL.LAM[0] = -1.0; cur['g3'] = p
            elif PAR == 'g1':
                # scaling symmetry (g1, lambda, r) -> (g1 s^2, lambda/s^2, r s): raising g1 at fixed r_h is shrinking
                # the hole at fixed g1, r_h/sqrt(g1) -> r_h/sqrt(g1) / s
                if p != cur['g1']: use_couplings(p, cur['g3']); ms.segc.clear(); bhL.LAM[0] = -1.0; cur['g1'] = p
            else:
                cur['chi'] = p
            chi = cur['chi']
            def full(zr):
                zz = np.empty(len(z)); zz[free] = zr[:len(free)]; zz[2] = chi; setlam(zr[-1]); return zz
            resf = lambda zr: ms.residual(full(zr))
            def jacf(zr):
                J = ms.jac_dense(full(zr))[:, free]
                h = 1e-6; zp = zr.copy(); zp[-1] += h; zm = zr.copy(); zm[-1] -= h
                col = (resf(zp) - resf(zm))/(2*h); resf(zr); return np.column_stack([J, col])
            return resf, jacf, full
        class Stop(Exception): pass
        def on_point(p, zr, R):
            zz = mkfun(p)[2](zr); ms.residual(zz); lam = zr[-1]; g3 = cur['g3']; g1 = cur['g1']
            H, Hw, b0 = vacB(g1, g3, lam); lamc = 3*(4 + g3)/(16*g1)
            out.append(dict(g1=g1, g3=g3, chi=cur['chi'], lam=lam, R2=float(np.linalg.norm(R)), Rmax=float(np.abs(R).max()),
                            z=zz.copy(), dh=ms.dh.copy(), dc=ms.dc.copy(), rho_h=ms.rho_h, N=ms.N, nodes=np.array(ms.nodes).copy()))
            print('%s = %.6f: g1 = %.4f, g3 = %.5f, chi = %.5f, lambda = %.8f (lambda_c = %.6f), |R|_2 = %.3e, r_c = %.6f, a2_out(r_c) = %+.6f '
                  '(B: %+.6f), chi/beta0 = %.2f, chi r_h = %.4f  (%.0f s)'
                  % (PAR, p, g1, g3, cur['chi'], lam, lamc, out[-1]['R2'], zz[4], ms.dc[3, 0], b0/(1 + H*zz[4]),
                     cur['chi']/b0 if b0 else np.nan, cur['chi']*rh, time.time() - T0), flush=True)
            pickle.dump(dict(G1=g1, G3=g3, rh=rh, nodes=ms.nodes, N=ms.N, K=K, rho_h=ms.rho_h, rho_c=rho_c, prof=out),
                        open('bhB_br_%s.pkl' % TAG, 'wb'))
            if PAR == 'chi' and lam < STOPLAM: raise Stop
        def adapt(p, zr):
            # the horizon circle follows the shrinking radius of convergence (series_ratio)
            q = series_ratio(ms.dh); resf, jacf, full = mkfun(p)
            if node_shift(ms, zr[free.index(4)]) > float(os.environ.get('BHB_REMESH', '0.04')):
                zz = remesh(ms, full(zr)); zr2 = np.concatenate([zz[free], [zr[-1]]])
                print('  remesh to r_c = %.4f (|R|_2 before %.2e)' % (zz[4], np.linalg.norm(resf(zr2))), flush=True)
                zr2, R = gauss_newton(resf, jacf, zr2, MAXIT, log=lambda m: print(m, flush=True))
                if np.linalg.norm(R) > TOLR:
                    print('  remesh did not reconverge'); raise Stop
                return zr2
            if q <= QMAX: return None
            rho_new = ms.rho_h*0.42/q; N_new = max(ms.N, 24)
            znew, err = rescale_series(ms, full(zr), rho_new, N_new)
            zr2 = np.concatenate([znew[free], [zr[-1]]])
            print('  horizon series: ratio %.3f -> circle %.4f r_h, N = %d (series error %.1e, |R|_2 before %.2e)'
                  % (q, rho_new/rh, N_new, err, np.linalg.norm(resf(zr2))), flush=True)
            zr2, R = gauss_newton(resf, jacf, zr2, MAXIT, log=lambda m: print(m, flush=True))
            if np.linalg.norm(R) > max(1e-6, TOLR):
                print('  re-expansion did not reconverge'); raise Stop
            print('  ratio now %.3f' % series_ratio(ms.dh), flush=True)
            return zr2
        zr = np.concatenate([z[free], [bhL.LAM[0]]]); p0 = {'g3': g3_0, 'g1': G1}.get(PAR, chi0)
        try:
            za = adapt(p0, zr); zr = zr if za is None else za
            def pred1(pn, pl, zl):
                # first step without a secant: in g3, keep lambda_c - lambda (the cosmological series has no solution
                # for the old lambda once g3 has moved by ~1e-3: c-series error 1e-4)
                zg = zl.copy()
                if PAR == 'g3': zg[-1] += 3*(pn - pl)/(16*cur['g1'])
                if PAR == 'g1': zg[-1] *= pl/pn                     # lambda ~ 1/g1 (scaling)
                return zg
            continuation(ms, zr, p0, p1, dp, dpmax, mkfun, MAXIT, on_point, log=lambda m: print(m, flush=True), adapt=adapt,
                         tolR=TOLR, pred1=pred1)
        except Stop:
            print('lambda below %g: stop' % STOPLAM)
        print('done (%.0f s)' % (time.time() - T0), flush=True)
