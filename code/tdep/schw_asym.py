# === CCGG semiclassical vacua, draft V12 ===
# tdep/schw_asym.py
# Radial modes of asymptotically flat Schwarzschild with an exact condition at infinity (asymptotic series)
# Paper:  Sec. 7 (modified theory and CCGG plus the teleparallel term, radial stability of Schwarzschild), App. numerics
# Task:   V11-T9 (notes/V11_tasks.md): exact radiation condition for complex growth rates; box modes of the
#         finite-radius matching (schw_cplx_general.py, schw_cplx_track.py)
# Method: The linear radial system (nine equations for six functions, perturbations ~ exp(Omega v), ingoing
#         Eddington-Finkelstein time v) is first order in the ten components y = (h, h', s, a1, a1', a2, P, P', Q, Q')
#         after the six dynamical equations are solved for the highest derivatives. The three remaining equations
#         contain no highest derivative. They are constraints, C(r) y = 0, and the evolution preserves them
#         (d/dr (C y) = K C y, checked to 1e-11 for all couplings used). The physical solutions therefore form a
#         seven-dimensional space. For the expansion at infinity we eliminate (a1, a1', a2) with the constraints and
#         use the exact reduced system Z' = B(r, Omega) Z, Z = (h, h', s, P, P', Q, Q'). (The ten-dimensional matrix is
#         unbounded at large r when c3 != -2, through the constraint-violating directions; B is bounded and its leading
#         matrix has the correct exponents. Eliminating (h', a1, a2) instead also gives a bounded B, but with a
#         degenerate leading matrix (two exponents collapse to m^2 = 0). The eliminated block is singular at apparent
#         singular points, the outermost at |r| < max(4 r_h, 0.35/|Omega|), so the expansion circle RC and R are
#         chosen beyond 1.5/|Omega|; |Omega| < 0.003 is left to the real-axis method of schw_general.py.)
#         At r -> infinity B = B0 + B1/r + ... has an irregular singular point of rank one. B0 has the eigenvalues
#         -Omega +- k_j, k_j^2 = Omega^2 + m_j^2, of the three massive multiplets with a monopole (0+, 1b, 2b of flat
#         spacetime, checked for CCGG, the example point, T3, T57) and the eigenvalue 0 of the gauge solution. A
#         growing mode must contain none of the forbidden solutions exp((k_j - Omega) r) r^rho_j (principal root,
#         Re k_j > 0 for Re Omega > 0). This is the analytic continuation of "no Yukawa growth" from real Omega and the
#         radiation condition for frequencies above the masses.
#         The condition is imposed with the three ADJOINT solutions w' = -w B that pair with the forbidden ones: w Z
#         is constant for every solution Z and vanishes for the four allowed ones (it decays), so w_j Z = 0 is exact.
#         (1) B_m by FFT of B(1/z) on a circle |z| = 1/RC; (2) span of the three adjoint solutions at r = R from a
#         block (Riccati) series [I, Q(r)] in the eigenbasis of B0, Q = sum Q_n r^-n, each Q_n from a Sylvester
#         equation (after a diagonal balancing of B0), summed to the smallest term (error ~ exp(-gap R), gap =
#         min |lambda_F - lambda_N|); left and
#         right eigenvectors of B0 from the SVD of B0 - lambda; (3) the rows are lifted to the ten components (zero on
#         the eliminated ones, which gives the same pairing with every physical solution) and integrated inward from R
#         to the matching radius r_m = r_h + 2 with w' = -w A and QR renormalisation (inward the three are dominant,
#         so the span is stable; admixtures of the constraint rows mu C, which are exact adjoint solutions, pair to
#         zero with physical solutions); (4) regular solutions at the horizon (pivot circle 0.1 r_h, N = 24, as
#         schw_general.py), integrated outward to r_m; (5) residual = smallest singular value of the 3 x 3 matrix of
#         orthonormal bases of both spans (maps), and an analytic determinant (each span expressed in a fixed set of
#         three components) for Muller's method.
#         Validated on real modes: example point r_h = 2: 0.11323698; T3 r_h = 1.3: 0.05181618 (independent of R and
#         r_m; the finite-radius method gave the same to 1e-6).
# Run:    python3 schw_asym.py NAME RH root OMRE OMIM [R RM]        one root from a start value (Muller)
#         python3 schw_asym.py NAME RH cut OMRE IM0 IM1 N [R RM]    residual along Omega = OMRE + i Im
#         python3 schw_asym.py NAME RH real OM0 OM1 N [R RM]        residual and determinant on the real axis
#         python3 schw_asym.py NAME RH map RE0 RE1 IM0 IM1 NRE NIM TAG [R RM]  residual map + Muller from the minima
#                                                                   -> schw_asym_<NAME>_<TAG>.pkl
#         python3 schw_asym.py NAME RH track OMRE OMIM RH1 DRH TAG   follow a root from r_h = RH to RH1 in steps DRH
#                                                                   -> schw_asym_<NAME>_track_<TAG>.pkl
#         python3 schw_asym.py NAME RH hunt TAG [STEP [PART NPARTS]] Muller (at most 25 steps, confined to a disc of
#                                                                   radius 0.25) from all local minima of that map and
#                                                                   from every STEP-th grid point; PART of NPARTS
#                                                                   processes -> ..._<TAG>_hunt[PART].pkl
#         (from code/tdep/; NAME as in tdep_<NAME>.pkl, e.g. exgen (example point), ctele3, ctele57; R default (or 0) max(100, 25 r_h, 3/|Omega|), RM default r_h + 2)
import sys, os, time, pickle
import numpy as np
import scipy.linalg as sl
NAME = sys.argv[1]; os.environ['TDEP_EQ'] = NAME
sys.path.insert(0, '../tdep')
import tdep_cx; tdep_cx.RHO_F[0] = 0.1
from tdep_cx import pivot_c, muller, Cf
from tdep_num import bg_sds, solve_ivp, idx, HIGH, STATE

HI = [idx(k, n) for k, n in HIGH]; ST = [idx(k, n) for k, n in STATE]
CROWS = [1, 3, 6]                           # equations without highest derivatives (constraints)
FREE = [0, 1, 2, 6, 7, 8, 9]; DEP = [3, 4, 5]   # keep (h, h', s, P, P', Q, Q'), eliminate (a1, a1', a2)

# The coefficients are exactly quadratic in Omega, C = C0(r) + Omega C1(r) + Omega^2 C2(r) (checked to 1e-16). For
# real r they are tabulated once per r_h on Chebyshev segments uniform in log r (width 0.25, 20 nodes; the only
# singularity of the background is r = 0, so the interpolation error is below 1e-20) and evaluated by Chebyshev sums.
# This replaces the generated coefficient function (0.6 ms per call) in the integrations; complex r uses it directly.
DYN = [0, 2, 4, 5, 7, 8]                   # the six dynamical equations
NCH, DU = 20, 0.25
_tch = np.cos(np.pi*(np.arange(NCH) + 0.5)/NCH)                   # Chebyshev nodes of the first kind on [-1, 1]
_Tm = np.cos(np.outer(np.arange(NCH), np.arccos(_tch)))*2.0/NCH; _Tm[0] /= 2
_CH = {}
def _Cseg(rh, k):
    key = (rh, k)
    if key not in _CH:
        a, b = np.exp(k*DU), np.exp((k + 1)*DU); xs = 0.5*(a + b) + 0.5*(b - a)*_tch
        V = np.zeros((NCH, 3, 9, 18))
        for i, x in enumerate(xs):
            bv = bg_sds(x, rh)
            c0 = np.array(Cf(x, 0.0, 0.0, *bv), dtype=float); cp = np.array(Cf(x, 1.0, 0.0, *bv), dtype=float)
            cm = np.array(Cf(x, -1.0, 0.0, *bv), dtype=float)
            V[i] = (c0, 0.5*(cp - cm), 0.5*(cp + cm) - c0)
        _CH[key] = (a, b, np.tensordot(_Tm, V, axes=(1, 0)))         # Chebyshev coefficients
    return _CH[key]
def Ccoef(r, Om, rh):
    if isinstance(r, complex) or isinstance(r, np.complexfloating) or r <= 0:
        return np.array(Cf(r, Om, 0.0, *bg_sds(r, rh)), dtype=complex)
    k = int(np.floor(np.log(r)/DU)); a, b, cc = _Cseg(rh, k)
    t = (2*r - a - b)/(b - a); T = np.cos(np.arange(NCH)*np.arccos(min(1.0, max(-1.0, t))))
    C3 = np.tensordot(T, cc, axes=(0, 0))
    return C3[0] + Om*C3[1] + Om*Om*C3[2]

def Amat(r, Om, rh):
    """10 x 10 matrix of y' = A y: the six dynamical equations solved for the highest derivatives (the constraint
    rows carry none). Also returns the 3 x 10 constraint matrix."""
    C = Ccoef(r, Om, rh)
    Z = np.linalg.solve(C[DYN][:, HI], -C[DYN][:, ST])              # 6 x 10: h'', s', a1'', a2', P'', Q''
    A = np.zeros((10, 10), dtype=complex)
    A[0, 1] = 1; A[1] = Z[0]; A[2] = Z[1]; A[3, 4] = 1; A[4] = Z[2]; A[5] = Z[3]
    A[6, 7] = 1; A[7] = Z[4]; A[8, 9] = 1; A[9] = Z[5]
    return A, C[CROWS][:, ST]

def Bmat(r, Om, rh):
    """7 x 7 matrix of the reduced system Z' = B Z on the constraint surface, Z = y[FREE], y[DEP] = M Z."""
    A, C = Amat(r, Om, rh)
    M = -np.linalg.solve(C[:, DEP], C[:, FREE])
    T = np.zeros((10, 7), dtype=complex); T[FREE, range(7)] = 1; T[DEP] = M
    return A[FREE] @ T

def coeffs(Om, rh, RC, K=128, M=40):
    """B_m, m = 0..M-1, of B(r) = sum B_m r^-m, by FFT on the circle r = RC exp(-i theta)."""
    th = 2*np.pi*np.arange(K)/K; z = np.exp(1j*th)/RC
    V = np.array([Bmat(1/zz, Om, rh) for zz in z])                 # K x 7 x 7
    c = np.fft.fft(V, axis=0)/K                                    # c_m = B_m RC^-m
    return np.array([c[m]*RC**m for m in range(M)])

def adjoint_start(Om, rh, R, RC=None, info=False):
    """Rows spanning, at r = R, the three adjoint solutions that pair with the forbidden solutions
    exp((k_j - Omega) r). Block (Riccati) form: in the basis T0 = [V_F, N] of B0 (V_F the forbidden right
    eigenvectors, N a basis of the complementary invariant subspace) the rows are [I, Q(r)] up to a 3 x 3 factor,
    Q' = -B_FN - Q B_NN + B_FF Q + Q B_NF Q, Q = sum_n Q_n r^-n, with Lambda_F Q_n - Q_n B0_NN = (known)."""
    RC = RC if RC is not None else max(10*rh, 20.0, 1.5/abs(Om))
    if RC > 0.5*R: raise RuntimeError('R = %.0f too small for RC = %.0f' % (R, RC))
    Bm = coeffs(Om, rh, RC); n7 = Bm.shape[1]
    # diagonal balancing of B0 (its entries grow like 1/|Omega|): Z = D Zb, Bb_m = D^-1 B_m D
    dsc = sl.matrix_balance(Bm[0], permute=False, separate=True)[1][0]
    Bm = Bm*dsc[None, None, :]/dsc[None, :, None]; B0 = Bm[0]
    ev = np.linalg.eigvals(B0)
    # forbidden: the member of each massive pair (lambda + lambda' = -2 Omega) with Re(lambda + Omega) > 0, i.e.
    # Re k > 0; the neutral (gauge) eigenvalue is the one with the smallest |lambda|
    neut = np.argsort(np.abs(ev))[:1]; mas = [i for i in range(n7) if i not in neut]
    forb = [i for i in mas if (ev[i] + Om).real > 0]
    if len(forb) != 3: raise RuntimeError('forbidden exponents not identified: %s' % ev)
    forb = sorted(forb, key=lambda i: -ev[i].real)
    VF = []; UF = []
    for i in forb:                                                 # eigenvectors from the SVD of B0 - lambda
        Us, ss, Vh = np.linalg.svd(B0 - ev[i]*np.eye(n7)); VF.append(Vh[-1].conj()); UF.append(Us[:, -1].conj())
    VF = np.array(VF).T; UF = np.array(UF)
    Nb = sl.null_space(UF)                                         # invariant complement under B0
    T0 = np.hstack([VF, Nb]); T0i = np.linalg.inv(T0)
    Bh = np.array([T0i @ Bm[m] @ T0 for m in range(len(Bm))])
    FF = Bh[:, :3, :3]; FN = Bh[:, :3, 3:]; NF = Bh[:, 3:, :3]; NN = Bh[:, 3:, 3:]
    LF = FF[0]; N0 = NN[0]
    Q = [np.zeros((3, n7 - 3), dtype=complex)]; terms = [0.0]
    for n in range(1, len(Bm)):
        rhs = -(n - 1)*Q[n - 1] + FN[n]
        for k in range(1, n):
            rhs = rhs + Q[k] @ NN[n - k] - FF[n - k] @ Q[k]
        for k in range(1, n):
            for l in range(1, n - k):
                m = n - k - l
                if m >= 1: rhs = rhs - Q[k] @ NF[m] @ Q[l]
        Q.append(sl.solve_sylvester(LF, -N0, rhs))
        terms.append(np.abs(Q[n]).max()/R**n)
        if n > 4 and terms[n] > terms[n - 1]: break                # smallest term passed
    nt = int(np.argmin(terms[1:-1])) + 1 if len(terms) > 3 else len(terms) - 1
    QR_ = sum(Q[j]/R**j for j in range(1, nt + 1))
    W7 = (np.hstack([np.eye(3), QR_]) @ T0i)/dsc[None, :]          # rows in the components Z (undo balancing)
    W = np.zeros((3, 10), dtype=complex); W[:, FREE] = W7           # lifted: same pairing with physical y
    gap = min(abs(ev[i] - ev[j]) for i in forb for j in range(n7) if j not in forb)
    meta = dict(lam=ev[forb], nterms=nt, err=terms[nt], gap=gap)
    if info: return W, meta, ev
    return W, meta

def inward(Om, rh, W, R, rm, chunk=4.0):
    """Integrate the rows of W (w' = -w A, ten components) from R to rm in chunks with QR renormalisation."""
    f = lambda r, y: (-(y.reshape(3, 10)) @ Amat(r, Om, rh)[0]).ravel()
    n = max(1, int(np.ceil((R - rm)/chunk))); Wc = W/np.linalg.norm(W, axis=1)[:, None]
    for k in range(n):
        a = R - (R - rm)*k/n; b = R - (R - rm)*(k + 1)/n
        sol = solve_ivp(f, [a, b], Wc.ravel(), method='DOP853', rtol=1e-11, atol=1e-30)
        Wc = sol.y[:, -1].reshape(3, 10)
        Wc = np.linalg.qr(Wc.T)[0].T                               # orthonormal rows spanning the same space
    return Wc

def regular(Om, rh, rm):
    """The three regular solutions at the horizon (pivot basis, analytic in Omega), integrated to rm (ten
    components)."""
    bgf = lambda x: bg_sds(x, rh)
    Bp, r0 = pivot_c(rh, Om, 0.0, bgf)
    f = lambda r, y: (Amat(r, Om, rh)[0] @ y.reshape(10, 3)).ravel()
    sol = solve_ivp(f, [r0, rm], Bp.ravel().astype(complex), method='DOP853', rtol=1e-11, atol=1e-30)
    return sol.y[:, -1].reshape(10, 3)

KSET = {}
def evaluate(Om, rh, R=None, rm=None, key=None):
    """Residual and (if key is given) analytic determinant at Omega. key names a search; its fixed component sets
    for the analytic normalisation of both spans are chosen at its first call."""
    rm = rm if rm is not None else rh + 2.0
    if abs(Om) < 0.003: raise RuntimeError('|Omega| < 0.003: use the real-axis method')
    R = R if R is not None else max(100.0, 25*rh, 3.0/abs(Om))
    W0, meta = adjoint_start(Om, rh, R)
    W = inward(Om, rh, W0, R, rm); Y = regular(Om, rh, rm)
    # residual from orthonormal bases of both spans: the pivot basis has poles in Omega (where one regular solution
    # has vanishing pivot coefficients all three columns become parallel), and a residual built from its normalised
    # columns showed a spurious dip there (T3, r_h = 2.5, Omega = 0.18505)
    Mn = np.linalg.qr(W.T)[0].T @ np.linalg.qr(Y)[0]
    sv = np.linalg.svd(Mn, compute_uv=False); res = sv[-1]/sv[0]
    det = None
    if key is not None:
        if key not in KSET:
            KSET[key] = (sorted(sl.qr(W, pivoting=True)[2][:3]), sorted(sl.qr(Y.T, pivoting=True)[2][:3]))
        kw, ky = KSET[key]
        Wa = np.linalg.solve(W[:, kw], W); Ya = Y @ np.linalg.inv(Y[ky, :])
        det = np.linalg.det(Wa @ Ya)
    return res, det, meta

def muller_c(f, x0, x1, x2, tol=1e-11, maxit=40, center=None, rad=np.inf):
    """Muller's method (parabola through the last three points, nearest zero as the next point); stops early if an
    iterate leaves the disc |x - center| < rad or the half plane Re x > -0.2."""
    f0, f1, f2 = f(x0), f(x1), f(x2)
    for it in range(maxit):
        h1 = x1 - x0; h2 = x2 - x1; d1 = (f1 - f0)/h1; d2 = (f2 - f1)/h2; a = (d2 - d1)/(h2 + h1); b = a*h2 + d2; c = f2
        disc = np.sqrt(b*b - 4*a*c); den = b + disc if abs(b + disc) > abs(b - disc) else b - disc
        dx = -2*c/den; x3 = x2 + dx
        if (center is not None and abs(x3 - center) > rad) or x3.real < -0.2: return x3, it, False
        x0, x1, x2 = x1, x2, x3; f0, f1, f2 = f1, f2, f(x3)
        if abs(dx) < tol*max(1, abs(x3)): return x3, it, True
    return x2, maxit, False

def root(Om0, rh, R, rm, key='root', h=None, maxit=40, rad=np.inf):
    h = h if h is not None else 0.01*max(abs(Om0), 0.05)
    KSET.pop(key, None)
    fun = lambda w: evaluate(w, rh, R, rm, key)[1]
    Om, it, conv = muller_c(fun, Om0 - h, Om0 + h, Om0 + 1j*h, tol=1e-11, maxit=maxit, center=Om0, rad=rad)
    if not conv and (abs(Om - Om0) > rad or Om.real < -0.2): return Om, np.inf, None
    res, det, meta = evaluate(Om, rh, R, rm)
    return Om, res, meta

if __name__ == '__main__':
    rh = float(sys.argv[2]); cmd = sys.argv[3]; t0 = time.time()
    def tail(k):
        R = float(sys.argv[k]) if len(sys.argv) > k and float(sys.argv[k]) > 0 else None
        rm = float(sys.argv[k + 1]) if len(sys.argv) > k + 1 else rh + 2.0
        return R, rm
    if cmd == 'root':
        Om0 = complex(float(sys.argv[4]), float(sys.argv[5])); R, rm = tail(6)
        Om, res, meta = root(Om0, rh, R, rm)
        print('%s r_h=%.3f R=%s r_m=%.2f: Omega = %.8f %+.8fi (Omega/kappa_h = %.6f %+.6fi)  resid %.1e  '
              'series terms %s error %s  (%.0f s)' % (NAME, rh, R or 'auto', rm, Om.real, Om.imag, 2*rh*Om.real, 2*rh*Om.imag,
              res, meta['nterms'], '%.0e' % meta['err'], time.time() - t0), flush=True)
    elif cmd == 'cut':
        omre = float(sys.argv[4]); im0, im1 = float(sys.argv[5]), float(sys.argv[6]); n = int(sys.argv[7])
        R, rm = tail(8)
        for im in np.linspace(im0, im1, n):
            res, det, meta = evaluate(complex(omre, im), rh, R, rm)
            print('%s r_h=%.3f: Omega = %.4f %+.4fi  resid %.3e' % (NAME, rh, omre, im, res), flush=True)
    elif cmd == 'real':
        o0, o1, n = float(sys.argv[4]), float(sys.argv[5]), int(sys.argv[6]); R, rm = tail(7)
        for om in np.linspace(o0, o1, n):
            res, det, meta = evaluate(om, rh, R, rm, key='real')
            print('%s r_h=%.3f: Omega = %.6f  resid %.3e  det %+.4e %+.4ei' % (NAME, rh, om, res, det.real,
                  det.imag), flush=True)
    elif cmd == 'map':
        re0, re1, im0, im1 = map(float, sys.argv[4:8]); nre, nim = int(sys.argv[8]), int(sys.argv[9]); tag = sys.argv[10]
        R, rm = tail(11)
        res_ = np.linspace(re0, re1, nre); ims = np.linspace(im0, im1, nim); Vm = np.full((nim, nre), np.nan)
        for i, im in enumerate(ims):
            for j, re in enumerate(res_):
                try: Vm[i, j] = evaluate(complex(re, im), rh, R, rm)[0]
                except Exception as e: pass
            print('row Im = %.4f done (%.0f s)' % (im, time.time() - t0), flush=True)
            pickle.dump(dict(rh=rh, R=R, rm=rm, re=res_, im=ims, V=Vm), open('schw_asym_%s_%s.pkl' % (NAME, tag), 'wb'))
        L = np.log10(Vm); roots = []
        for i in range(nim):
            for j in range(nre):
                nb = L[max(0, i - 1):i + 2, max(0, j - 1):j + 2]
                if np.isfinite(L[i, j]) and L[i, j] <= np.nanmin(nb) and L[i, j] < np.nanmedian(L) - 1:
                    try:
                        Om, rr, meta = root(complex(res_[j], ims[i]), rh, R, rm, key='m%d_%d' % (i, j))
                        roots.append(dict(start=complex(res_[j], ims[i]), Omega=Om, resid=rr))
                        print('  min at %.3f%+.3fi -> Omega = %.7f %+.7fi  resid %.1e' % (res_[j], ims[i], Om.real,
                              Om.imag, rr), flush=True)
                    except Exception as e:
                        print('  min at %.3f%+.3fi: Muller failed (%s)' % (res_[j], ims[i], e), flush=True)
        pickle.dump(dict(rh=rh, R=R, rm=rm, re=res_, im=ims, V=Vm, roots=roots), open('schw_asym_%s_%s.pkl' % (NAME, tag), 'wb'))
        print('map done (%.0f s)' % (time.time() - t0))
    elif cmd == 'track':
        # follow a root in r_h: start OMRE + i OMIM at r_h = RH, steps DRH up to RH1; linear extrapolation of the last
        # two roots, confined Muller (first spacing 0.002, radius 0.1); stops when the root is lost
        Om0 = complex(float(sys.argv[4]), float(sys.argv[5])); rh1, drh, tag = float(sys.argv[6]), float(sys.argv[7]), sys.argv[8]
        out = []; prev = []; r = rh
        while (r - rh1)*np.sign(drh) <= 1e-9:
            g = Om0 if not prev else (prev[-1] if len(prev) < 2 else 2*prev[-1] - prev[-2])
            try:
                Om, rr, meta = root(g, r, None, None, key='t%.4f' % r, h=0.002, maxit=30, rad=0.1)
            except Exception as e:
                Om, rr = g, np.inf
            ok = rr < 1e-8
            out.append(dict(rh=r, Omega=Om, resid=rr, ok=ok))
            pickle.dump(out, open('schw_asym_%s_track_%s.pkl' % (NAME, tag), 'wb'))
            print('%s %s r_h=%.3f  Omega = %.8f %+.8fi  resid %.1e %s  (%.0f s)' % (NAME, tag, r, Om.real, Om.imag, rr,
                  'ok' if ok else 'LOST', time.time() - t0), flush=True)
            if not ok: break
            prev.append(Om); r += drh
    elif cmd == 'hunt':
        # Muller from every local minimum of a stored map and from a lattice of starts (every STEP-th grid point);
        # the residual is too flat to show the modes as deep minima, the determinant is analytic, so Muller finds them
        tag = sys.argv[4]; step = int(sys.argv[5]) if len(sys.argv) > 5 else 3
        part, nparts = (int(sys.argv[6]), int(sys.argv[7])) if len(sys.argv) > 7 else (0, 1)
        D = pickle.load(open('schw_asym_%s_%s.pkl' % (NAME, tag), 'rb')); L = np.log10(D['V']); re_, im_ = D['re'], D['im']
        starts = []
        for i in range(L.shape[0]):
            for j in range(L.shape[1]):
                nb = L[max(0, i - 1):i + 2, max(0, j - 1):j + 2]
                if np.isfinite(L[i, j]) and L[i, j] <= np.nanmin(nb): starts.append(complex(re_[j], im_[i]))
        nmin = len(starts)
        starts += [complex(re_[j], im_[i]) for i in range(0, L.shape[0], step) for j in range(step//2, L.shape[1], step)]
        starts = starts[part::nparts]; out = 'schw_asym_%s_%s_hunt%s_s%d.pkl' % (NAME, tag, '' if nparts == 1 else '%d' % part, step)
        print('%s r_h=%.3f hunt %s part %d/%d: %d starts (%d local minima in the map)' % (NAME, rh, tag, part, nparts,
              len(starts), nmin), flush=True)
        found = []
        for k, s0 in enumerate(starts):
            try:
                Om, rr, meta = root(s0, rh, None, None, key='h%d' % k, maxit=25, rad=0.25)
                if meta is None:
                    print('  start %.3f%+.3fi: left the disc (last %.4f%+.4fi)' % (s0.real, s0.imag, Om.real, Om.imag), flush=True)
                    continue
            except Exception as e:
                print('  start %.3f%+.3fi: failed (%s)' % (s0.real, s0.imag, str(e)[:60]), flush=True); continue
            ok = rr < 1e-8
            new = ok and all(abs(Om - f['Omega']) > 1e-6 for f in found)
            if new: found.append(dict(Omega=Om, resid=rr, start=s0))
            print('  start %.3f%+.3fi -> Omega = %.8f %+.8fi  resid %.1e %s' % (s0.real, s0.imag, Om.real, Om.imag, rr,
                  'NEW' if new else ('' if ok else 'not converged')), flush=True)
            pickle.dump(dict(rh=rh, tag=tag, roots=found, part=part, nparts=nparts), open(out, 'wb'))
        g = [f for f in found if f['Omega'].real > 0]
        print('hunt done: %d distinct roots, %d with Re Omega > 0: %s  (%.0f s)' % (len(found), len(g),
              ['%.6f%+.6fi' % (f['Omega'].real, f['Omega'].imag) for f in g], time.time() - t0), flush=True)
