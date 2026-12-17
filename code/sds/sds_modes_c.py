# === CCGG semiclassical vacua, draft V12 ===
# sds/sds_modes_c.py
# Radial modes of Schwarzschild-de Sitter with complex growth rate Omega
# Paper:  Sec. 5.5 (radial stability, complex rates), App. F
# Task:   programme step A1 (complex growth rates of small black holes; notes/STATUS.md)
# Method: Complex version of sds_modes.match. Perturbations exp(Omega v) with complex Omega: regular solutions
#         at the black-hole horizon from the Taylor coefficients of the residuals on a circle around r_h (FFT),
#         outgoing solutions (r_c - r)^s g(r), s = Omega/kappa_c - 2, at the cosmological horizon, both
#         integrated to r_m = sqrt(r_h r_c) and matched. With complex Omega the coefficient vectors are complex,
#         so the null spaces are taken from the complex singular value decomposition (sds_modes.py splits real and
#         imaginary parts, which is correct only for real Omega). The residual is the smallest singular value of
#         the normalised matching matrix, divided by the largest; a mode is a zero of it. For real Omega the
#         function has its zeros where sds_modes.match has them (checked in __main__).
# Run:    python3 sds_modes_c.py   (from code/sds/; check against the real solver)
import sys
import numpy as np
from scipy.integrate import solve_ivp
sys.path.insert(0, '../tdep')
from tdep_num import build, idx, KEYS, bg_sds, HIGH, STATE
from sds_modes import horizons
CF = {}


def getCf(which):
    if which not in CF:
        CF[which] = build(which)[0]
    return CF[which]


def rhs_c(Cf, x, Om, lam, bvals, y):
    """first-order system, complex: solve the equations for the highest derivatives"""
    C = np.array(Cf(x, Om, lam, *bvals), dtype=complex)
    A = C[:, [idx(k, n) for k, n in HIGH]]; Bm = C[:, [idx(k, n) for k, n in STATE]]
    z = np.linalg.lstsq(A, -Bm @ y, rcond=None)[0]
    d = {}
    for (k, n), val in zip(STATE, y): d[(k, n)] = val
    for (k, n), val in zip(HIGH, z): d[(k, n)] = val
    return np.array([d[('h', 1)], d[('h', 2)], d[('s', 1)], d[('a1', 1)], d[('a1', 2)], d[('a2', 1)],
                     d[('P', 1)], d[('P', 2)], d[('Q', 1)], d[('Q', 2)]])


def series_space(Cf, r0, Om, lam, bgf, s, k, N=20, rho=0.1, start=0.2, side=+1):
    """solutions y = t^s g(t), t = (x - r0)/rho, g analytic (s = 0: regular at r0); complex null space"""
    K = 4*(N + 3); w = np.exp(2j*np.pi*np.arange(K)/K); xs = r0 + rho*w; bv = bgf(xs)
    C = np.array([np.array(Cf(x, Om, lam, *[b[j] for b in bv]), dtype=complex) for j, x in enumerate(xs)])
    keep = list(range(K - 2, K)) + list(range(N)) if s != 0 else list(range(N))
    cols = []
    for kk in KEYS:
        for n in range(N + 1):
            u = w**n; up = (n + s)*w**(n - 1)/rho; upp = (n + s)*(n + s - 1)*w**(n - 2)/rho**2
            vals = np.zeros((K, 18), dtype=complex); vals[:, idx(kk, 0)] = u; vals[:, idx(kk, 1)] = up; vals[:, idx(kk, 2)] = upp
            tc = np.fft.fft(np.einsum('kel,kl->ke', C, vals), axis=0)/K; cols.append(tc[keep, :].ravel())
    Mm = np.array(cols).T; U, S, Vh = np.linalg.svd(Mm)
    null = Vh[-k:].conj(); t = side*start; Y = []
    for c in null:
        cc = c.reshape(6, N + 1)
        f0 = [sum(cc[i, n]*t**n for n in range(N + 1)) for i in range(6)]
        f1 = [sum(cc[i, n]*(n + s)*t**(n - 1) for n in range(N + 1))/rho for i in range(6)]
        if s == 0:
            f1 = [sum(cc[i, n]*n*t**(n - 1) for n in range(1, N + 1))/rho for i in range(6)]
        Y.append(np.array([f0[0], f1[0], f0[1], f0[2], f1[2], f0[3], f0[4], f1[4], f0[5], f1[5]]))
    return np.array(Y).T, S[-k - 2:]/S[0], r0 + side*start*rho


def integrate_c(Cf, Y, a, b, Om, lam, bgf):
    n = Y.shape[1]
    f = lambda x, y: np.column_stack([rhs_c(Cf, x, Om, lam, bgf(x), y.reshape(10, n)[:, i]) for i in range(n)]).ravel()
    sol = solve_ivp(f, [a, b], Y.ravel().astype(complex), method='DOP853', rtol=1e-10, atol=1e-14)
    return sol.y[:, -1].reshape(10, n)


def match_c(which, rh, lam, Om, kreg=4, kc=3, N=20):
    """smallest/largest singular value of [regular at r_h | outgoing at r_c] at r_m, complex Omega"""
    Cf = getCf(which); bgf = lambda x: bg_sds(x, rh, lam); rc, kh, kcg = horizons(rh, lam)
    s_c = Om/kcg - 2
    Yh, svh, x0 = series_space(Cf, rh, Om, lam, bgf, 0, kreg, N=N, rho=0.1*rh, start=0.2, side=+1)
    Yc, svc, x1 = series_space(Cf, rc, Om, lam, bgf, s_c, kc, N=N, rho=0.1*(rc - rh), start=0.2, side=-1)
    rm = np.sqrt(rh*rc)
    A = integrate_c(Cf, Yh, x0, rm, Om, lam, bgf); B = integrate_c(Cf, Yc, x1, rm, Om, lam, bgf)
    Mt = np.column_stack([A/np.linalg.norm(A, axis=0), B/np.linalg.norm(B, axis=0)])
    sv = np.linalg.svd(Mt, compute_uv=False)
    return sv[-1]/sv[0]


if __name__ == '__main__':
    # check on the real axis: the slow mode of g3 = 3 at r_h = 0.08 (Omega/kappa_h = 0.0961)
    from sds_modes import match
    g3 = 3.0; name = 'g3s_%.4f' % g3; G1 = 7/3; rh = 0.08
    lam = 0.5*(max(3*(4 + g3)/(16*G1), 3*(2 - g3)*(1 + g3)/(8*G1)) + 3*(1 + g3)/(4*G1))
    rc, kh, kc = horizons(rh, lam)
    for x in (0.05, 0.0961, 0.15, 0.5):
        Om = x*kh
        print('x=%.4f  real solver %.3e   complex solver %.3e' % (x, match(name, rh, lam, Om, Om/kc - 2), match_c(name, rh, lam, Om + 0j)), flush=True)
