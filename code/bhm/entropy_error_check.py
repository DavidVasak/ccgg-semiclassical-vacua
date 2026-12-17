# === CCGG semiclassical vacua, draft V12 ===
# code/bhm/entropy_error_check.py
# Error estimate of the entropy of the hairy black holes at equal mass (integrated first law) and of the first-law
# check with the Wald entropy
# Paper:  Sec. 7.5 (paragraph "Wald entropy and first law", Fig. modstab d)
# Method: Re-extracts M and T_H along the stored lambda = 0 hairy branch (nlB_neg.pkl, nlB_pos.pkl, as obs1.py) with
#         three fits of the far field (window start r_h + 4 as in obs1.py, r_h + 3 and r_h + 6; Yukawa rates of the
#         three massive multiplets, plus a fourth rate in the last variant), and integrates the first law
#         dS = dM/T_H from the bifurcation point with three interpolations of M and T_H (pchip, cubic spline, Akima),
#         as thermo1.py. Prints, per variant, the entropy difference S_hairy - S_Schw(M) at equal mass, T_H/T_S - 1,
#         the first-law ratio dM/(T_H dS_W) and the direct difference S_W - S_Schw(M) from eq. (Wald). The spread over
#         the variants is the error estimate quoted in the paper; the solutions themselves are not recomputed.
# Task:   V12-R-S5 (referee report on V11, specific comment 5: error estimate of the entropy excess near the fold)
# Run:    cd code/bhm && python entropy_error_check.py > entropy_error_check.out
import sys, pickle, numpy as np
sys.path.insert(0, '../bhm')
from nonlin0 import *
from scipy.interpolate import PchipInterpolator, CubicSpline, Akima1DInterpolator

G1 = 1.0
P = sorted([p for f in ('nlB_neg.pkl', 'nlB_pos.pkl') for p in pickle.load(open(f, 'rb'))], key=lambda p: p['A'])
FITS = {'w4': (4.0, [0.4082, 0.5, 0.5774]), 'w3': (3.0, [0.4082, 0.5, 0.5774]),
        'w6': (6.0, [0.4082, 0.5, 0.5774]), 'w4+': (4.0, [0.4082, 0.5, 0.5774, 2.0])}
rows = {k: [] for k in FITS}
O1 = {round(o['A'], 6): o['M'] for o in pickle.load(open('obs1.pkl', 'rb'))}   # masses stored by obs1.py (V11)
for p in P:
    z = p['z']; rh = z[4]; sol, d, ser = solve_out(z, dense=True); R = rh + L
    # reproducibility: the outer integration grows exponentially at large r for unstable directions; a point whose
    # recomputed mass (window r_h + 4, as obs1.py) differs from the stored one by more than 1e-5 is reported and dropped
    rr = np.linspace(rh + 4, R, 200); X = np.array([sol.sol(x) for x in rr]); m = (rr/2)*(1 - X[:, 0]/X[:, 2]**2)
    M4 = 8*np.pi*np.linalg.lstsq(np.vstack([np.ones_like(rr)] + [np.exp(-q*rr)/rr for q in [0.4082, 0.5, 0.5774]]).T, m, rcond=None)[0][0]
    if abs(M4/O1[round(p['A'], 6)] - 1) > 1e-5:
        print('dropped A = %+.4f: recomputed M differs from obs1.pkl by %.1e (outer integration not reproducible)' % (p['A'], M4/O1[round(p['A'], 6)] - 1))
        continue
    a1p = d[2, 1]/ser.rho; R0101 = a1p/d[1, 0]
    S_W = 8*np.pi**2*rh**2*(1 - 2*G1*R0101)                      # eq. (Wald), reduced static Lagrangian
    for k, (w0, rates) in FITS.items():
        rr = np.linspace(rh + w0, R, 200); X = np.array([sol.sol(x) for x in rr]); h, s = X[:, 0], X[:, 2]
        m = (rr/2)*(1 - h/s**2)
        B = np.vstack([np.ones_like(rr)] + [np.exp(-q*rr)/rr for q in rates]).T
        M = np.linalg.lstsq(B, m, rcond=None)[0][0]
        sinf = np.linalg.lstsq(np.hstack([B, (1/rr)[:, None]]), s, rcond=None)[0][0]
        kap = (d[0, 1]/ser.rho)/(2*d[1, 0]*sinf)
        rows[k].append(dict(A=p['A'], M=8*np.pi*M, T=kap/(2*np.pi), tau=4*M*kap, S_W=S_W,
                            dSdir=S_W - (8*np.pi**2*(2*M)**2 - 16*np.pi**2*G1)))
INTERP = {'pchip': PchipInterpolator, 'cubic': CubicSpline, 'akima': Akima1DInterpolator}
APTS = [-0.30, -0.10, -0.07, -0.046, -0.03, -0.015, 0.03, 0.08]
print('integrated first law, S_hairy - S_Schw(M) at the hair parameters A =', APTS)
res = {}
for k in FITS:
    A = np.array([r['A'] for r in rows[k]]); M = np.array([r['M'] for r in rows[k]]); tau = np.array([r['tau'] for r in rows[k]])
    for nm, I in INTERP.items():
        Mi = I(A, M); ti = I(A, tau); dM = Mi.derivative()
        def dS(a):
            xs = np.linspace(0, a, 400); return np.trapezoid((Mi(xs)/ti(xs) - Mi(xs))*dM(xs), xs)
        res[(k, nm)] = [dS(a) for a in APTS]
        print('  fit %-4s %-6s' % (k, nm) + ' '.join('%+.2e' % v for v in res[(k, nm)]))
arr = np.array(list(res.values()))
print('relative spread (max - min)/|median| per point:', ' '.join('%.2f' % v for v in (arr.max(0) - arr.min(0))/np.abs(np.median(arr, 0))))
print('sign the same in all variants:', [bool(np.all(np.sign(arr[:, j]) == np.sign(arr[0, j]))) for j in range(len(APTS))])
print('\nT_H/T_S - 1 and mass maximum per fit:')
for k in FITS:
    A = np.array([r['A'] for r in rows[k]]); M = np.array([r['M'] for r in rows[k]]); tau = np.array([r['tau'] for r in rows[k]])
    i0 = np.argmin(np.abs(A)); ifo = np.argmax(M)
    print('  fit %-4s: T/T_S - 1 at A = %+.4f: %+.2e;  M_max/M(A=0) - 1 = %+.2e at A = %+.4f;  |M_w - M_w4|/M max over branch %.1e' % (
        k, A[np.argmin(np.abs(A + 0.03))], tau[np.argmin(np.abs(A + 0.03))] - 1, M[ifo]/M[i0] - 1, A[ifo],
        np.max(np.abs(M - np.array([r['M'] for r in rows['w4']]))/M)))
print('\nfirst law with the Wald entropy, dM/(T_H dS_W) (central differences), fit w4 and w6:')
for k in ('w4', 'w6'):
    r = rows[k]
    print('  %s: ' % k + ' '.join('%+.3f:%.3f' % (r[i]['A'], (r[i+1]['M'] - r[i-1]['M'])/(r[i]['T']*(r[i+1]['S_W'] - r[i-1]['S_W'])))
                                  for i in range(1, len(r) - 1) if abs(r[i]['A'] + 0.046) > 0.03))
print('\ndirect difference S_W - S_Schw(M) from eq. (Wald), fits w4, w6:')
for k in ('w4', 'w6'):
    print('  %s: ' % k + ' '.join('%+.3f:%+.1e' % (r['A'], r['dSdir']) for r in rows[k][::3]))
