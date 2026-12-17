# === CCGG semiclassical vacua, draft V12 ===
# code/cosmo/planewave_highfreq.py
# High-frequency structure of the exact plane-wave systems: are the light-cone waves uniformly diagonalisable
# (strongly hyperbolic) with equal weights and with the physical weights of the components?
# Paper:  Sec. 4.5 (plane waves, bound at short wavelength), App. G (paragraph "Weights and the evolution map")
# Task:   V12-R-M1 (referee report on V11, major comment 1: principal-symbol or high-frequency analysis)
# Method: Exact rational system z' = A(x) z, z = (Y, Y'), constraints C(x) z = 0 (planewave_exact.mpl), evaluated
#         at x = p/H = 1e2 ... 1e6. Scaled variables z = T zh, T = diag(D, p D), p = x H, with D = 1 (equal
#         weights) or D_i = 1/x for the components with a gradient along the wave vector (physical weights,
#         planewave_svd.GRAD). P(x) = T^-1 A T / p restricted to the constraint surface by an orthonormal basis
#         of null(C T) (the motion of the surface and T^-1 dT/dt are of relative order 1/x). Printed: the
#         condition number of the eigenvector matrix of P (bounded as x grows iff the leading part is uniformly
#         diagonalisable; growth ~ x^(1/2) signals a 2x2 Jordan block split by O(1/x) terms) and the largest
#         Re(sigma)/H of its eigenvalues sigma = p * eig(P).
# Run:    cd code/cosmo && python planewave_highfreq.py > planewave_highfreq.out
import numpy as np
from scipy.linalg import null_space
from planewave_exact import load
from planewave_svd import grad_components

XS = [1e2, 1e3, 1e4, 1e5, 1e6]
for bg in ['dS_H0.375', 'dS_H0.400', 'B_W0.222', 'B_W0.250', 'B_W0.333']:
    for blk in ['hel2_b1', 'hel1_b1', 'hel0long_b1', 'hel0long_b3']:
        tag = '%s_%s' % (blk, bg)
        S = load(tag)
        n, m, H = S['n'], S['m'], S['H']
        for weights in ('equal', 'physical'):
            D = np.ones(n)
            conds, res = [], []
            for x in XS:
                if weights == 'physical':
                    D = np.ones(n)
                    D[grad_components(tag)] = 1 / x
                p = x * H
                T = np.diag(np.concatenate([D, p * D]))
                Ah = np.linalg.solve(T, np.array(S['A'](x), dtype=float) @ T) / p
                N = null_space(np.array(S['C'](x), dtype=float).reshape(m, 2 * n) @ T) if m else np.eye(2 * n)
                w, V = np.linalg.eig(N.T @ Ah @ N)
                conds.append(np.linalg.cond(V))
                res.append(max(w.real) * p / H)
            print('%-24s %-8s cond(V) %s   max Re sigma/H %s' % (tag, weights, ' '.join('%8.2e' % c for c in conds),
                                                             ' '.join('%+7.2f' % r for r in res)), flush=True)
