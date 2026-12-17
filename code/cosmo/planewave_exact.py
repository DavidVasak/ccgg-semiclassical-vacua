# === CCGG semiclassical vacua, draft V12 ===
# code/cosmo/planewave_exact.py
# Plane waves with the exact time dependence: integration of every solution from x >> 1 (wavelength far inside the
# Hubble radius) to x << 1 (far outside), x = p/H = k/(aH)
# Paper:  Sec. 4.5 (perturbations that vary in space), method in the methods appendix
# Task:   programme step A3 (stability at all wavelengths)
# Method: planewave_exact.mpl gives, for each helicity block, the explicit system z' = A(x) z, ' = d/dt, in the
#         natural variables z = (Y, Y') (Y: frame and connection components of the block), with A = E^-1 F exact
#         (rational in x, file planewave_exact_<tag>_A.txt), and the constraints C(x) z = 0 (file
#         planewave_exact_<tag>.txt). The flow preserves the constraints; solutions start on them.
#         Integration in s = H t (Hubble times), x = x0 e^-s, of a basis of the d-dimensional space of consistent
#         initial data (orthonormal basis of the null space of C(x0)), by Radau (stiff) in segments; after each
#         segment the state is projected back onto C z = 0 (the drift before projection is printed).
#         Growth indicator: largest singular value of the field part Y (n x d) relative to its start. Fixed-x
#         eigenvalues are NOT used for constrained blocks (see planewave_exact.mpl).
# Run:    python planewave_exact.py X0 X1 TAG [TAG ...]     (from code/cosmo/, e.g. 30 0.01 hel2_b1_dS_H0.375)
import sys
import numpy as np
import sympy as sp
from scipy.linalg import null_space, svd, pinv
from scipy.integrate import solve_ivp

xs = sp.Symbol('x')


def read_mats(fn, keys):
    hdr, ent = {}, {k: {} for k in keys}
    for line in open(fn):
        w = line.split(maxsplit=3)
        if w[0] in ent:
            ent[w[0]][(int(w[1]) - 1, int(w[2]) - 1)] = w[3]
        else:
            hdr[w[0]] = w[1]
    return hdr, ent


def lamb(entries, r, c):
    M = sp.zeros(r, c)
    for (i, j), v in entries.items():
        M[i, j] = sp.sympify(v, locals={'x': xs})
    return sp.lambdify(xs, M, 'numpy')


def load(tag):
    hdr, ent = read_mats('planewave_exact_%s.txt' % tag, ['C'])
    n, d, m = int(hdr['n']), int(hdr['free']), int(hdr['rowsC'])
    _, entA = read_mats('planewave_exact_%s_A.txt' % tag, ['A'])
    return dict(n=n, d=d, m=m, H=float(sp.Rational(hdr['H'])), A=lamb(entA['A'], 2 * n, 2 * n),
                C=lamb(ent['C'], m, 2 * n))


def run(S, x0, x1, nseg=160, quiet=False):
    n, d, H = S['n'], S['d'], S['H']
    Cm = lambda x: np.array(S['C'](x), dtype=float).reshape(S['m'], 2 * n)
    Am = lambda x: np.array(S['A'](x), dtype=float)
    Z = null_space(Cm(x0)) if S['m'] > 0 else np.eye(2 * n)
    assert Z.shape[1] == d, (Z.shape, d)
    g0 = svd(Z[:n, :], compute_uv=False)[0]
    s1 = np.log(x0 / x1)
    grid = np.linspace(0, s1, nseg + 1)
    rec, drift = [], 0.0

    Id = np.eye(d)

    def rhs(s, zf):
        return (Am(x0 * np.exp(-s)) @ zf.reshape(2 * n, d)).ravel() / H

    def jac(s, zf):                       # linear system: the Jacobian is A/H acting on each column
        return np.kron(Am(x0 * np.exp(-s)), Id) / H

    for a, b in zip(grid[:-1], grid[1:]):
        sol = solve_ivp(rhs, (a, b), Z.ravel(), method='Radau', jac=jac, rtol=1e-9, atol=1e-13)
        if sol.status != 0:
            print('   integration failed at s = %.3f: %s' % (a, sol.message))
            break
        Z = sol.y[:, -1].reshape(2 * n, d)
        x = x0 * np.exp(-b)
        if S['m'] > 0:
            C = Cm(x)
            drift = max(drift, np.linalg.norm(C @ Z) / (np.linalg.norm(C) * np.linalg.norm(Z)))
            Z = Z - pinv(C) @ (C @ Z)
        rec.append((b, x, svd(Z[:n, :], compute_uv=False)[0] / g0))
    rec = np.array(rec)
    if not quiet:
        lg = np.log(rec[:, 2])
        sl = np.gradient(lg, rec[:, 0])
        k = int(np.argmax(rec[:, 2]))
        print('   x = %g -> %g: max growth of |Y| %.3e at x = %.3g, final %.3e, max constraint drift %.1e' %
              (x0, rec[-1, 1], rec[k, 2], rec[k, 1], rec[-1, 2], drift))
        for j in range(0, len(rec), max(1, len(rec) // 10)):
            print('      x = %-9.4g |Y| growth %.3e   d ln|Y| / (H dt) %+.3f' % (rec[j, 1], rec[j, 2], sl[j]))
    return rec


if __name__ == '__main__':
    x0, x1 = float(sys.argv[1]), float(sys.argv[2])
    for tag in sys.argv[3:]:
        S = load(tag)
        print('\n%s: n = %d, free data d = %d, constraints %d, H = %.4f' % (tag, S['n'], S['d'], S['m'], S['H']))
        run(S, x0, x1)
