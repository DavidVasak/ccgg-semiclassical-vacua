# === CCGG semiclassical vacua, draft V12 ===
# code/tdep/nonlin_core.py
# Core of the nonlinear radial evolution: equations, grid, residual and Jacobian of one implicit time step
# Paper:  not in the text of V11 (end state of the radial instability of small black holes, preliminary)
# Task:   V11-T11 (notes/V11_tasks.md)
# Method: The nine nonlinear field equations of nonlin_radial_derive.mpl (ingoing null coordinate v, areal radius r,
#         metric h dv^2 - 2 s dv dr - r^2 dOmega^2, connection a1, a2, P, Q) are parsed with SymPy, multiplied by
#         their denominators (powers of s and r) and lambdified together with their derivatives with respect to
#         every derivative symbol X_m_n (m derivatives in v, n in r). Radial grid: Chebyshev-Gauss-Lobatto points
#         in x in [-1, 1], mapped by r = r_in (r_out/r_in)^((x+1)/2) (dense near the black hole). Time: BDF2 for
#         the first-order system U_v = V, V_v = A, i.e. V^{n+1} = (3U^{n+1} - 4U^n + U^{n-1})/(2 dv) and
#         A^{n+1} = (3V^{n+1} - 4V^n + V^{n-1})/(2 dv); the unknown of a step is U^{n+1} = (h, s, a1, a2, P, Q) on
#         the grid. All nine equations are imposed at every node (least squares: three of them are consequences of
#         the others through the Noether identities, so the exact solution satisfies all), plus boundary rows.
#         Residual rows are weighted by the inverse norm of their Jacobian row on the background.
import numpy as np, sympy as sp, re, os
KEYS = ['h', 's', 'a1', 'a2', 'P', 'Q']
NAMES = ['E00', 'E01', 'E10', 'E11', 'rho', 'a1', 'a2', 'P', 'Q']
SYMS = [(k, m, n) for k in KEYS for (m, n) in ((0, 0), (0, 1), (0, 2), (1, 0), (1, 1), (2, 0))]


def couplings(g3, U=0.0):
    """CCGG (U = 0) or CCGG plus the teleparallel term U T"""
    return dict(c1=g3/2 + U, c2=2*U, c3=-4*U)


class Equations:
    def __init__(self, g1, lam, c, path='nonlin_radial_derive.txt'):
        txt = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), path)).read().splitlines()
        sub = {sp.Symbol('g1'): sp.nsimplify(g1), sp.Symbol('lam'): sp.nsimplify(lam),
               sp.Symbol('c1'): sp.nsimplify(c['c1']), sp.Symbol('c2'): sp.nsimplify(c['c2']),
               sp.Symbol('c3'): sp.nsimplify(c['c3'])}
        self.syms = [sp.Symbol('%s_%d_%d' % s) for s in SYMS]
        r = sp.Symbol('r')
        self.F, self.dF, self.used = [], [], []
        for line in txt:
            if not line.startswith('EQ '): continue
            _, name, ex = line.split(' ', 2)
            e = sp.sympify(ex.replace('^', '**')).subs(sub)
            num = sp.numer(sp.together(e))
            num = sp.expand(num)
            used = [i for i, s in enumerate(self.syms) if num.has(s)]
            self.used.append(used)
            self.F.append(sp.lambdify([r] + self.syms, num, 'numpy'))
            self.dF.append({i: sp.lambdify([r] + self.syms, sp.diff(num, self.syms[i]), 'numpy') for i in used})
        assert len(self.F) == 9


def cheb(N):
    """Chebyshev-Gauss-Lobatto points x_j = cos(pi j/N) and differentiation matrix (Trefethen)"""
    x = np.cos(np.pi*np.arange(N + 1)/N)
    c = np.hstack([2, np.ones(N - 1), 2])*(-1)**np.arange(N + 1)
    X = np.tile(x, (N + 1, 1)).T
    dX = X - X.T
    D = np.outer(c, 1/c)/(dX + np.eye(N + 1))
    D = D - np.diag(D.sum(axis=1))
    return x, D


class Grid:
    def __init__(self, N, rin, rout):
        x, D = cheb(N)
        self.N = N; self.x = x
        L = np.log(rout/rin)
        self.r = rin*np.exp(L*(x + 1)/2)                  # x = 1 -> r_out (index 0), x = -1 -> r_in (index N)
        drdx = self.r*L/2
        self.D1 = D/drdx[:, None]
        self.D2 = self.D1 @ self.D1
        self.iout, self.iin = 0, N


def sds(r, rh, lam):
    M = rh*(1 - lam*rh**2/3)/2
    h = 1 - 2*M/r - lam*r**2/3; h1 = 2*M/r**2 - 2*lam*r/3
    z = 0*r
    return np.array([h, 1 + z, -h1/2, z, (h - 1)/2, (-h - 1)/2])


def horizons(rh, lam):
    M = rh*(1 - lam*rh**2/3)/2
    ro = np.roots([-lam/3, 0, 1, -2*M]); ro = np.sort(ro[np.abs(ro.imag) < 1e-12].real); ro = ro[ro > 0]
    rc = ro[-1]; kh = (2*M/rh**2 - 2*lam*rh/3)/2; kc = abs(2*M/rc**2 - 2*lam*rc/3)/2
    return rc, kh, kc


class Stepper:
    """one BDF2 step: residual and Jacobian with respect to U^{n+1} (6 x (N+1) values, field-major)"""
    def __init__(self, eqs, grid):
        self.E, self.G = eqs, grid
        n = grid.N + 1; self.n = n
        self.w = np.ones((9, n))

    def symvals(self, U, V, A):
        D1, D2 = self.G.D1, self.G.D2
        vals = []
        for k in range(6):
            u, vv, a = U[k], V[k], A[k]
            vals += [u, D1 @ u, D2 @ u, vv, D1 @ vv, a]
        return vals

    def residual(self, U, V, A):
        vals = self.symvals(U, V, A); r = self.G.r
        return np.array([np.broadcast_to(f(r, *vals), r.shape) for f in self.E.F])      # 9 x n

    def jacobian(self, U, V, A, cV, cA):
        """d residual / d U^{n+1}; cV = dV/dU, cA = dA/dU (scalars of the BDF formulas)"""
        vals = self.symvals(U, V, A); r = self.G.r; n = self.n
        D1, D2, I = self.G.D1, self.G.D2, np.eye(n)
        ops = [I, D1, D2, cV*I, cV*D1, cA*I]
        J = np.zeros((9*n, 6*n))
        for e in range(9):
            for i, f in self.E.dF[e].items():
                k, j = divmod(i, 6)
                coef = np.broadcast_to(f(r, *vals), r.shape)
                J[e*n:(e + 1)*n, k*n:(k + 1)*n] += coef[:, None]*ops[j]
        return J
