# === CCGG semiclassical vacua, draft V12 ===
# code/cosmo/planewave_svd.py
# Largest amplification of ALL initial data of a plane-wave block in an energy norm: singular values of the
# evolution map from x0 = p0/H to x, and their scaling with x0
# Paper:  Sec. 4.5 (plane waves, bound at short wavelength), App. G (paragraph on the evolution map)
# Task:   V12-R-M1 (referee report on V11, major comment 1: is the evolution bounded uniformly in the wavenumber?)
# Method: Exact system z' = A(x) z, z = (Y, Y'), ' = d/dt, constraints C(x) z = 0, from planewave_exact.mpl (files
#         planewave_exact_<tag>{,_A}.txt, loaded by planewave_exact.load). Physical wavenumber p = x H.
#         Norm on the full z-space (positive definite, energy-like, derivative weights included):
#           N_x(z)^2 = sum_i c_i ( |Y_i|^2 + |Y_i'|^2 / (p^2 + H^2) ),
#         i.e. (p^2 |Y|^2 + |Y'|^2)/p^2 inside the Hubble radius; c_i = g3 for frame components, g1 for connection
#         components (the sizes of their kinetic coefficients, Eq. kindS); norm 'unit' sets all c_i = 1; norm 'dyn'
#         keeps the energy weights of the dynamical components and sets c_i = 0 for components without a time
#         derivative (Lagrange multipliers, lapse, shift), which the constraints fix in terms of the others.
#         Norm 'phys' (the result, eq. pwnorm of App. G): all c_i = 1, and the components with a gradient along the wave
#         vector (frame components, connection components w_{ij k} with transverse frame index k) weighted by
#         x^2 = (p/H)^2 relative to the components
#         along the wave vector and along time, which have only mass-like energy (Douglis-Nirenberg weights; see
#         GRAD below). With equal weights the worst datum grows ~ x0 because the eigenvectors of the coalescing
#         light-cone pair differ only in the transverse components, which are smaller by x^(-1/2); 'w<alpha>' interpolates.
#         Initial data: a basis of the constraint surface null C(x0), orthonormal in N_x0. The whole basis is
#         integrated (Radau, analytic Jacobian, segments with projection back onto C z = 0, as planewave_exact.run).
#         At each record x the amplification of the worst initial datum is the largest singular value
#           G(x) = sigma_max( L_x Z(x) ),  L_x^T L_x = metric of N_x,
#         which is sup over all initial data of N_x(z(x)) / N_x0(z(x0)). Output: max_x G, the x where it is
#         reached, G after the first Hubble time (x <= x0/e), and the final G; pickle planewave_svd_<tag>_x<x0>.pkl.
#         A bound uniform in the wavenumber requires max G to stay bounded as x0 grows.
# Run:    python planewave_svd.py X0 X1 NORM TAG [TAG ...]      (from code/cosmo/; NORM = phys | energy | unit | dyn | w<alpha>)
import sys
import pickle
import time
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import null_space, pinv, cholesky, svd
from planewave_exact import load

G1, G3 = 7 / 3, 5 / 7                       # sample couplings of all exact systems (Mp = 1)
FRAME = {'hel2': [0], 'hel1': [0], 'hel0long_b1': [0, 1], 'hel0flat_b1': [0, 1], 'hel0long_b3': []}


def frame_of(tag):
    for k, v in FRAME.items():
        if tag.startswith(k):
            return v
    raise KeyError(tag)


# components without a time derivative in the Lagrangian (planewave_exact.out lists the variables per block):
# multipliers m (time components of the connection), the shift N1 (helicity 1), the lapse A and, in the flat
# gauge, the shift B (helicity 0, parity even). The constraints fix them in terms of the dynamical components.
NONDYN = {'hel2': [], 'hel1': [0, 3, 4], 'hel0long_b1': [0, 5], 'hel0flat_b1': [0, 1, 5], 'hel0long_b3': [3]}


def dynamical(tag, n):
    for k, v in NONDYN.items():
        if tag.startswith(k):
            return set(range(n)) - set(v)
    raise KeyError(tag)


def metric(n, H, x, frame, norm, dyn=None):
    p2 = (x * H) ** 2
    if norm == 'energy':
        c = np.array([G3 if i in frame else G1 for i in range(n)])
    elif norm == 'dyn':                  # energy weights on the dynamical components only (multipliers excluded)
        c = np.array([(G3 if i in frame else G1) if i in dyn else 0.0 for i in range(n)])
    elif norm == 'phys' or norm.startswith('w'):
        # physical weights: components with gradient energy along the wave vector count p/H = x times more than
        # components whose frame index lies along the wave vector or along time (mass-like energy only);
        # 'w<alpha>' uses x^alpha instead of x (alpha = 0: unit norm, alpha = 1: phys)
        al = 1.0 if norm == 'phys' else float(norm[1:])
        c = np.ones(n)
        for i in grad_components(norm_tag[0]):
            c[i] = x ** (2 * al)
    else:
        c = np.ones(n)
    return np.diag(np.concatenate([c, c / (p2 + H ** 2)]))


# Components with a gradient along the wave vector z in the field strengths (variables as listed in
# planewave_exact.out): frame components (torsion ~ d_z h) and connection components w_{ij k} whose frame index k
# is transverse (curvature ~ d_z w_{ij k}). Components w_{ij 3} and w_{ij 0} enter only through d_t and through
# algebraic (mass-like) terms, like the longitudinal and temporal components of a massive vector field.
#   hel2  [s, p, q]                          all transverse
#   hel1  [N1, pa1, pb1, ma1, mb1, qa2, qb2]  N1 = h^a_0, pb1 = w_0 3 a, qb2 = Pi_3a transverse; pa1 = w_0a3,
#                                             qa2 = Pi_a3 longitudinal; ma1 = w_0a0, mb1 = w_a30 temporal
#   hel0 even [A, psi|B, b3, bt, rx, m0]     A, psi, B frame; bt = w_011 + w_022, rx = Pi_12 - Pi_21 transverse;
#                                             b3 = w_033 longitudinal; m0 = w_030 temporal
#   hel0 odd  [bx, r3, rt, m1]               bx = w_012 - w_021, rt = Pi_11 + Pi_22 transverse; r3 = Pi_33
#                                             longitudinal; m1 = w_120 temporal
GRAD = {'hel2': [0, 1, 2], 'hel1': [0, 2, 6], 'hel0long_b1': [0, 1, 3, 4], 'hel0flat_b1': [0, 1, 3, 4],
        'hel0long_b3': [0, 2]}
norm_tag = ['']


def grad_components(tag):
    for k, v in GRAD.items():
        if tag.startswith(k):
            return v
    raise KeyError(tag)


def run(tag, x0, x1, norm, nseg=None):
    S = load(tag)
    n, d, m, H = S['n'], S['d'], S['m'], S['H']
    frame = frame_of(tag)
    norm_tag[0] = tag
    dyn = dynamical(tag, n)
    print('%s: dynamical components %s of %d' % (tag, sorted(dyn), n), flush=True)
    Am = lambda x: np.array(S['A'](x), dtype=float)
    Cm = lambda x: np.array(S['C'](x), dtype=float).reshape(m, 2 * n)
    Z = null_space(Cm(x0)) if m else np.eye(2 * n)
    M0 = metric(n, H, x0, frame, norm, dyn)
    R = cholesky(Z.T @ M0 @ Z)                       # Z^T M0 Z = R^T R
    Z = Z @ np.linalg.inv(R)                         # now Z^T M0 Z = 1: orthonormal in N_x0
    s1 = np.log(x0 / x1)
    nseg = nseg or int(max(160, 40 * s1, 2 * np.sqrt(x0)))   # finer records while the transient is fast
    grid = np.concatenate([np.linspace(0, 1, nseg // 2 + 1), np.linspace(1, s1, nseg // 2 + 1)[1:]]) \
        if s1 > 1 else np.linspace(0, s1, nseg + 1)
    Id = np.eye(d)
    rhs = lambda s, zf: (Am(x0 * np.exp(-s)) @ zf.reshape(2 * n, d)).ravel() / H
    jac = lambda s, zf: np.kron(Am(x0 * np.exp(-s)), Id) / H
    rec = []
    t0 = time.time()
    for a, b in zip(grid[:-1], grid[1:]):
        sol = solve_ivp(rhs, (a, b), Z.ravel(), method='Radau', jac=jac, rtol=1e-9, atol=1e-13)
        if sol.status != 0:
            print('   integration failed at s = %.3f: %s' % (a, sol.message), flush=True)
            break
        Z = sol.y[:, -1].reshape(2 * n, d)
        x = x0 * np.exp(-b)
        if m:
            C = Cm(x)
            Z = Z - pinv(C) @ (C @ Z)
        L = np.sqrt(np.diag(metric(n, H, x, frame, norm, dyn)))[:, None]
        rec.append((b, x, svd(L * Z, compute_uv=False)[0]))
    rec = np.array(rec)
    k = int(np.argmax(rec[:, 2]))
    after = rec[rec[:, 0] >= 1.0, 2]
    res = dict(tag=tag, x0=x0, x1=x1, norm=norm, H=H, d=d, rec=rec, gmax=rec[k, 2], xmax=rec[k, 1],
               gafter=after.max() if len(after) else np.nan, gfinal=rec[-1, 2], seconds=time.time() - t0)
    print('%-26s x0 = %-7g norm %-6s d = %d: max G = %.4g at x = %.4g (s = %.3f), max after 1st Hubble time %.4g, '
          'final %.3g  [%.0f s]' % (tag, x0, norm, d, res['gmax'], res['xmax'], rec[k, 0], res['gafter'],
                                    res['gfinal'], res['seconds']), flush=True)
    pickle.dump(res, open('planewave_svd_%s_%s_x%g.pkl' % (tag, norm, x0), 'wb'))
    return res


if __name__ == '__main__':
    x0, x1, norm = float(sys.argv[1]), float(sys.argv[2]), sys.argv[3]
    for tag in sys.argv[4:]:
        run(tag, x0, x1, norm)
