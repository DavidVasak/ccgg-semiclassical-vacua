# === CCGG semiclassical vacua, draft V12 ===
# code/cosmo/planewave_modes.py
# Plane waves with the exact time dependence: each wave mode followed from deep inside the Hubble radius to far
# outside, on torsion-free de Sitter space and on vacuum B
# Paper:  Sec. 4.5 (perturbations that vary in space), method in the methods appendix
# Task:   programme step A3 (stability at all wavelengths)
# Method: Exact system z' = A(x) z, z = (Y, Y'), constraints C(x) z = 0, from planewave_exact.mpl
#         (files planewave_exact_<tag>{,_A}.txt); x = p/H = k/(aH) decreases as e^{-Ht}.
#         Initial data: the wave modes at x0, i.e. eigenvectors of A restricted to the constraint surface at x0
#         by orthogonal projection (N0^T A N0, N0 an orthonormal basis of null C(x0)); for x0 >> 1 the modes are
#         well separated (|Im sigma| ~ p) and these are the WKB modes; one mode of each complex-conjugate pair.
#         Integration in s = H t with Radau (analytic Jacobian A/H), real and imaginary part as two real
#         solutions, in nseg segments with projection back onto C z = 0 after each segment (the full A has
#         growing constraint-violating directions, ~ +5 H).
#         Output per mode: amplitudes |h| of the frame components and |w| of the connection components (Mp = 1),
#         both divided by the total initial amplitude |Y0| = (|h0|^2 + |w0|^2)^(1/2), at 13 values of x; maximum
#         of |Y|/|Y0| and final values; GROWS if the maximum exceeds 10. A start vector that is not exactly one
#         wave mode beats against its nearly degenerate partner (phase velocities 1 -+ O((H/p)^(1/2))) and gives a
#         transient within the first Hubble time; the amplification after the first record (x0 e^(-s1/12)) is
#         printed separately. V12: the near-degeneracy and the transient ~0.13 x0^(1/2) are artefacts of the equal
#         weighting of the components used here; with the weights of the energy (planewave_svd.py, norm phys) no
#         initial datum grows by more than a factor 3 and the light-cone waves are well separated. (Frame components fixed by constraints,
#         such as the lapse, start tiny and grow like a Newtonian potential ~ source/p^2; relative to their own
#         start they would look unstable although the wave as a whole decays.)
#         Histories are stored in planewave_modes_<tag>_x<x0>.pkl (for the figure of Sec. 4.5).
#         Fixed-x eigenvalues of constrained blocks are not used as results (see planewave_exact.mpl).
#         Gauges of helicity 0 (parity-even block): the longitudinal gauge degenerates as x -> 0 (A ~ 1/x^4) and
#         is used for x >= 0.3; the flat gauge has a fast spurious direction at large x (+570 H at x = 100) and
#         is used for x <= 3. The overlap 0.3 <= x <= 3 checks the two against each other.
# Run:    python planewave_modes.py X0 X1 TAG [TAG ...]      (from code/cosmo/)
import sys
import pickle
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import pinv, null_space
from planewave_exact import load

FRAME = {'hel2': [0], 'hel1': [0], 'hel0long_b1': [0, 1], 'hel0flat_b1': [0, 1], 'hel0long_b3': []}


def frame_of(tag):
    for k, v in FRAME.items():
        if tag.startswith(k):
            return v
    raise KeyError(tag)


def follow(tag, x0, x1, nseg=120):
    S = load(tag)
    n, H, m = S['n'], S['H'], S['m']
    frame = frame_of(tag)
    conn = [i for i in range(n) if i not in frame]
    Am = lambda x: np.array(S['A'](x), dtype=float)
    Cm = lambda x: np.array(S['C'](x), dtype=float).reshape(m, 2 * n)
    N0 = null_space(Cm(x0)) if m else np.eye(2 * n)
    w, V = np.linalg.eig(N0.T @ Am(x0) @ N0)
    ks = [k for k in np.argsort(-w.imag) if w[k].imag >= -1e-9]
    print('\n%s, x0 = %g -> %g (d = %d), modes sigma/H at x0: %s' %
          (tag, x0, x1, N0.shape[1], ' '.join('%+.3f%+.2fi' % (w[k].real / H, w[k].imag / H) for k in ks)))
    s1 = np.log(x0 / x1)
    grid = np.linspace(0, s1, nseg + 1)
    I2 = np.eye(2)
    worst = worst_post = 0.0
    hist = []
    for k in ks:
        z = (N0 @ V[:, k]).astype(complex)
        hs, ws, xs = [], [], []
        for j in range(nseg + 1):
            if j > 0:
                a, b = grid[j - 1], grid[j]
                zr = np.concatenate([z.real, z.imag])
                sol = solve_ivp(lambda s, zz: np.kron(I2, Am(x0 * np.exp(-s))) @ zz / H, (a, b), zr, method='Radau',
                                jac=lambda s, zz: np.kron(I2, Am(x0 * np.exp(-s))) / H, rtol=1e-9, atol=1e-14)
                if sol.status != 0:
                    print('   integration failed: %s' % sol.message)
                    break
                z = sol.y[:2 * n, -1] + 1j * sol.y[2 * n:, -1]
                if m:
                    C = Cm(x0 * np.exp(-b))
                    z = z - pinv(C) @ (C @ z)
            hs.append(np.linalg.norm(z[frame]) if frame else 0.0)      # recorded after every segment
            ws.append(np.linalg.norm(z[conn]))
            xs.append(x0 * np.exp(-grid[j]))
        hs, ws = np.array(hs), np.array(ws)
        y0 = np.hypot(hs[0], ws[0])                      # total initial amplitude (Mp = 1), common scale
        hr = hs / y0 if frame else None
        wr = ws / y0
        yy = np.hypot(hs, ws)
        mx = yy.max() / y0
        post = yy[10:].max() / yy[10]                    # after the first printed record (about one Hubble time)
        worst = max(worst, mx)
        worst_post = max(worst_post, post)
        flag = 'GROWS' if mx > 10 else 'bounded'
        print('  mode %+.3f%+.2fi: max %.2f, after the first record %.2f, final |h| %s |w| %.2e  %s' %
              (w[k].real / H, w[k].imag / H, mx, post, '%.2e' % hr[-1] if hr is not None else '-', wr[-1], flag))
        hist.append(dict(sigma=w[k] / H, x=np.array(xs), h=hr, w=wr))
        if hr is not None:
            print('     |h|: ' + ' '.join('%.1e' % v for v in hr[::10]))
        print('     |w|: ' + ' '.join('%.1e' % v for v in wr[::10]))
    print('     x:   ' + ' '.join('%.1e' % v for v in xs[::10]))
    print('  => %s: largest amplification of any mode %.2f, after the first record %.2f (x = %.3g)' %
          (tag, worst, worst_post, x0 * np.exp(-grid[10])))
    pickle.dump(dict(tag=tag, x0=x0, x1=x1, H=H, modes=hist, worst=worst, worst_post=worst_post),
                open('planewave_modes_%s_x%g.pkl' % (tag, x0), 'wb'))
    return worst


if __name__ == '__main__':
    x0, x1 = float(sys.argv[1]), float(sys.argv[2])
    for tag in sys.argv[3:]:
        follow(tag, x0, x1)
