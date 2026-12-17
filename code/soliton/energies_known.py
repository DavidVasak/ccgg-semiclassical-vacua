# === CCGG semiclassical vacua, draft V12 ===
# soliton/energies_known.py
# Energy signs of the massive multiplets of flat spacetime at known masses (fast variant of energies.py)
# Paper:  Sec. 7.2 ("Ghosts", "CCGG plus the teleparallel term")
# Task:   P4 item (ii) of notes/publication_plan.md: ghost content of CCGG plus the teleparallel term
# Method: As energies.py: quadratic action L = 1/2 q'Aq' + q'Bq + 1/2 qCq of all 40 homogeneous components around
#         Minkowski (quadG_*.pkl from spectrumG.py), gauge basis T (symmetric spatial vierbein part and all 24
#         connection components), mode equation (sigma^2 A + sigma (B - B^T) - C) T v = 0. Instead of the symbolic gcd
#         of energies.py the roots sigma = i m are taken from the closed-form masses (eq. spectrummod, evaluated here
#         from the couplings), the null space of the 40 x 30 matrix is found by SVD, and each null vector X = T v gets
#         the period-averaged energy E = (m^2 X^+ A X - X^+ C X)/4. The multiplicity (2J+1) and the sign identify
#         each multiplet; a positive sign is a normal mode, a negative one a ghost.
# Run:    python3 energies_known.py G1 C1 C2 C3   (from code/soliton/; needs quadG_<G1>_<C1>_<C2>_<C3>.pkl)
import sys, pickle
import numpy as np, sympy as sp
g1, c1, c2, c3 = [sp.Rational(x) for x in sys.argv[1:5]]
A, B, C = pickle.load(open('quadG_%s.pkl' % '_'.join(a.replace('/', 'o') for a in sys.argv[1:5]), 'rb'))
n = A.shape[0]
basis = []
for a in range(1, 4):
    for b in range(a, 4):
        v = [0]*n; v[4*a + b] = 1; v[4*b + a] = 1; basis.append(v)
for k in range(16, n):
    v = [0]*n; v[k] = 1; basis.append(v)
T = np.array(basis, dtype=float).T
An, Bn, Cn = [np.array(X.tolist(), dtype=float) for X in (A, B, C)]
gt, gs, ga, gv = 2*c1 + c2, 2*c1 - c2, 2*(c1 - c2), 2*c1 + c2 + 3*c3
mass = {'0-': (1 + ga)/g1, '0+': -(gv + 4)/(g1*gv), '1a': (gt - 2)*(ga + 1)/(2*g1*gs),
        '1b': (gt - 2)*(gv + 4)/(4*g1*(gt + c3)), '2a': (gt - 2)/(4*g1), '2b': (gt - 2)/(2*g1*gt)}
print('couplings g1 = %s, c = (%s, %s, %s): g_t = %s, g_s = %s, g_a = %s, g_v = %s' % (g1, c1, c2, c3, gt, gs, ga, gv))
done = set()
for name, m2 in sorted(mass.items(), key=lambda kv: float(kv[1])):
    m2 = float(m2)
    if m2 <= 0: print('%s: m^2 = %.4f <= 0 (tachyon), no oscillation' % (name, m2)); continue
    key = round(m2, 10)
    if key in done: print('%s: m^2 = %.4f, same as above' % (name, m2)); continue
    done.add(key)
    s = 1j*np.sqrt(m2)
    M = (s**2*An + s*(Bn - Bn.T) - Cn) @ T
    u, sv, vh = np.linalg.svd(M)
    null = vh[sv < 1e-8*sv[0]].conj()
    E = []
    for v in null:
        X = T @ v
        E.append(0.25*(m2*np.real(X.conj() @ An @ X) - np.real(X.conj() @ Cn @ X)))
    E = np.array(E)
    # the energy form restricted to the null space: its eigenvalues give the signs of all members of the multiplet
    if len(null):
        X = T @ null.T
        Q = 0.25*(m2*(X.conj().T @ An @ X) - X.conj().T @ Cn @ X); Q = (Q + Q.conj().T)/2
        ev = np.linalg.eigvalsh(Q)
    else:
        ev = []
    print('%s: m^2 = %.4f, null space dim %d (smallest sv ratio %.1e), energy eigenvalues %s -> %s' %
          (name, m2, len(null), sv[-1]/sv[0], np.array2string(np.array(ev), precision=3),
           'ghost' if len(ev) and max(ev) < 0 else ('normal' if len(ev) and min(ev) > 0 else 'mixed/undetermined')))
