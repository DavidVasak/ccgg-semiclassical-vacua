# === CCGG semiclassical vacua, draft V12 ===
# bh/bhB_branch_summary.py
# Table of the branch of black holes with the torsion of vacuum B (results of bhB_finite.py)
# Paper:  Sec. 5.5 (the black hole inside vacuum B, Fig. bhB), App. F
# Task:   V11-T5 (notes/T5_bhB.md)
# Method: Reads bhB_prof_<TAG>.pkl (profiles with lambda solved for) or bhB_g3t_<TAG>.pkl (continuation in g3) and
#         prints for every converged point (|R|_2 < 1e-6): g3, hair chi = a2(r_h), lambda, lambda_c - lambda,
#         beta0 = H_omega - H of vacuum B at that lambda, chi/beta0 and chi r_h (hair rapidity scale), the torsion
#         a2 at r_c (outgoing frame) against B's beta0/(1 + H r_c), 1/r_c against H_B, and the largest deviation of
#         h/sigma^2 on the shooting nodes from Schwarzschild-de Sitter with the same two horizons.
# Run:    python3 bhB_branch_summary.py PKL [PKL ...]   (from code/bh/)
import sys, pickle
import numpy as np
sys.path.insert(0, '.')
from bhB_finite import vacB

def rows(fn):
    D = pickle.load(open(fn, 'rb'))
    pts = D['prof'] if 'prof' in D else D['track']
    for e in pts:
        if e['R2'] > 1e-6: continue
        g3 = e.get('g3', D.get('G3')); G1 = D['G1']; rh = D['rh']; lam = e['lam']; z = e['z']; K = D['K']
        H, Hw, b0 = vacB(G1, g3, lam); lamc = 3*(4 + g3)/(16*G1); rc = z[4]
        r = np.array(D['nodes'][1:]); Y = np.array([z[9 + 10*k: 19 + 10*k] for k in range(K - 1)])
        f = Y[:, 0]/Y[:, 2]**2
        M, Kc = np.linalg.solve(np.array([[2/rh, rh**2], [2/rc, rc**2]]), [1, 1])
        dev = np.abs(f - (1 - 2*M/r - Kc*r**2)).max()
        yield (g3, e['chi'], lam, lamc - lam, b0, e['chi']/b0 if b0 else np.nan, e['chi']*rh, e['dc'][3, 0],
               b0/(1 + H*rc), 1/rc, H, dev, rh)

if __name__ == '__main__':
    print('   g3      r_h     chi        lambda      lam_c-lam   beta0      chi/beta0  chi r_h   a2_out(r_c)  B: b0/(1+Hr_c)  1/r_c   H_B     max|dh/s^2|')
    for fn in sys.argv[1:]:
        print('# ' + fn)
        for q in rows(fn):
            g3, chi, lam, dl, b0, rat, cr, a2c, a2B, irc, H, dev, rh = q
            print('%7.4f %6.3f %9.5f %11.7f %10.6f %+10.6f %9.2f %8.4f %+11.6f %+13.6f %8.5f %7.5f %9.2e'
                  % (g3, rh, chi, lam, dl, b0, rat, cr, a2c, a2B, irc, H, dev))
