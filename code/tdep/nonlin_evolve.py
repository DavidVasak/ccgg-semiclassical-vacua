# === CCGG semiclassical vacua, draft V12 ===
# code/tdep/nonlin_evolve.py
# Nonlinear radial evolution of a perturbed small Schwarzschild-de Sitter black hole (end state of the instability)
# Paper:  not in the text of V11 (end state of the radial instability of small black holes, preliminary)
# Task:   V11-T11 (notes/V11_tasks.md)
# Method: nonlin_core.py: the nine nonlinear equations in the ingoing gauge, Chebyshev collocation in r on
#         [r_in, r_out] (r_in inside the black-hole horizon, where all characteristics leave the domain; r_out in the
#         static region), BDF2 in the null time v, Gauss-Newton on all nine equations at every node (least squares)
#         plus boundary rows at r_out: h, a1 and their r-derivatives held at the background values, except for a
#         short Gaussian pulse in h(r_out) of amplitude EPS that seeds the perturbation (it enters along the ingoing
#         null slices). The growing mode decays outward like exp(-2 Omega r_*), so the outer rows act far from it;
#         checked by varying r_out. Diagnostics per step: amplitude max_r |U - U_SdS| per field, the rms residual of
#         each equation, apparent horizon (h/s^2 = 0... the zero of h), and the mass function.
# Run:    python3 nonlin_evolve.py G3 RH N ROUT DV VEND EPS TAG   (from code/tdep/; writes nonlin_<TAG>.pkl)
import sys, time, pickle, numpy as np
sys.path.insert(0, '.')
from nonlin_core import Equations, Grid, Stepper, sds, horizons, couplings, KEYS

G1 = 7/3


def run(g3, rh, N, rout, dv, vend, eps, tag, U_tele=0.0, rin_f=0.9, every=5, pulse=(0.05, 0.015), maxnewton=8,
        verbose=True):
    lam = 0.5*(max(3*(4 + g3)/(16*G1), 3*(2 - g3)*(1 + g3)/(8*G1)) + 3*(1 + g3)/(4*G1))
    rc, kh, kc = horizons(rh, lam)
    E = Equations(G1, lam, couplings(g3, U_tele))
    G = Grid(N, rin_f*rh, rout); n = N + 1; r = G.r
    st = Stepper(E, G)
    Ubg = sds(r, rh, lam); Z = 0*Ubg
    cV = 3/(2*dv); cA = cV**2
    J0 = st.jacobian(Ubg, Z, Z, cV, cA)
    wrow = 1/np.maximum(np.linalg.norm(J0, axis=1), 1e-300)
    D1 = G.D1
    # discrete static solution: SdS corrected on the grid (static equations + the same outer rows)
    Ua = Ubg.copy()
    for it in range(10):
        R = st.residual(Ua, Z, Z).ravel()*wrow; J = st.jacobian(Ua, Z, Z, 0.0, 0.0)*wrow[:, None]
        Rb = np.array([Ua[0, 0] - Ubg[0, 0], (D1 @ Ua[0])[0] - (D1 @ Ubg[0])[0], Ua[2, 0] - Ubg[2, 0], (D1 @ Ua[2])[0] - (D1 @ Ubg[2])[0]])
        Jb = np.zeros((4, 6*n)); Jb[0, 0] = 1; Jb[1, 0:n] = D1[0]; Jb[2, 2*n] = 1; Jb[3, 2*n:3*n] = D1[0]
        d = np.linalg.lstsq(np.vstack([J, Jb]), -np.concatenate([R, Rb]), rcond=None)[0]
        Ua = Ua + d.reshape(6, n)
        if np.abs(d).max() < 1e-13: break
    if verbose: print('discrete static solution: max |U - SdS| per field', ' '.join('%.1e' % x for x in np.abs(Ua - Ubg).max(axis=1)), flush=True)
    Usds = Ubg; Ubg = Ua
    hb_out, hb1_out = Ubg[0, 0], (D1 @ Ubg[0])[0]
    a1b_out, a1b1_out = Ubg[2, 0], (D1 @ Ubg[2])[0]

    def bc_rows(U, v):
        p = eps*np.exp(-((v - pulse[0])/pulse[1])**2)
        R = np.array([U[0, 0] - hb_out - p, (D1 @ U[0])[0] - hb1_out, U[2, 0] - a1b_out, (D1 @ U[2])[0] - a1b1_out])
        Jb = np.zeros((4, 6*n)); Jb[0, 0] = 1; Jb[1, 0:n] = D1[0]; Jb[2, 2*n] = 1; Jb[3, 2*n:3*n] = D1[0]
        return R, Jb
    wb = 1.0
    hist = [(Ubg.copy(), Z.copy()), (Ubg.copy(), Z.copy())]    # (U, V) at levels n-1, n
    v = 0.0; out = []; t0 = time.time(); k = 0
    while v < vend - 1e-12:
        v += dv; k += 1
        (Um, Vm), (Un, Vn) = hist
        U = 2*Un - Um                                       # predictor
        dprev = np.inf
        for it in range(maxnewton):
            V = (3*U - 4*Un + Um)/(2*dv); A = (3*V - 4*Vn + Vm)/(2*dv)
            R = st.residual(U, V, A).ravel()*wrow
            J = st.jacobian(U, V, A, cV, cA)*wrow[:, None]
            Rb, Jb = bc_rows(U, v)
            Rt = np.concatenate([R, wb*Rb]); Jt = np.vstack([J, wb*Jb])
            d = np.linalg.lstsq(Jt, -Rt, rcond=None)[0]
            U = U + d.reshape(6, n)
            dn = np.abs(d).max()
            if dn < 1e-10 or (it >= 2 and dn > 0.5*dprev): break     # converged, or stagnating at the round-off floor
            dprev = dn
        V = (3*U - 4*Un + Um)/(2*dv); A = (3*V - 4*Vn + Vm)/(2*dv)
        R = st.residual(U, V, A)*wrow.reshape(9, n)
        hist = [(Un, Vn), (U, V)]
        dU = U - Ubg
        amp = np.abs(dU).max(axis=1)
        # apparent horizon: zeros of h on the slice (h/s^2 = -g^rr); r decreases with the index
        rah = []
        for i in np.where(np.sign(U[0, :-1]) != np.sign(U[0, 1:]))[0]:
            h0, h1 = U[0, i], U[0, i + 1]; rah.append(float(r[i] + (r[i + 1] - r[i])*h0/(h0 - h1)))
        # Misner-Sharp mass m = (r/2)(1 - h/s^2 - lam r^2/3) at 1, 1.5, 2, 4 r_h
        mfun = (r/2)*(1 - U[0]/U[1]**2 - lam*r**2/3)
        mprobe = [float(np.interp(f*rh, r[::-1], mfun[::-1])) for f in (1.0, 1.5, 2.0, 4.0)]
        ih = int(np.argmin(np.abs(r - rh)))
        at15 = np.array([np.interp(1.5*rh, r[::-1], dU[k, ::-1]) for k in range(6)])
        rec = dict(v=v, amp=amp, at_rh=dU[:, ih].copy(), at15=at15, m=mprobe, h_in=float(U[0, -1]), s_min=float(U[1].min()),
                   dnewton=float(np.abs(d).max()), res=np.sqrt((R**2).mean(axis=1)), newton=it + 1, rah=rah,
                   resb=np.abs(bc_rows(U, v)[0]).max())
        if k % every == 0 or not np.all(np.isfinite(amp)):
            rec['U'] = U.copy()
        out.append(rec)
        if verbose and (k % every == 0):
            print('v = %.4f (%.2f/kappa_h)  amp ' % (v, v*kh) + ' '.join('%s %.2e' % (KEYS[i], amp[i]) for i in range(6)) +
                  '  res %.0e nwt %d  r_AH %s  h_in %.3f  m(1,1.5,2,4 r_h) %s  (%.0f s)' % (rec['res'].max(), it + 1,
                  ','.join('%.5f' % x for x in rah), rec['h_in'], ' '.join('%.5f' % x for x in mprobe), time.time() - t0), flush=True)
        if not np.all(np.isfinite(amp)) or amp.max() > 1e3:
            print('stopped: amplitude %s' % amp, flush=True); break
        if rec['h_in'] > -1e-3 or rec['s_min'] < 0.02:
            print('stopped at v = %.4f: h(r_in) = %.4f, min s = %.4f' % (v, rec['h_in'], rec['s_min']), flush=True)
            rec['U'] = U.copy(); break
    meta = dict(g3=g3, g1=G1, lam=lam, rh=rh, rc=rc, kh=kh, N=N, rout=rout, rin=rin_f*rh, dv=dv, eps=eps, U_tele=U_tele,
                r=r, Ubg=Ubg, Usds=Usds, pulse=pulse)
    pickle.dump(dict(meta=meta, out=out), open('nonlin_%s.pkl' % tag, 'wb'))
    return meta, out


if __name__ == '__main__':
    g3, rh, N, rout, dv, vend, eps = map(float, sys.argv[1:8]); tag = sys.argv[8]
    rin_f = float(sys.argv[9]) if len(sys.argv) > 9 else 0.9
    run(g3, rh, int(N), rout, dv, vend, eps, tag, rin_f=rin_f, every=20)
