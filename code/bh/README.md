# Search for a static black hole inside vacuum B (CCGG, g1 = 7/3, g3 = 5/7, lambda = 0, Mp = 1)

Equations: `../mod/static_EL_c3.pkl` with c1 = g3/2, c2 = c3 = 0. Parity-odd functions w4, w6, w7, w8 set to zero
(their equations vanish identically).

1. `checkB.py`: A and B in static coordinates in closed form,
   F^2 = 1/G^2 = 1 - H^2 r^2, torsion vector v = (3/2) d ln Omega with ln Omega = (c - H) t_cosmic,
   t_cosmic = T + ln(1 - H^2 r^2)/(2H), i.e. z = beta/F, u = phi/G, phi = -beta H r/F^2, beta = c - H.
   All eight reduced equations vanish (residuals 1e-16).
2. `sds_test*.py`: Schwarzschild-de Sitter metric with gradient vector torsion. The w3 equation gives
   M beta = 0, the w1 equation gives M = 0. No black hole with an SdS metric and vector torsion.
3. `nullcount2.py`: dimension of the local space of static solutions near B (Taylor series of the
   linearised equations at r0 = 1/2, stable in the order N):
   - gradient vector torsion: 2 (b0 family of V05, time rescaling)
   - general vector torsion (u, z free): 2
   - full parity-even sector {F, G, w1, w2, w3, w5}, tensor torsion included: 11
   Pure vector torsion admits no mass deformation of B. A black hole in B needs tensor torsion.
4. Next: Frobenius analysis at a black-hole horizon and at the cosmological horizon in the even sector,
   in a horizon-regular (boosted) frame; count D_h + D_c - 11 - 1 (gauge) for the dimension of the
   black-hole family; then shoot between the horizons.

## 18 Nov evening: continuation in lambda (bhL.py, contL.py, bifscan.py, bifdet.py)
- Horizon-regular EF equations with general lambda (ef_EL_lam.pkl); B and SdS reproduced exactly at any lambda.
- Shooting pipeline validated on exact SdS: matching residual 1e-12 (N=16, start offset 0.2 rho, rtol 1e-12).
- Direct shooting for a black hole inside B (lambda = lambda_c - 0.02, rh = 0.3, guess SdS + B torsion) stalls at |R| = 0.15.
- Zero-mode search on SdS (rh = 0.3, rm = 1.0): gauge-fixed 8x8 matching determinant vs lambda:
  0.20: -1.4e3 | 0.25: +4.3e3 | 0.26: -2.8e2 (cond 5.7e6) | 0.27..0.545: negative, smooth (no zero near lambda_c = 0.379).
  => static torsion modes regular at both horizons exist at lambda* in (0.25, 0.26) and in (0.20, 0.25).
  => no bifurcation at lambda_c: the black hole inside B does not branch off SdS there (for rh = 0.3).
- Next: follow the branches bifurcating at lambda* (SdS with torsion hair) nonlinearly; check whether they connect to a black hole inside B at lambda = 0.
- Bisection (branch.py): lambda* = 0.2591 for rh = 0.3 (smallest sv 5.5e-5, next 1.6e-2); zero mode mainly torsion at the
  black-hole horizon (a1_1, a2_1), small change at the cosmological horizon (P0, rc). Saved in bif.pkl.
- probe.py (SdS + eps * zero mode, least squares, 45 evaluations each):
  lambda* - 0.004: eps=+0.05 -> |R| 2.5e-5, distance from SdS 0.030 ; eps=-0.05 -> |R| 8.8e-7, distance 0.019
  lambda* + 0.004: eps=+0.05 -> |R| 3.2e-7, distance 0.039
  => torsionful static black holes exist near lambda* (torsion hair on SdS); branch structure (pitchfork vs transcritical) not yet settled.
- Cost: about 3 s per shooting residual (series order 16), about 3-4 min per converged point.
  Following the branch to lambda = 0 needs about 25-50 points, i.e. 2-3 h, better with a faster series solver.
## 19 Nov night: gauge-fixed amplitude continuation (cont_amp.py, branch_state_amp.pkl)
- time scale fixed by sigma(r_h)=1; continuation in zero-mode amplitude A.
- A=0 lambda=0.25906 | A=0.010 lambda=0.28828 | A=0.023 lambda=0.33929 | A=0.027 lambda=0.35497 | A=0.032 lambda=0.37416
- steps at A=0.036 (lambda 0.387) and 0.039 (lambda 0.400) just missed |R|<1e-4.
- last point: contortion max 0.012, metric deviation <= 1e-4 (accuracy level).
- => branch moves to larger lambda towards and probably beyond lambda_c; black hole inside B is not on it. V03 written.
## 19 Nov morning: corrected branch (newton_core.py, cont_clean*.py, cont_rh*.py, polish*.py)
- V03 branch was unconverged (|R| ~ 1e-4). Near the branch dF/dlambda ~ 5e-5 at A = 0.03, so |F| = 1e-7 still allows
  a lambda error of 2e-3. Newton/Broyden corrector with FD step 1e-2 for 10*lambda; points polished to |F| <= 3e-9.
- rh = 0.3: lambda_b = 0.3667; branch lambda = lambda_b - 0.0124 A for -0.37 <= A <= 0.072 (straight to 1e-5). pol_A.pkl
- metric deviation from SdS: 3.4e-4 (A = 0.072), 1.7e-3 (A = -0.37); hair mostly Delta a2, 0.125 at r_h, e-fold 0.06.
- lambda at A = 0.03 vs rh (pol_R2.pkl + pol_A): 0.22: 0.38693 | 0.235: 0.38160 | 0.25: 0.37712 | 0.27: 0.37216 |
  0.28: 0.37003 | 0.285: 0.36904 | 0.29: 0.36809 | 0.30: 0.36633 | 0.31: 0.36472 | 0.34: 0.36064 | 0.36: 0.35844 |
  0.38: 0.35656 | 0.40: 0.35494 | 0.43: 0.35293 | 0.46: 0.35131.  lambda_b = value + 0.0004; crosses lambda_c at rh* ~ 0.245.
- far field (farfield2.py): torsion beyond r_c grows as r^(sigma_v/H), sigma_v/H = 0.22; sign of A; A < 0 has the sign of B.
- old lambda* = 0.259 (8x8 minor) and the svd scans were artefacts / noise dominated.
- direct BH-in-B (bhB.py, lam = 0, rh = 0.1, guess SdS(H_B) + B torsion): LM stalls at |F| = 0.82.
- de Sitter spectrum (review/ds_thresh*.py): m^2 linear in H^2; thresholds lambda_2 = 0.2066 (2a, 2b), lambda_1b = 0.2965,
  lambda_1a = 0.3542, lambda_c = 0.3788, lambda_ax = 0.5510.
- figures: figs_v04.py -> sv4/fig_branch.pdf, fig_hairy.pdf, fig_dsmasses.pdf. Paper V04 in sv4/.
## 19 Nov, V05
- testpart.py: mass function, photon sphere, static radius, shadow, redshift (Table 4 of V05). No stable circular orbits
  (lambda M^2 = 8.2e-3 > 7.11e-4, threshold reproduced numerically).
- robust.py: A = -0.37 with r_m = 0.7 / 1.4 and N = 15: lambda changes <= 2.2e-7.
- lsqres.py: all nine equations hold to 1.6e-9 along the solution (term size 40).
- Delta a2(r_h) = -0.509 A at r_h = 0.3.
