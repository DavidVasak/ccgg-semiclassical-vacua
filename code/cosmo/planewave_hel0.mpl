# === CCGG semiclassical vacua, draft V12 ===
# code/cosmo/planewave_hel0.mpl
# Plane-wave perturbations of torsion-free de Sitter space and of vacuum B: the helicity-0 sector
# Paper:  Sec. 4.5 (perturbations that vary in space), programme step A3 (notes/STATUS.md)
# Task:   programme step A3 (dispersion relation, scalar sector with lapse and constraints)
# Method: As planewave_hel1.mpl, for the components with helicity 0 about the direction of propagation z.
#         Frame h_ij: six components h_00, h_03, h_30, h_33, h_11 + h_22, h_12 - h_21. Lorentz gauge
#         h_[03] = h_[12] = 0 (boost along z, rotation about z). The diffeomorphisms with helicity 0, xi^0 = T and
#         xi^3 = Z (times e^{ikz}), change the frame by
#           delta h^0_0 = dT/dt,  delta h^1_1 = delta h^2_2 = H T,  delta h^3_3 = H T + i k Z,
#           delta h_(03) ~ i k T / a - a dZ/dt.
#         A gauge may be imposed in the action only if it fixes T and Z algebraically (no residual freedom);
#         otherwise an equation of motion is lost. Three gauges are computed:
#           longitudinal  h_33 = h_11 = h_22 = psi, h_(03) = 0   (h_33 - h_11 fixes Z, then h_(03) fixes T)
#           flat          h_11 = h_22 = h_33 = 0, shift h_(03) = B kept   (h_11 fixes T, then h_33 fixes Z)
#           incomplete    h_33 = 0, h_(03) = 0, h_11 = h_22 = psi   (first attempt: h_33 = 0 gives Z = i H T / k,
#                         then h_(03) = 0 is the ODE dT/dt = (k/a)^2 T / H, a residual gauge freedom; kept only
#                         to show that it produces a spurious root)
#         The two complete gauges must give the same dispersion relation; this is the check of the method.
#         Lapse h^0_0 = A in all gauges. Connection (8): boost parts w_033, w_011 + w_022 (bt), w_012 - w_021 (bx);
#         rotation parts Pi_33, Pi_11 + Pi_22 (rt), Pi_12 - Pi_21 (rx) with w_bca = eps_bcd Pi_da; time components
#         w_030, w_120 (multipliers). Each as u(t) cos(kz) + v(t) sin(kz): 20 functions.
#         The Lagrangian is expanded to second order (ccgg_quad.mpl) and averaged over z; with the physical
#         wavenumber p = k/a held fixed (WKB, p >> H) the Euler-Lagrange equations give M(sigma, p) X = 0.
#         The blocks of M are read off from its pattern of non-zero entries (parity-even: frame, w_033, bt, rx,
#         w_030; parity-odd: bx, Pi_33, rt, w_120; each twice, cos <-> sin); distinct determinants are kept.
#         Checks: p -> 0 against the homogeneous masses (0+, 0-, and the helicity-0 parts of 1a, 1b, 2a, 2b of
#         ds_aniso_masses.mpl and iso_perturbations.mpl); behaviour at large p (sigma = s p and sigma = u p^2).
# Run:    cd code/cosmo && maple -q planewave_hel0.mpl > planewave_hel0.out
read "../_maple/ccgg_core.mpl":
read "../_maple/ccgg_quad.mpl":
X := [t, x1, x2, x3]:
cz := cos(kk*x3): sz := sin(kk*x3):
F := f -> f||c(t)*cz + f||s(t)*sz:
T0 := time():

# background vierbein diag(1, a, a, a), connection omega_{0kk} = Wb (frame components); the perturbation is
# e = (1 + ep hm) ebar, omega_{ij k} -> omega_{ij k} + ep wf[i, j, k]; om^i_{j mu} = eta_ii omega_{ij k} e^k_mu
ebar := Matrix(4, 4, [[1, 0, 0, 0], [0, a(t), 0, 0], [0, 0, a(t), 0], [0, 0, 0, a(t)]]):
Background := proc(Wb) local ol0, i, j, k, mu;
  ol0 := Array(1..4, 1..4, 1..4, fill = 0);
  for k from 2 to 4 do ol0[1, k, k] := Wb; ol0[k, 1, k] := -Wb end do;
  return Array(1..4, 1..4, 1..4, (i, j, mu) -> ETA[i, i]*add(ol0[i, j, k]*ebar[k, mu], k = 1..4));
end proc:

# Array index 1 = Lorentz 0, index 2..4 = 1..3; wf[i, j, k] = omega_{ij k} (frame components, antisymmetric in ij)
wf := Array(1..4, 1..4, 1..4, fill = 0):
setw := proc(W, i, j, k, val) W[i, j, k] := W[i, j, k] + val; W[j, i, k] := W[j, i, k] - val end proc:
setw(wf, 1, 4, 4, F(b3)):                                   # w_{0 3 3}
setw(wf, 1, 2, 2, F(bt)): setw(wf, 1, 3, 3, F(bt)):        # w_{0 1 1} + w_{0 2 2}
setw(wf, 1, 2, 3, F(bx)): setw(wf, 1, 3, 2, -F(bx)):       # w_{0 1 2} - w_{0 2 1}
setw(wf, 2, 3, 4, F(r3)):                                   # Pi_33: w_{1 2 3}
setw(wf, 3, 4, 2, F(rt)): setw(wf, 4, 2, 3, F(rt)):        # Pi_11 + Pi_22: w_{2 3 1}, w_{3 1 2}
setw(wf, 3, 4, 3, F(rx)): setw(wf, 4, 2, 2, -F(rx)):       # Pi_12 - Pi_21: w_{2 3 2} = Pi_12, w_{3 1 1} = Pi_21
setw(wf, 1, 4, 1, F(m0)):                                   # w_{0 3 0}
setw(wf, 2, 3, 1, F(m1)):                                   # w_{1 2 0}
conn := [b3, bt, bx, r3, rt, rx, m0, m1]:

# frame perturbation h^i_j (hm[i, j]) and list of functions for each gauge
Ansatz := proc(gauge) local h, fr;
  h := Matrix(4, 4, fill = 0);
  h[1, 1] := F(A);                                          # lapse h^0_0 = A
  if gauge = "longitudinal" then
    h[2, 2] := F(psi); h[3, 3] := F(psi); h[4, 4] := F(psi); fr := [A, psi];
  elif gauge = "flat" then
    h[4, 1] := F(B); h[1, 4] := -F(B); fr := [A, B];        # h^3_0 = B, h^0_3 = -B: symmetric h_03 = h_30 = -B
  elif gauge = "incomplete" then
    h[2, 2] := F(psi); h[3, 3] := F(psi); fr := [A, psi];
  else error "unknown gauge %1", gauge end if;
  return h, [seq(seq(cat(nm, cs), cs in [c, s]), nm in [op(fr), op(conn)])];
end proc:

# M(sigma, p): coefficient matrix of the Euler-Lagrange equations for modes exp(sigma t), frozen p = k/a
ELSAVE := table():
Analyse := proc(Wb, bg, label)
  local om1, Lq, L2, Lav, EL, sub, eqs, M, n, i, j, k, mu;
  global ELSAVE;
  om1 := Array(1..4, 1..4, 1..4, (i, j, mu) -> ETA[i, i]*add(wf[i, j, k]*ebar[k, mu], k = 1..4));
  Lq := QuadLagrangian(ebar, hm . ebar, Background(Wb), om1, X);     # second order only (ccgg_quad.mpl)
  L2 := eval(eval(Lq[3], a = (t -> exp(H*t))), bg);
  Lav := ZAverage(L2, kk, x3);
  printf("%s: averaged quadratic Lagrangian, %d terms   (%.0f s, %.0f MB)\n", label, nops(Lav), time() - T0,
         kernelopts(bytesalloc)/2^20);
  EL := EulerLagrange(Lav, t, map(f -> f(t), fns));
  ELSAVE[label] := EL;                   # exact equations, for planewave_exact.mpl
  n := nops(fns);
  sub := {seq(fns[i] = unapply(cc[i]*exp(sigma*t), t), i = 1..n)};
  eqs := [seq(simplify(eval(eval(EL[i], sub)/exp(sigma*t)*exp(-3*H*t), kk = p*exp(H*t))), i = 1..n)];
  M := Matrix(n, n, (i, j) -> coeff(expand(eqs[i]), cc[j]));
  return M;
end proc:

# connected components of the pattern of non-zero entries (union of row and column couplings)
Blocks := proc(M)
  local n, lab, i, j, changed, NZ, comps, l;
  n := RowDimension(M);
  NZ := Matrix(n, n, (i, j) -> evalb(normal(M[i, j]) <> 0 or normal(M[j, i]) <> 0));
  lab := Array(1..n, i -> i); changed := true;
  while changed do
    changed := false;
    for i from 1 to n do for j from 1 to n do
      if NZ[i, j] and lab[i] <> lab[j] then lab[i] := min(lab[i], lab[j]); lab[j] := lab[i]; changed := true end if;
    end do end do;
  end do;
  comps := [seq([seq(`if`(lab[i] = l, i, NULL), i = 1..n)], l in {seq(lab[i], i = 1..n)})];
  return comps;
end proc:

# block determinants; blocks whose determinants agree up to a constant are listed once
Dispersion := proc(M, label, extra)
  local comps, dets, Qs, k, j, r, found, i;
  comps := Blocks(M);
  printf("%s: %d blocks of sizes %a\n", label, nops(comps), map(nops, comps));
  for k from 1 to nops(comps) do printf("   block %d: %a\n", k, [seq(fns[i], i in comps[k])]) end do;
  dets := [seq(numer(normal(eval(Determinant(M[comps[k], comps[k]]), extra))), k = 1..nops(comps))];
  Qs := [];
  for k from 1 to nops(dets) do
    if dets[k] = 0 then printf("   block %d: det = 0 identically (residual gauge freedom)\n", k); next end if;
    found := false;
    for j from 1 to nops(Qs) do
      r := normal(dets[k]/Qs[j][1]);
      if not has(r, {sigma, p}) then found := true; printf("   block %d: det = %a * Q%d\n", k, r, j); break end if;
    end do;
    if not found then Qs := [op(Qs), [dets[k], k]];
      printf("   block %d: new Q%d, degree in sigma %d, in p %d\n", k, nops(Qs), degree(dets[k], sigma), degree(dets[k], p)) end if;
  end do;
  return [seq(q[1], q in Qs)], [seq([seq(fns[i], i in comps[q[2]])], q in Qs)];
end proc:

# Q = p^k Qr; Qr at p = 0 (homogeneous limit) and the two large-p scalings: sigma = s p (propagating modes,
# phase velocity |s|) and sigma = u p^n for the root that leaves the light cone (n read off from the Newton polygon)
Asymptotics := proc(Q, label) local k, Qr, Qs, Qu, n;
  k := ldegree(expand(Q), p); Qr := normal(Q/p^k);
  printf("%s: Q = p^%d Qr, degree of Qr in sigma %d\n", label, k, degree(Qr, sigma));
  printf("   Qr at p = 0: %a\n", factor(eval(Qr, p = 0)));
  Qs := expand(eval(Qr, sigma = s*p));
  printf("   sigma = s p, leading order in p: %a\n", factor(lcoeff(Qs, p)));
  for n in [2, 4] do
    Qu := expand(eval(Qr, sigma = u*p^n));
    printf("   sigma = u p^%d, leading order in p: %a\n", n, factor(lcoeff(Qu, p)));
  end do;
  return Qr;
end proc:

smp := {g1 = 7/3, g3 = 5/7, Mp = 1}:
pgrid := [seq(0.02*1.15^j, j = 0..50)]:
MaxRe := proc(Qx, pgrid) local pv, rts, mx, worst, pw, z;
  worst := -infinity; pw := 0;
  for pv in pgrid do
    rts := [fsolve(eval(Qx, p = pv), sigma, complex)];
    mx := max(seq(Re(z), z in rts)); if mx > worst then worst := mx; pw := pv end if;
  end do; return worst, pw end proc:
Report := proc(Q, vals, Hv, label) local mx, pw, rts, z;
  mx, pw := MaxRe(eval(Q, vals), pgrid);
  printf("%s: largest Re sigma for 0.02 <= p <= %.0f: %.5f at p = %.3f\n", label, pgrid[-1], mx, pw);
  rts := [fsolve(eval(Q, vals union {p = 100.0}), sigma, complex)]:
  printf("   p = 100: Re sigma / H = %s, |Im sigma| / p = %s\n", convert({seq(evalf[3](Re(z)/Hv), z in rts)}, string),
         convert({seq(evalf[3](abs(Im(z))/100.0), z in rts)}, string));
end proc:

# compare the dispersion polynomials of a gauge with those of the longitudinal gauge
Compare := proc(Qs, Qref, label) local j, l, r, fnd;
  for j from 1 to nops(Qs) do
    fnd := false;
    for l from 1 to nops(Qref) do
      r := factor(normal(Qs[j]/Qref[l]));
      if not has(r, sigma) then printf("   %s Q%d = (%a) * longitudinal Q%d\n", label, j, r, l); fnd := true; break end if;
    end do;
    if not fnd then
      printf("   %s Q%d differs from every longitudinal Q; Q%d / longitudinal Q%d = %a\n", label, j, j, j,
             factor(normal(Qs[j]/Qref[min(j, nops(Qref))])));
    end if;
  end do;
end proc:

kap := (3*(4*Mp^2 + g3)^2 - 64*Mp^2*g1*lambda)/(48*g1*g3):
QdS := table(): QBt := table(): MdS := table(): MBt := table(): FN := table():
for gauge in ["longitudinal", "flat", "incomplete"] do
  hm, fns := Ansatz(gauge);
  printf("\n================ gauge: %s, %d functions: %a\n", gauge, nops(fns), fns);

  # ---------- torsion-free de Sitter ----------
  lbl := cat("torsion-free de Sitter, ", gauge);
  M1 := Analyse(H, {lambda = 3*H^2}, lbl):
  Q1, nm1 := Dispersion(M1, lbl, {}):
  QdS[gauge] := Q1; MdS[gauge] := M1; FN[gauge] := fns;
  if gauge <> "longitudinal" then Compare(Q1, QdS["longitudinal"], gauge) end if;
  for j from 1 to nops(Q1) do
    if gauge = "longitudinal" then printf("\n%s, Q%d (block %a) =\n%a\n", lbl, j, nm1[j], factor(Q1[j])) end if;
    Asymptotics(Q1[j], sprintf("%s, Q%d", lbl, j));
    for lv in [0.40, 0.45, 0.50] do
      Hv := sqrt(lv/3.0);
      Report(Q1[j], smp union {H = Hv}, Hv, sprintf("   Q%d, lambda = %.2f (H = %.4f)", j, lv, Hv));
    end do;
  end do:

  # ---------- vacuum B: background rates H and Hw (W), lambda from H^2 = kappa, g1 from Eq. (Hc) ----------
  lbl := cat("vacuum B, ", gauge);
  MB := Analyse(W, {lambda = solve(H^2 - kap, lambda)}, lbl):
  QB, nmB := Dispersion(MB, lbl, {g1 = (4*Mp^2 + g3)/(8*W*(W + H))}):
  QBt[gauge] := QB; MBt[gauge] := MB;
  if gauge <> "longitudinal" then Compare(QB, QBt["longitudinal"], gauge) end if;
  for j from 1 to nops(QB) do
    Asymptotics(QB[j], sprintf("\n%s, Q%d (block %a)", lbl, j, nmB[j]));
    for lv in [0, 0.2, 0.35] do
      Hv := evalf(sqrt(eval(kap, smp union {lambda = lv})));
      Wv := max(fsolve(eval(8*g1*w^2 + 8*g1*Hv*w - (4*Mp^2 + g3), smp), w));
      Report(QB[j], {g3 = 5/7, Mp = 1, H = Hv, W = Wv}, Hv,
             sprintf("   Q%d, lambda = %.2f (H = %.4f, Hw = %.4f)", j, lv, Hv, Wv));
    end do;
  end do:
  printf("(%.0f s)\n", time() - T0);
end do:
save QdS, QBt, MdS, MBt, FN, ELSAVE, kap, "planewave_hel0.m":   # Q and M(sigma, p) of all gauges, for planewave_wkb_check.mpl
printf("total time %.0f s\n", time() - T0);
quit;
