# === CCGG semiclassical vacua, draft V12 ===
# code/cosmo/planewave_hel1.mpl
# Plane-wave perturbations of torsion-free de Sitter space and of vacuum B: the helicity-1 sector
# Paper:  Sec. 4.5 (perturbations that vary in space), programme step A3 (notes/STATUS.md)
# Task:   programme step A3 (dispersion relation, sector of the spin-1 ghost)
# Method: As planewave_hel2.mpl, for the components with helicity +-1 about the direction of propagation z
#         (transverse index a = 1, 2). Gauge: symmetric frame perturbation h_[ij] = 0 (Lorentz) and h_{a3} = 0
#         (spatial diffeomorphisms, possible for k <> 0), so that no residual gauge freedom is left and every
#         constraint is kept. Variables: the shift h^a_0 = -h^0_a = N_a (Lagrange multiplier), the boost parts
#         w_{0a3}, w_{03a}, the rotation parts Pi_{a3}, Pi_{3a} (w_{bca} = eps_bcd Pi_da), and the time
#         components w_{0a0}, w_{a30} (Lagrange multipliers); each as u(t) cos(kz) + v(t) sin(kz), 28 functions.
#         The Lagrangian is expanded to second order and averaged over z; with the physical wavenumber p = k/a
#         held fixed (WKB, p >> H) the Euler-Lagrange equations give M(sigma, p) X = 0.
#         Block structure: the Lagrangian and both backgrounds are parity-even, so M splits into blocks that
#         differ by the reflections y -> -y and z -> -z (expected: four blocks of 7 with equal determinants).
#         The blocks are read off from the pattern of non-zero entries of M, not assumed; their determinants are
#         compared, and the common factor Q(sigma, p) is the dispersion relation of helicity 1.
#         Checks: p -> 0 against the spin-1 masses of ds_aniso_masses.mpl; light-cone behaviour at large p.
# Run:    cd code/cosmo && maple -q planewave_hel1.mpl > planewave_hel1.out
read "../_maple/ccgg_core.mpl":
read "../_maple/ccgg_quad.mpl":
eps3 := (i, j, k) -> (i - j)*(j - k)*(k - i)/2:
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

hm := Matrix(4, 4, fill = 0):
wf := Array(1..4, 1..4, 1..4, fill = 0):
setw := proc(A, i, j, k, val) A[i, j, k] := A[i, j, k] + val; A[j, i, k] := A[j, i, k] - val end proc:
fns := []:
for aa from 1 to 2 do                 # transverse index a = 1, 2 -> Array index aa + 1
  ia := aa + 1;
  # shift: h^a_0 = N, h^0_a = -N (symmetric h_{0a} = h_{a0})
  hm[ia, 1] := F(cat(N, aa)); hm[1, ia] := -F(cat(N, aa));
  # boost parts w_{0 a 3} and w_{0 3 a}
  setw(wf, 1, ia, 4, F(cat(pa, aa))); setw(wf, 1, 4, ia, F(cat(pb, aa)));
  # rotation part w_{bcd} = eps_bce Pi_ed with Pi_{a3} = qa, Pi_{3a} = qb
  for b from 2 to 4 do for c2 from 2 to 4 do for dd from 2 to 4 do
    val := eps3(b - 1, c2 - 1, aa)*`if`(dd = 4, F(cat(qa, aa)), 0) + eps3(b - 1, c2 - 1, 3)*`if`(dd = ia, F(cat(qb, aa)), 0);
    if val <> 0 then wf[b, c2, dd] := wf[b, c2, dd] + val end if;
  end do end do end do;
  # time components (multipliers): w_{0 a 0} and w_{a 3 0}
  setw(wf, 1, ia, 1, F(cat(ma, aa))); setw(wf, ia, 4, 1, F(cat(mb, aa)));
  fns := [op(fns), seq(seq(cat(nm, aa, cs), cs in [c, s]), nm in [N, pa, pb, qa, qb, ma, mb])];
end do:
printf("%d functions: %a\n", nops(fns), fns);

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
  printf("%s: M built (%.0f s)\n", label, time() - T0);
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

# dispersion relation: block determinants, their comparison, and the common polynomial Q(sigma, p)
Dispersion := proc(M, label, extra)
  local comps, dets, Q, k, r;
  comps := Blocks(M);
  printf("%s: %d blocks of sizes %a\n", label, nops(comps), map(nops, comps));
  for k from 1 to nops(comps) do printf("   block %d: %a\n", k, [seq(fns[i], i in comps[k])]) end do;
  dets := [seq(numer(normal(eval(Determinant(M[comps[k], comps[k]]), extra))), k = 1..nops(comps))];
  for k from 2 to nops(dets) do
    r := normal(dets[k]/dets[1]);
    printf("   det block %d / det block 1 = %a\n", k, r);
  end do;
  Q := dets[1];
  if Q = 0 then printf("%s: det = 0 identically (residual gauge freedom)\n", label) end if;
  printf("%s: degree of Q in sigma %d, in p %d   (%.0f s)\n", label, degree(Q, sigma), degree(Q, p), time() - T0);
  return Q;
end proc:

smp := {g1 = 7/3, g3 = 5/7, Mp = 1}:
pgrid := [seq(0.02*1.15^j, j = 0..50)]:
# Q = p^k Qr; Qr at p = 0 (homogeneous limit) and the two large-p scalings: sigma = s p (propagating modes,
# phase velocity |s|) and sigma = u p^2 (a real root that grows like p^2)
Asymptotics := proc(Q, label) local k, Qr, Qs, Qu;
  k := ldegree(expand(Q), p); Qr := normal(Q/p^k);
  printf("%s: Q = p^%d Qr, degree of Qr in sigma %d\n", label, k, degree(Qr, sigma));
  printf("   Qr at p = 0: %a\n", factor(eval(Qr, p = 0)));
  Qs := expand(eval(Qr, sigma = s*p));
  printf("   sigma = s p, leading order in p: %a\n", factor(lcoeff(Qs, p)));
  Qu := expand(eval(Qr, sigma = u*p^2));
  printf("   sigma = u p^2, leading order in p: %a\n", factor(lcoeff(Qu, p)));
  return Qr;
end proc:
MaxRe := proc(Qx, pgrid) local pv, rts, mx, worst, pw;
  worst := -infinity; pw := 0;
  for pv in pgrid do
    rts := [fsolve(eval(Qx, p = pv), sigma, complex)];
    mx := max(seq(Re(z), z in rts)); if mx > worst then worst := mx; pw := pv end if;
  end do; return worst, pw end proc:

# ---------- torsion-free de Sitter ----------
M1 := Analyse(H, {lambda = 3*H^2}, "torsion-free de Sitter"):
Q1 := Dispersion(M1, "torsion-free de Sitter", {}):
printf("\ntorsion-free de Sitter, Q(sigma, p) =\n%a\n", factor(Q1));
Q1r := Asymptotics(Q1, "torsion-free de Sitter"):
for lv in [0.40, 0.45, 0.50] do
  Hv := sqrt(lv/3.0);
  mx, pw := MaxRe(eval(Q1, smp union {H = Hv}), pgrid);
  printf("torsion-free de Sitter, lambda = %.2f (H = %.4f): largest Re sigma for 0.02 <= p <= %.0f: %.5f at p = %.3f\n",
         lv, Hv, pgrid[-1], mx, pw);
  rts := [fsolve(eval(Q1, smp union {H = Hv, p = 100.0}), sigma, complex)]:
  printf("   p = 100: Re sigma / H = %s, |Im sigma| / p = %s\n", convert({seq(evalf[3](Re(z)/Hv), z in rts)}, string),
         convert({seq(evalf[3](abs(Im(z))/100.0), z in rts)}, string));
end do:

# ---------- vacuum B: background rates H and Hw (W), lambda from H^2 = kappa, g1 from Eq. (Hc) ----------
kap := (3*(4*Mp^2 + g3)^2 - 64*Mp^2*g1*lambda)/(48*g1*g3):
MB := Analyse(W, {lambda = solve(H^2 - kap, lambda)}, "vacuum B"):
QB := Dispersion(MB, "vacuum B", {g1 = (4*Mp^2 + g3)/(8*W*(W + H))}):
QBr := Asymptotics(QB, "\nvacuum B"):
for lv in [0, 0.2, 0.35] do
  Hv := evalf(sqrt(eval(kap, smp union {lambda = lv})));
  Wv := max(fsolve(eval(8*g1*w^2 + 8*g1*Hv*w - (4*Mp^2 + g3), smp), w));
  mx, pw := MaxRe(eval(QB, {g3 = 5/7, Mp = 1, H = Hv, W = Wv}), pgrid);
  printf("vacuum B, lambda = %.2f (H = %.4f, Hw = %.4f): largest Re sigma for p > 0: %.5f at p = %.3f\n",
         lv, Hv, Wv, mx, pw);
  rts := [fsolve(eval(QB, {g3 = 5/7, Mp = 1, H = Hv, W = Wv, p = 100.0}), sigma, complex)]:
  printf("   p = 100: Re sigma / H = %s, |Im sigma| / p = %s\n", convert({seq(evalf[3](Re(z)/Hv), z in rts)}, string),
         convert({seq(evalf[3](abs(Im(z))/100.0), z in rts)}, string));
end do:
printf("total time %.0f s\n", time() - T0);
save M1, MB, ELSAVE, fns, "planewave_hel1_M.m":   # coefficient matrices M(sigma, p), for planewave_wkb_check.mpl
quit;
