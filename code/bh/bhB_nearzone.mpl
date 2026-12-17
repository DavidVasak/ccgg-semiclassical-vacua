# === CCGG semiclassical vacua, draft V12 ===
# code/bh/bhB_nearzone.mpl
# A small black hole inside vacuum B: the near zone is Schwarzschild with a boost of the connection
# Paper:  Sec. 5.5 (the black hole inside vacuum B)
# Task:   V11-T5 (notes/V11_tasks.md)
# Method: (1) Vacuum B in the ingoing EF frame (formulas of bh/guess.pkl, M = 0) is checked to solve the static
#         equations BG of tdep_derive_general.txt (CCGG: c1 = g3/2, c2 = c3 = 0), and its connection is compared with
#         that of torsion-free de Sitter with the same H: near the centre the difference is a boost of the connection
#         alone, Delta P = -beta Q, Delta Q = -beta P, Delta a2 = -beta', with beta = beta0 r (1 + O(H r)),
#         beta0 = H_omega - H.
#         (2) In the small-hole limit (r_h = 1, g1 -> infinity) the static limit system Ls of smallhole_static.mpl
#         closes on the boost subspace for every g3 (smallhole_tower.mpl): beta = t^2 u(t), t = r_h/r, u solves Gauss's
#         equation with c = 4, a, b = 2 -+ sqrt(2 + 4/g3). At t = 0 its exponents are 0 (beta ~ 1/r^2) and -3
#         (beta ~ r, the torsion of B); at the horizon t = 1 they are 0, 0 (one regular, one logarithmic solution).
#         The solution regular at the horizon is u_h = 2F1(a, b; 1; 1 - t); by DLMF 15.4.23 it grows at t -> 0 as
#         C1 t^-3 with C1 = Gamma(3)/(Gamma(a) Gamma(b)). Matching beta -> beta0 r fixes the amplitude, beta = (beta0
#         r_h/C1) t^2 u_h, and the hair at the horizon chi = Delta a2(r_h) = -beta'(r_h) = 2 Gamma(a) Gamma(b) beta0/g3.
#         Checks: u_h solves the equation (series at t = 1 to high order), the multiplier e2 is regular at the
#         horizon, C1 against a direct evaluation at small t, the full boost vector solves all eight equations of Ls
#         (numerically at several radii), and C1 = 0 exactly at the tower g3 = 4/((n+2)^2 - 2).
#         CAUTION (13 Dec 2026): the resulting prediction chi/beta0 = 2 Gamma(a) Gamma(b)/g3 is NOT confirmed by the full
#         equations at finite size (bhB_finite.py: chi/beta0 = 47 ... 119 at g3 = 10, growing like 1/r_h). The limit
#         system used here has lambda = 0, but g1 lambda = O(1) enters the boost sector (see notes/T5_bhB.md). The exact
#         facts (B = de Sitter + boost near the centre, closure of the boost subspace, C1) stand.
# Run:    cd code/bh && maple -q bhB_nearzone.mpl > bhB_nearzone.out   (about a second)
interface(quiet = true): with(LinearAlgebra): Digits := 30:

# ---------------------------------------------------------------------------------------------------------------
# 1. Vacuum B in the ingoing frame, exact solution, and its contortion near the centre
# ---------------------------------------------------------------------------------------------------------------
KEYS := [h, s, a1, a2, P, Q]:
lc := {}:
BGeq := table():
fd := fopen("../tdep/tdep_derive_general.txt", READ): line := readline(fd):
while line <> 0 do
  sp := StringTools[Split](line, " "):
  if sp[1] = "BG" then BGeq[sp[2]] := parse(StringTools[Join](sp[3..-1], " ")) end if;
  line := readline(fd);
end do: fclose(fd):
NAMES := ["E00", "E01", "E10", "E11", "rho", "a1", "a2", "P", "Q"]:
# vacuum B (M = 0) and Schwarzschild-de Sitter (beta = 0) in the ingoing frame, sigma = 1 (bh/guess.pkl, 'in')
Hs := 'Hs': bs := 'bs': Ms := 'Ms':
gin := [h0(r) = 1 - 2*Ms/r - Hs^2*r^2, s0(r) = 1,
        a10(r) = (Hs*r^3*(Hs + bs) - Ms)/r^2,
        a20(r) = bs/(Hs*r - 1),
        P0(r) = (-Hs^3*r^4/2 - Hs^2*bs*r^4/2 + Hs^2*r^3/2 - Hs*Ms*r + Hs*bs*r^3 + Ms - bs*r^2)/(r*(Hs*r - 1)),
        Q0(r) = (Hs^3*r^4/2 + Hs^2*bs*r^4/2 - Hs^2*r^3/2 + Hs*Ms*r - Hs*bs*r^3 - Hs*r^2 - Ms + r)/(r*(Hs*r - 1))]:
subsB := proc(ex) eval(ex, {seq(lhs(q) = rhs(q), q = gin)}) end proc:
# B: H^2 = kappa, H_omega = -H/2 + sqrt(H^2/4 + (4 + g3)/(8 g1)), beta = H_omega - H, lambda from kappa
G1n := 7/3:
for G3n in [5/7, 3] do
  lamn := 0: kap := (3*(4 + G3n)^2 - 64*G1n*lamn)/(48*G1n*G3n): Hn := sqrt(kap):
  Hwn := -Hn/2 + sqrt(Hn^2/4 + (4 + G3n)/(8*G1n)): bn := Hwn - Hn:
  par := {g1 = G1n, c1 = G3n/2, c2 = 0, c3 = 0, lam = lamn, Hs = Hn, bs = bn, Ms = 0}:
  res := [seq(evalf(eval(eval(subsB(BGeq[nm]), par), r = 3/10)), nm = NAMES)]:
  printf("1. g1 = 7/3, g3 = %a, lam = 0: H = %.10f, beta0 = H_omega - H = %.10f; residuals of the nine static equations on B at r = 0.3: max %.1e\n",
         G3n, evalf(Hn), evalf(bn), max(map(abs, res)));
  # SdS with H of B and M = 1/20 (beta = 0) does not solve the equations at lam = 0 (it would at lam = 3 H^2):
  par2 := {g1 = G1n, c1 = G3n/2, c2 = 0, c3 = 0, lam = 3*kap, Hs = Hn, bs = 0, Ms = 1/20}:
  res2 := [seq(evalf(eval(eval(subsB(BGeq[nm]), par2), r = 3/10)), nm = NAMES)]:
  printf("   check of the code: SdS (M = 1/20, lam = 3 H^2) residual max %.1e\n", max(map(abs, res2)));
end do:
# contortion of B relative to de Sitter with the same H, ingoing frame, M = 0
dA2 := normal(eval(rhs(gin[4]), Ms = 0) - eval(rhs(gin[4]), {Ms = 0, bs = 0})):
dP := normal(eval(rhs(gin[5]), Ms = 0) - eval(rhs(gin[5]), {Ms = 0, bs = 0})):
dQ := normal(eval(rhs(gin[6]), Ms = 0) - eval(rhs(gin[6]), {Ms = 0, bs = 0})):
P0dS := eval(rhs(gin[5]), {Ms = 0, bs = 0}): Q0dS := eval(rhs(gin[6]), {Ms = 0, bs = 0}):
printf("1b. contortion of B against de Sitter (ingoing frame):\n    Delta a2 = %a\n    Delta P = %a\n    Delta Q = %a\n",
       factor(dA2), factor(dP), factor(dQ));
printf("    series at r = 0: Delta a2 = %a, Delta P = %a, Delta Q = %a\n",
       convert(series(dA2, r = 0, 3), polynom), convert(series(dP, r = 0, 4), polynom), convert(series(dQ, r = 0, 4), polynom));
printf("    de Sitter background near r = 0: P = %a, Q = %a\n",
       convert(series(P0dS, r = 0, 3), polynom), convert(series(Q0dS, r = 0, 3), polynom));
printf("    => near the centre B is de Sitter plus a boost of the connection alone, Delta P = -beta Q, Delta a2 = -beta', with\n");
printf("       beta = bs r + O(H r^2): -beta*Q0 - Delta P = %a, -Delta a2 - diff(bs r, r) = %a\n",
       convert(series(-bs*r*Q0dS - dP, r = 0, 3), polynom), convert(series(-dA2 - bs, r = 0, 2), polynom));

# ---------------------------------------------------------------------------------------------------------------
# 2. Near zone: boost subspace of the static limit system (r_h = 1)
# ---------------------------------------------------------------------------------------------------------------
Ls := Matrix(8, 8):
fd := fopen("../sds/smallhole_static_matrices.txt", READ): line := readline(fd):
while line <> 0 do
  if length(line) > 2 and line[1..2] = "L " then
    sp := StringTools[Split](line, " "): Ls[parse(sp[2]), parse(sp[3])] := parse(StringTools[Join](sp[4..-1], " "));
  end if; line := readline(fd);
end do: fclose(fd):
# boost subspace (smallhole_tower.mpl): ds = da1 = 0, dQ = beta/(2r), dP = (2r - 1) dQ, e1 = -2 (r - 1)^2 e2,
# beta' = (g3 r^2 (r - 1) e2 - 4 beta)/(g3 r), i.e. e2 = (g3 r beta' + 4 beta)/(g3 r^2 (r - 1))
ode := g3*r^2*(r - 1)*diff(b(r), r, r) + g3*r*(2*r - 1)*diff(b(r), r) + (-2*g3*r + 2*g3 + 4)*b(r):
nu := sqrt(2 + 4/g3): aa := 2 - nu: bb := 2 + nu:
uh := t -> hypergeom([aa, bb], [1], 1 - t):
# (a) u_h solves the equation: Taylor series in (1 - t) to order 12 at a generic g3
for G3n in [5/7, 3] do
  tt := 1 - x: ser := convert(series(hypergeom([eval(aa, g3 = G3n), eval(bb, g3 = G3n)], [1], x), x = 0, 14), polynom):
  bser := eval(tt^2*ser, x = 1 - 1/r):
  chk := series(eval(eval(ode, b(r) = bser), g3 = G3n), r = 1, 12):
  printf("2a. g3 = %a: beta = t^2 2F1(a, b; 1; 1 - t) solves the boost equation to O((r-1)^12): %a\n",
         G3n, evalb(simplify(convert(chk, polynom)) = 0 or max(seq(abs(evalf(coeff(convert(chk, polynom), r - 1, k))), k = 0..10)) < 1e-20));
end do:
# (b) the multiplier e2 = (g3 r beta' + 4 beta)/(g3 r^2 (r - 1)) is regular at the horizon: numerator at r = 1
#     beta(1) = 1, beta'(1) = -(2 + u'(1)) with u'(1) = -a b = 4/g3 - 2, so g3 beta'(1) + 4 beta(1) = 0
printf("2b. g3 beta'(1) + 4 beta(1) = %a (e2 regular at the horizon)\n", simplify(g3*(-(2 + (-(aa*bb)))) + 4));
# (c) growth at infinity: u_h ~ C1 t^-3, C1 = Gamma(3)/(Gamma(a) Gamma(b))
C1 := 2/(GAMMA(aa)*GAMMA(bb)):
chi := simplify(2*GAMMA(aa)*GAMMA(bb)/g3):
printf("2c. C1(g3) = 2/(Gamma(a) Gamma(b)), chi/beta0 = 2 Gamma(a) Gamma(b)/g3\n");
printf("    g3       a            C1(formula)        t^3 u_h(t) at t = 1e-6     chi/beta0\n");
for G3n in [1/2, 5/7, 1, 3/2, 2.5, 3, 5, 10, 100] do
  c1f := evalf(eval(C1, g3 = G3n)): tsm := 1e-6:
  c1n := evalf(tsm^3*hypergeom([eval(aa, g3 = G3n), eval(bb, g3 = G3n)], [1], 1 - tsm)):
  printf("    %-8.4f %-12.6f %-18.10e %-26.10e %.6f\n", evalf(G3n), evalf(eval(aa, g3 = G3n)), c1f, c1n, evalf(eval(chi, g3 = G3n)));
end do:
# (d) the full boost vector solves all eight equations of the static limit system (numerically, generic g3)
for G3n in [5/7, 3] do
  Bx := eval(uh(1/r), g3 = G3n)/r^2:
  e2x := (G3n*r*diff(Bx, r) + 4*Bx)/(G3n*r^2*(r - 1)):
  Xx := [0, 0, (2*r - 1)*Bx/(2*r), Bx/(2*r), diff((2*r - 1)*Bx/(2*r), r), diff(Bx/(2*r), r), -2*(r - 1)^2*e2x, e2x]:
  Xdx := map(q -> diff(q, r), Xx):
  mx := 0:
  for rr in [1.3, 2.0, 4.0, 9.0] do
    Xv := evalf(eval(Xx, r = rr)): Xd := evalf(eval(Xdx, r = rr)):
    Lv := evalf(eval(eval(Ls, g3 = G3n), r = rr)):
    rsd := max(seq(abs(Xd[i] - add(Lv[i, j]*Xv[j], j = 1..8)), i = 1..8)):
    mx := max(mx, rsd/max(map(abs, Xv)));
  end do:
  printf("2d. g3 = %a: boost vector with beta = t^2 u_h solves X' = Ls X at r = 1.3, 2, 4, 9: max rel. residual %.1e\n", G3n, mx);
end do:
# (e) the tower: C1 = 0 iff a = -n
printf("2e. a = 2 - nu = -n  <=>  g3 = %a; there 1/Gamma(a) = 0, the horizon-regular solution decays (zero mode) and\n",
       solve(2 - sqrt(2 + 4/g3) = -n, g3));
printf("    cannot carry the torsion of B: no small black hole in B at these couplings (chi/beta0 diverges).\n");
# (f) profile of the hair, Delta a2(r)/beta0 = -beta'(r)/beta0 with beta = (beta0 r_h/C1) t^2 u_h (r_h = 1)
printf("2f. hair profile Delta a2/beta0 (= 1 far away) against r/r_h:\n    r/r_h ");
for rr in [1, 1.1, 1.25, 1.5, 2, 3, 5, 10, 30, 100] do printf("%9.3g", rr) end do: printf("\n");
for G3n in [5/7, 3, 10] do
  Bx := eval(uh(1/r), g3 = G3n)/r^2/eval(C1, g3 = G3n): Bdx := diff(Bx, r):
  printf("    g3=%-5.3g", evalf(G3n));
  for rr in [1, 1.1, 1.25, 1.5, 2, 3, 5, 10, 30, 100] do
    printf("%9.4g", evalf(-eval(Bdx, r = rr)));
  end do: printf("\n");
end do:
quit;
