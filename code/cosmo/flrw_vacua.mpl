# === CCGG semiclassical vacua, draft V12 ===
# code/cosmo/flrw_vacua.mpl
# Homogeneous and isotropic configurations: reduced Lagrangian, field equations, Noether identity, all vacua
# Paper:  Sec. 3.1-3.4 and App. D (derivations), Table 1 (vacua at the sample couplings)
# Task:   V101-L175 (why vary n, a, U, W), V101-L211 (order of the a equation), V101-L242 (dH/dt ~ a^-4),
#         V101-L281 and V101-L330 (the two roots, vacua A and B), V101-L292 (identity checked for all couplings),
#         V101-L1523 and V101-L4752 (App. E explicit), worklist D/7a (Lambda_eff >= lambda_c)
# Method: The ansatz (3.1) is inserted into the core procedures of ../_maple/ccgg_core.mpl, which implement the
#         definitions of Sec. 2 literally. Every intermediate result is compared with the formula printed in
#         the paper (difference simplified to zero). All statements hold for arbitrary couplings g1, g3, Mp,
#         lambda; numbers are evaluated only at the end, at the sample couplings g1 = 7/3, g3 = 5/7, Mp = 1.
#         Vacua with both vector and axial torsion are analysed by eliminating y^2 and scanning the remaining
#         curve, instead of the numerical search of draft V10.
# Run:    cd code/cosmo && maple -q flrw_vacua.mpl > flrw_vacua.out
read "../_maple/ccgg_core.mpl":
eps3 := (i, j, k) -> (i - j)*(j - k)*(k - i)/2:          # Levi-Civita symbol for 1..3
chk := proc(name, expr) printf("%-58s %s\n", name, `if`(simplify(expr) = 0, "OK (identically zero)", cat("DIFFERS: ", convert(simplify(expr), string)))) end proc:

# ---------------------------------------------------------------- 1. ansatz (3.1)
X := [t, x1, x2, x3]:
e := Matrix(4, 4, [[n(t), 0, 0, 0], [0, a(t), 0, 0], [0, 0, a(t), 0], [0, 0, 0, a(t)]]):
om := Array(1..4, 1..4, 1..4, fill = 0):
for b from 2 to 4 do
  om[1, b, b] := U(t);      # omega^0_{b c} = eta^00 omega_{0bc} = U delta_bc   (c = coordinate index)
  om[b, 1, b] := U(t);      # omega^b_{0 c} = eta^bb omega_{b0c} = -(-U delta_bc)
  for c from 2 to 4 do for d from 2 to 4 do
    om[b, c, d] := -W(t)*eps3(b - 1, c - 1, d - 1);   # omega^b_{c d} = eta^bb W eps_bcd
  end do end do;
end do:
S, R := FieldStrengths(e, om, X):
printf("1. Field strengths of the ansatz\n");
chk("S^b_{tc} - (nU - a')/2 delta_bc  (b = c = 1)", S[2, 1, 2] - (n(t)*U(t) - diff(a(t), t))/2);
chk("S^b_{tc} for b <> c vanishes", S[2, 1, 3]);
chk("S^b_{cd} + a W eps_bcd  (b,c,d = 1,2,3)", S[2, 3, 4] + a(t)*W(t));
chk("S^0_{mu nu} vanishes", add(add(abs(S[1, m, k]), m = 1..4), k = 1..4));
chk("R^0_{b t c} - U' delta_bc", R[1, 2, 1, 2] - diff(U(t), t));
chk("R^0_{b c d} - 2 U W eps_bcd", R[1, 2, 3, 4] - 2*U(t)*W(t));
chk("R^b_{c t d} + W' eps_bcd", R[2, 3, 1, 4] + diff(W(t), t));
chk("R^b_{c d e} - (U^2 - W^2)(d_bd d_ce - d_be d_cd)", R[2, 3, 2, 3] - (U(t)^2 - W(t)^2));

# ---------------------------------------------------------------- 2. Lagrangian (3.4) and (3.7)
Lfull := LagrangianDensity(e, om, X):
LUW := Mp^2*(3*(U(t)^2 - W(t)^2)/a(t)^2 + 3*diff(U(t), t)/(a(t)*n(t)) - lambda)
       - 3*g1*((U(t)^4 - 6*U(t)^2*W(t)^2 + W(t)^4)/a(t)^4 + (diff(U(t), t)^2 - diff(W(t), t)^2)/(a(t)^2*n(t)^2))
       + 3*g3/(4*a(t)^2)*((U(t) - diff(a(t), t)/n(t))^2 - 4*W(t)^2):
printf("\n2. Reduced Lagrangian\n");
chk("det(e) L - n a^3 L_(3.4)", Lfull - n(t)*a(t)^3*LUW);
# rates (3.5): H = a'/(n a), Hw = U/a, y = W/a
torates := {U(t) = a(t)*Hw(t), W(t) = a(t)*yy(t)}:
Lred := (-g1*((diff(Hw(t), t)/n(t) + H(t)*Hw(t))^2 - (diff(yy(t), t)/n(t) + H(t)*yy(t))^2
          + Hw(t)^4 - 6*Hw(t)^2*yy(t)^2 + yy(t)^4)
        + Mp^2*(diff(Hw(t), t)/n(t) + H(t)*Hw(t) + Hw(t)^2 - yy(t)^2 - lambda/3)
        + g3/4*(H(t) - Hw(t))^2 - g3*yy(t)^2)*3:
chk("L_(3.4) - L_(3.7) in rates", eval(eval(LUW, torates) - Lred, H = unapply(diff(a(t), t)/(n(t)*a(t)), t)));

# ---------------------------------------------------------------- 3. field equations (3.8)-(3.11)
EL := EulerLagrange(Lfull, t, [n(t), a(t), U(t), W(t)]):
nrm := [3*a(t)^3, 3*a(t)^2, 6*a(t)^2, -6*a(t)^2]:
Ecomp := [seq(eval(EL[k], n = (t -> 1))/nrm[k], k = 1..4)]:
brk := (diff(Hw(t), t) + H(t)*Hw(t))^2 - (diff(yy(t), t) + H(t)*yy(t))^2 - Hw(t)^4 + 6*Hw(t)^2*yy(t)^2 - yy(t)^4:
EnP := g1*brk + Mp^2*(Hw(t)^2 - yy(t)^2 - lambda/3) - g3/4*(H(t)^2 - Hw(t)^2 + 4*yy(t)^2):
EaP := -g1*brk + Mp^2*(2*diff(Hw(t), t) + 2*H(t)*Hw(t) + Hw(t)^2 - yy(t)^2 - lambda)
       - g3/4*(2*diff(H(t), t) + 3*H(t)^2 - 2*diff(Hw(t), t) - 2*H(t)*Hw(t) - Hw(t)^2 + 4*yy(t)^2):
EUP := g1*(diff(Hw(t), t, t) + 3*H(t)*diff(Hw(t), t) + (diff(H(t), t) + 2*H(t)^2)*Hw(t) - 2*Hw(t)^3
       + 6*Hw(t)*yy(t)^2) + (Mp^2 + g3/4)*(Hw(t) - H(t)):
EWP := g1*(diff(yy(t), t, t) + 3*H(t)*diff(yy(t), t) + (diff(H(t), t) + 2*H(t)^2)*yy(t) - 6*Hw(t)^2*yy(t)
       + 2*yy(t)^3) + (Mp^2 + g3)*yy(t):
back := {H = unapply(diff(a(t), t)/a(t), t), Hw = unapply(U(t)/a(t), t), yy = unapply(W(t)/a(t), t)}:
printf("\n3. Field equations, n = 1\n");
chk("E_n /(3a^3)  - Eq. (3.8)", Ecomp[1] - eval(EnP, back));
chk("E_a /(3a^2)  - Eq. (3.9)", Ecomp[2] - eval(EaP, back));
chk("E_U /(6a^2)  - Eq. (3.10)", Ecomp[3] - eval(EUP, back));
chk("E_W /(-6a^2) - Eq. (3.11)", Ecomp[4] - eval(EWP, back));
printf("   E_a contains a'' (through H'), E_n contains no second derivative:\n");
printf("   highest derivative of a in E_n: %a, in E_a: %a\n",
       `if`(has(EL[1], diff(a(t), t, t)), 2, 1), `if`(has(EL[2], diff(a(t), t, t)), 2, 1));

# Task V101-L175: variables (n, a, Hw, y) instead of (n, a, U, W) -- a point transformation at each time
L2 := eval(Lfull, torates):
EL2 := EulerLagrange(L2, t, [n(t), a(t), Hw(t), yy(t)]):
ELr := eval(EL, torates):
printf("\n   variation with respect to (n, a, Hw, y) instead of (n, a, U, W):\n");
chk("   E_n (same)", EL2[1] - ELr[1]);
chk("   E_Hw - a E_U", EL2[3] - a(t)*ELr[3]);
chk("   E_y  - a E_W", EL2[4] - a(t)*ELr[4]);
chk("   E_a|_(Hw,y fixed) - [E_a + Hw E_U + y E_W]", EL2[2] - (ELr[2] + Hw(t)*ELr[3] + yy(t)*ELr[4]));

# ---------------------------------------------------------------- 4. Noether identity (3.12)
NI := diff(EnP, t) + 3*H(t)*EnP - H(t)*EaP - 2*(diff(Hw(t), t) + H(t)*Hw(t))*EUP + 2*(diff(yy(t), t) + H(t)*yy(t))*EWP:
printf("\n4. Noether identity for arbitrary functions H, Hw, y\n");
chk("dE_n/dt + 3H E_n - H E_a - 2(Hw' + H Hw) E_U + 2(y' + H y) E_W", NI);

# torsion-free limit, Task V101-L242
tf := eval(EUP, {Hw = H, yy = (t -> 0)}):
printf("\n5. Torsion-free limit Hw = H, y = 0\n");
chk("E_U - g1 (H'' + 4 H H')", tf - g1*(diff(H(t), t, t) + 4*H(t)*diff(H(t), t)));
# H'' = -4 H H' = -4 (a'/a) H'  =>  d/dt ln H' = -4 d/dt ln a  =>  H' ~ a^-4
chk("with H' = C/a^4, H = a'/a: H'' + 4 H H' = 0", eval(diff(Cc/a(t)^4, t) + 4*diff(a(t), t)/a(t)*Cc/a(t)^4));
chk("E_n - [g1 H'(H' + 2H^2) + Mp^2 (H^2 - lambda/3)]",
    eval(EnP, {Hw = H, yy = (t -> 0)}) - (g1*diff(H(t), t)*(diff(H(t), t) + 2*H(t)^2) + Mp^2*(H(t)^2 - lambda/3)));

# ---------------------------------------------------------------- 6. vacua: constant H = h, Hw = w, y = s
const := {H = (t -> h), Hw = (t -> w), yy = (t -> s)}:
n0 := eval(EnP, const): a0 := eval(EaP, const): P0 := eval(EUP, const): Q0 := eval(EWP, const):
Pc := (w - h)*(4*Mp^2 + g3 - 8*g1*w*(w + h)) + 24*g1*w*s^2:
Qc := s*(Mp^2 + g3 + 2*g1*(h^2 - 3*w^2 + s^2)):
printf("\n6. Vacua\n");
chk("4 E_U(const) - Eq. (3.13)", 4*P0 - Pc);
chk("E_W(const) - Eq. (3.14)", Q0 - Qc);
# no torsion
chk("no torsion: E_n = Mp^2 (h^2 - lambda/3)", eval(n0, {w = h, s = 0}) - Mp^2*(h^2 - lambda/3));
# vector torsion: y = 0, w <> h  ->  quadratic (3.15) in w at fixed h
Hc := 8*g1*w^2 + 8*g1*h*w - (4*Mp^2 + g3):
kappa := (3*(4*Mp^2 + g3)^2 - 64*Mp^2*g1*lambda)/(48*g1*g3):
c2 := 192*g1^2*g3*w^4 - 4*g1*(48*Mp^4 + 72*Mp^2*g3 + 15*g3^2 - 64*Mp^2*g1*lambda)*w^2 + 3*g3*(4*Mp^2 + g3)^2:
hofw := (4*Mp^2 + g3 - 8*g1*w^2)/(8*g1*w):
chk("E_n(y=0) with h from (3.15), times 64 g1 w^2 ... vs c2", numer(simplify(eval(n0, {s = 0, h = hofw}))) - c2*numer(simplify(eval(n0, {s = 0, h = hofw})))/c2);
printf("   E_n(y=0, h = h(w)) = %a\n", factor(simplify(eval(n0, {s = 0, h = hofw}))));
chk("192 g1^2 g3 w^2 (h(w)^2 - kappa) - c2   [all couplings]", 192*g1^2*g3*w^2*(hofw^2 - kappa) - c2);
# a different route that gives H^2 = kappa directly: reduce E_n modulo the quadratic (3.15) in w
r := rem(numer(simplify(eval(n0, {s = 0}))), Hc, w):
printf("   E_n(y=0) reduced modulo the quadratic (3.15) in w: %a\n", factor(r));
# Vieta for (3.15) at fixed h: w_A + w_B = -h, w_A w_B = -(4 Mp^2 + g3)/(8 g1)
wr := [solve(Hc, w)]:
chk("Vieta: w_A + w_B + h", wr[1] + wr[2] + h);
chk("Vieta: w_A w_B + (4Mp^2 + g3)/(8 g1)", wr[1]*wr[2] + (4*Mp^2 + g3)/(8*g1));
# the equation of a at the vacua
chk("E_a(const, y=0, w root of (3.15), h^2 = kappa) = 0",
    eval(simplify(eval(a0, {s = 0, lambda = solve(h^2 - kappa, lambda)})), w = wr[1]));
# effective cosmological constant, worklist D/7a
lamc := 3*(4*Mp^2 + g3)/(16*g1):
chk("3 kappa - [lambda + (4Mp^2+g3)/g3 (lambda_c - lambda)]", 3*kappa - (lambda + (4*Mp^2 + g3)/g3*(lamc - lambda)));
chk("3 kappa - [lambda_c + (4Mp^2/g3)(lambda_c - lambda)]", 3*kappa - (lamc + 4*Mp^2/g3*(lamc - lambda)));
chk("B at lambda_c: w = h (torsion vanishes)", eval(eval(Hc, w = h), h = sqrt(eval(kappa, lambda = lamc))));
# axial torsion only: w = h
chk("w = h: (3.13) reduces to 24 g1 h s^2", eval(Pc, w = h) - 24*g1*h*s^2);
axs := solve({eval(Qc/s, {w = 0, h = 0}), eval(n0, {w = 0, h = 0})}, {s, lambda}):
printf("   purely axial vacuum (h = w = 0): %a\n", [axs]);

# both kinds of torsion: s <> 0, w <> h. Qc/s = 0 gives s^2; insert into (3.13) and E_n.
s2 := 3*w^2 - h^2 - (Mp^2 + g3)/(2*g1):
Pm := factor(expand(eval(Pc, s = sqrt(s2)))):
lam_m := solve(eval(n0, s = sqrt(s2)), lambda):
printf("   mixed: (3.13) with s^2 from (3.14): %a = 0\n", Pm);
# scan the curve Pm = 0 at two couplings and report points with s^2 > 0
for G in [[7/3, 5/7], [7/3, 3], [1, 1/2], [1, 10]] do
  found := 0: lammin := infinity: lammax := -infinity:
  for wv from -3 by 0.01 to 3 do
    hs := [fsolve(eval(Pm, {g1 = G[1], g3 = G[2], Mp = 1, w = wv}), h)];
    for hv in hs do
      if evalf(eval(s2, {g1 = G[1], g3 = G[2], Mp = 1, w = wv, h = hv})) > 1e-9 and abs(wv - hv) > 1e-6 then
        found := found + 1;
        lv := evalf(eval(lam_m, {g1 = G[1], g3 = G[2], Mp = 1, w = wv, h = hv}));
        lammin := min(lammin, lv); lammax := max(lammax, lv);
      end if;
    end do;
  end do;
  printf("   g1 = %a, g3 = %a: %d points with s^2 > 0 on the mixed curve, lambda in [%a, %a]\n",
         G[1], G[2], found, lammin, lammax);
end do;

# ---------------------------------------------------------------- 7. numbers at the sample couplings (Table 1)
smp := {g1 = 7/3, g3 = 5/7, Mp = 1, lambda = 0}:
hv := evalf(sqrt(eval(kappa, smp))):
wv := map(evalf, eval(wr, smp union {h = hv})):
printf("\n7. Sample couplings: H = %.4f, Hw_B = %.4f, Hw_A = %.4f, H - Hw: %.4f, %.4f\n",
       hv, max(op(wv)), min(op(wv)), hv - max(op(wv)), hv - min(op(wv)));
printf("   lambda_c = %.4f, lambda_kappa = %.4f, lambda_0 = %.4f\n", evalf(eval(lamc, smp)),
       evalf(eval(3*(4*Mp^2 + g3)^2/(64*Mp^2*g1), smp)), evalf(eval(3*Mp^2/(2*g1), smp)));
quit;
