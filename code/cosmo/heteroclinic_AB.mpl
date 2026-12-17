# === CCGG semiclassical vacua, draft V12 ===
# code/cosmo/heteroclinic_AB.mpl
# De Sitter metric with time-dependent vector torsion: the exact solution joining vacuum A to vacuum B
# Paper:  P1 (notes/P1_literature.md, sections 2 and 4); background in Secs. 3.3-3.4 and 4.3 of V12
# Task:   P1 check 4.2 (notes/P1_literature.md, section 4): Huang-Ma's one-parameter family of de Sitter solutions
#         with time-dependent torsion (PRD 80, 084033, 2009) against our stability of A and B at lambda_0
# Method: The four homogeneous field equations (3.8)-(3.11) are derived again from the Lagrangian density of
#         ../_maple/ccgg_core.mpl with the ansatz (3.1), as in flrw_vacua.mpl. The metric is then fixed to
#         de Sitter, H = H0 = const, the axial torsion is set to zero, and the vector torsion rate Hw(t) is left
#         free. (i) The sum (3.8) + (3.9) contains no g1 and gives a Riccati equation Hw' = q - H0 Hw - Hw^2.
#         (ii) Inserted into (3.8), a non-constant Hw requires q = p = (4Mp^2 + g3)/(8 g1) and H0^2 = kappa, the
#         Hubble rate of A and B. (iii) Conversely, at H0^2 = kappa the Riccati flow solves all four equations
#         identically. (iv) Its explicit solution, the comparison with Huang-Ma at g3 = 2Mp^2, lambda = lambda_0,
#         and the relation to the isotropic exponents sigma_1 = 2(W - H), sigma_2 = -(H + 2W) of
#         iso_perturbations.mpl (eigenvectors: which one keeps the metric fixed). Symbolic in g1, g3, Mp, lambda.
#         For the general torsion term the vector sector is CCGG with g3 -> g_v (ds_spectrum_general.mpl).
# Run:    cd code/cosmo && maple -q heteroclinic_AB.mpl > heteroclinic_AB.out
read "../_maple/ccgg_core.mpl":
eps3 := (i, j, k) -> (i - j)*(j - k)*(k - i)/2:
chk := proc(name, expr) printf("%-66s %s\n", name, `if`(simplify(expr) = 0, "OK (identically zero)", cat("DIFFERS: ", convert(simplify(expr), string)))) end proc:

# ---------------------------------------------------------------- 1. field equations from the action
X := [t, x1, x2, x3]:
e := Matrix(4, 4, [[n(t), 0, 0, 0], [0, a(t), 0, 0], [0, 0, a(t), 0], [0, 0, 0, a(t)]]):
om := Array(1..4, 1..4, 1..4, fill = 0):
for b from 2 to 4 do
  om[1, b, b] := U(t); om[b, 1, b] := U(t);
  for c from 2 to 4 do for d from 2 to 4 do om[b, c, d] := -W(t)*eps3(b - 1, c - 1, d - 1) end do end do;
end do:
Lfull := LagrangianDensity(e, om, X):
EL := EulerLagrange(Lfull, t, [n(t), a(t), U(t), W(t)]):
nrm := [3*a(t)^3, 3*a(t)^2, 6*a(t)^2, -6*a(t)^2]:
Ecomp := [seq(eval(EL[k], n = (t -> 1))/nrm[k], k = 1..4)]:      # (3.8) E_n, (3.9) E_a, (3.10) E_U, (3.11) E_W
printf("1. Field equations (3.8)-(3.11) derived from the Lagrangian density (ccgg_core.mpl)\n");

# de Sitter metric, vector torsion only: a = exp(H0 t), U = a Hw(t), W = 0
dsv := {a = (t -> exp(H0*t)), U = (t -> exp(H0*t)*Hw(t)), W = (t -> 0)}:
Eds := [seq(simplify(eval(Ecomp[k], dsv)), k = 1..4)]:
printf("   with a = exp(H0 t), U = a Hw(t), W = 0:\n");
printf("   E_n = %a\n", collect(expand(Eds[1]), [diff(Hw(t), t), Hw(t)], factor));
printf("   E_a = %a\n", collect(expand(Eds[2]), [diff(Hw(t), t), Hw(t)], factor));
printf("   E_U = %a\n", collect(expand(Eds[3]), [diff(Hw(t), t, t), diff(Hw(t), t), Hw(t)], factor));
chk("   E_W vanishes for W = 0", Eds[4]);

# ---------------------------------------------------------------- 2. every such solution obeys a Riccati equation
printf("\n2. (3.8) + (3.9): g1 drops out, Hw' appears linearly\n");
sumNA := collect(expand(Eds[1] + Eds[2]), [diff(Hw(t), t), Hw(t)], factor):
printf("   E_n + E_a = %a\n", sumNA);
chk("   g1 absent from E_n + E_a", diff(sumNA, g1));
ric := solve(sumNA, diff(Hw(t), t)):
qq := simplify(ric + H0*Hw(t) + Hw(t)^2):
printf("   => Hw' = q - H0 Hw - Hw^2 with q = %a\n", factor(qq));
chk("   q independent of Hw", diff(eval(qq, Hw(t) = ww), ww));
# insert into E_n: a polynomial in Hw of degree 2 (the Hw^4 terms cancel)
EnR := collect(expand(simplify(eval(Eds[1], diff(Hw(t), t) = ric))), Hw(t), factor):
printf("   E_n with Hw' eliminated = %a\n", EnR);
printf("   degree in Hw: %a\n", degree(EnR, Hw(t)));
c2 := coeff(EnR, Hw(t), 2): c1 := coeff(EnR, Hw(t), 1): c0 := coeff(EnR, Hw(t), 0):
chk("   coefficient of Hw^1 vanishes", c1);
printf("   coefficient of Hw^2: %a\n", factor(c2));
printf("   coefficient of Hw^0: %a\n", factor(c0));
kap := (3*(4*Mp^2 + g3)^2 - 64*Mp^2*g1*lambda)/(48*g1*g3):
pp := (4*Mp^2 + g3)/(8*g1):
printf("   A non-constant Hw needs both coefficients to vanish:\n");
h2c := solve(eval(c2, H0 = sqrt(Hs)), Hs):
printf("     Hw^2: H0^2 = %a\n", factor(h2c));
printf("     Hw^0: H0^2 = %a  (the first root is q = 0, where the Hw^2 condition fails)\n",
       map(factor, [solve(eval(c0, H0 = sqrt(Hs)), Hs)]));
chk("     Hw^2 condition is H0^2 = kappa (Hubble rate of A and B, Eq. kappa)", h2c - kap);
chk("     q = p = (4Mp^2+g3)/(8 g1) there", eval(qq, H0^2 = kap) - pp);
chk("     Hw^0 coefficient vanishes there as well", eval(c0, H0 = sqrt(kap)));
printf("   (A constant Hw gives the vacua themselves: torsion-free de Sitter, A and B.)\n");

# ---------------------------------------------------------------- 3. conversely: the Riccati flow solves everything
printf("\n3. At H0^2 = kappa the flow Hw' = p - H0 Hw - Hw^2 solves all four equations identically\n");
lamk := solve(H0^2 - kap, lambda):
rflow := p0 - H0*Hw(t) - Hw(t)^2:
d1 := rflow: d2 := expand(diff(rflow, t)): d2 := eval(d2, diff(Hw(t), t) = d1):
red := E -> simplify(eval(eval(E, diff(Hw(t), t, t) = d2), diff(Hw(t), t) = d1)):
for k from 1 to 4 do
  chk(cat("   ", ["E_n", "E_a", "E_U", "E_W"][k], "  (lambda from H0^2 = kappa, p0 = p)"),
      eval(red(Eds[k]), {lambda = lamk, p0 = pp}));
end do:

# ---------------------------------------------------------------- 4. explicit solution, fixed points, rates
printf("\n4. Explicit solution\n");
WB := -H0/2 + sqrt(H0^2/4 + p0): WA := -H0/2 - sqrt(H0^2/4 + p0): Dl := WB - WA:
printf("   fixed points W^2 + H0 W - p = 0: W_B = %a, W_A = %a, Delta = W_B - W_A = %a\n", WB, WA, simplify(Dl));
sol := WB + Dl/(C*exp(Dl*t) - 1):
chk("   Hw(t) = W_B + Delta/(C exp(Delta t) - 1) solves the Riccati equation", diff(sol, t) - eval(rflow, Hw(t) = sol));
printf("   C = 0: Hw = W_A for all t;  C -> infinity: Hw = W_B;  C < 0: smooth, W_A (t -> -inf) to W_B (t -> +inf);\n");
printf("   C > 0: Hw -> -infinity at t_s = -ln(C)/Delta and returns from +infinity to W_B (a torsion singularity\n");
printf("   at finite time with a smooth metric). Every solution with Hw > W_A tends to B; Hw < W_A diverges.\n");
printf("   Linearised: d(Hw - W)/dt = -(2W + H0)(Hw - W): rate -Delta at B, +Delta at A.\n");
chk("   rate at B: -(2 W_B + H0) + Delta", -(2*WB + H0) + Dl);
chk("   rate at A: -(2 W_A + H0) - Delta", -(2*WA + H0) - Dl);

# ---------------------------------------------------------------- 5. de Sitter gauge theory: g3 = 2Mp^2, lambda = lambda_0
printf("\n5. de Sitter gauge theory (Huang-Zhang-Guo 2008, Huang-Ma 2009): g3 = 2 Mp^2, lambda = lambda_0 = 3Mp^2/(2 g1)\n");
dsgt := {g3 = 2*Mp^2, lambda = 3*Mp^2/(2*g1)}:
k0 := simplify(eval(kap, dsgt)): p00 := simplify(eval(pp, dsgt)):
printf("   kappa = %a = lambda_0/12 = Lambda/12 (Huang-Ma);  p = %a = 6 kappa\n", k0, p00);
hs := {H0 = h, p0 = 6*h^2}:
printf("   W_B = %a, W_A = %a, Delta = %a  (h = sqrt(kappa))\n", simplify(eval(WB, hs), symbolic),
       simplify(eval(WA, hs), symbolic), simplify(eval(Dl, hs), symbolic));
Tp := simplify(h - eval(sol, hs), symbolic):
printf("   vector torsion T+ = H - Hw = %a\n", Tp);
printf("   T+ -> 4h (vacuum A) for C = 0, -h (vacuum B) for C -> infinity, singular at t = -ln(C)/(5h):\n");
printf("   the one-parameter family of Huang-Ma with constant C (their eqs. 3.21-3.26).\n");

# ---------------------------------------------------------------- 6. the two isotropic exponents: which keeps the metric
printf("\n6. Isotropic exponents of A and B (iso_perturbations.mpl) and their eigenvectors\n");
brk := (diff(Hw(t), t) + H(t)*Hw(t))^2 - Hw(t)^4:
EnP := g1*brk + Mp^2*(Hw(t)^2 - lambda/3) - g3/4*(H(t)^2 - Hw(t)^2):
EUP := g1*(diff(Hw(t), t, t) + 3*H(t)*diff(Hw(t), t) + (diff(H(t), t) + 2*H(t)^2)*Hw(t) - 2*Hw(t)^3)
       + (Mp^2 + g3/4)*(Hw(t) - H(t)):
pert := {H = unapply(H0 + ep*dH*exp(sigma*t), t), Hw = unapply(W0 + ep*dW*exp(sigma*t), t)}:
lin := E -> simplify(coeff(series(eval(E, pert), ep, 2), ep, 1)/exp(sigma*t)):
LEn := lin(EnP): LEU := lin(EUP):
g1v := solve(8*g1*W0^2 + 8*g1*H0*W0 - (4*Mp^2 + g3), g1):    # background relation of A and B (3.15)
lamv := solve(H0^2 - kap, lambda):
bg := E -> simplify(eval(eval(E, lambda = lamv), g1 = g1v)):
for s in [2*(W0 - H0), -(H0 + 2*W0)] do
  r := solve(bg(eval(LEn, sigma = s)), dH):
  printf("   sigma = %a:  constraint gives dH = %a\n", s, factor(r));
  chk("     vector equation (3.10) consistent", bg(eval(eval(LEU, sigma = s), dH = r)));
end do:
printf("   sigma_2 = -(H + 2W) keeps the metric fixed (dH = 0): it is the linearisation of the family above.\n");
printf("   sigma_1 = 2(W - H) changes the metric: dH <> 0 except at W = H/4, where sigma_1 = sigma_2 = -3H/2\n");
printf("   and the two directions coalesce (a point on B below lambda_c, both exponents negative there).\n");
chk("   check: sigma_1 = sigma_2 <=> W = H/4", eval(2*(W0 - H0) + (H0 + 2*W0), W0 = H0/4));
printf("   dSGT values (W_B = 2h, W_A = -3h):\n");
printf("     B: sigma_1 = %a, sigma_2 = %a\n", eval(2*(W0 - H0), {W0 = 2*h, H0 = h}), eval(-(H0 + 2*W0), {W0 = 2*h, H0 = h}));
printf("     A: sigma_1 = %a, sigma_2 = %a\n", eval(2*(W0 - H0), {W0 = -3*h, H0 = h}), eval(-(H0 + 2*W0), {W0 = -3*h, H0 = h}));
printf("   General couplings: on B sigma_2 = -Delta < 0 always and sigma_1 > 0 iff W_B > H iff lambda > lambda_c;\n");
printf("   on A sigma_2 = +Delta > 0 always.\n");
quit;
