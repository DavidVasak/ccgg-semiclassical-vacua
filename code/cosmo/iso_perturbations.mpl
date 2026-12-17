# === CCGG semiclassical vacua, draft V12 ===
# code/cosmo/iso_perturbations.mpl
# Isotropic perturbations of the homogeneous vacua: linearised equations, exponents and effective masses
# Paper:  Sec. 4.3 (isotropic stability: m_v^2, m_ax^2, sigma_1, sigma_2), App. D (derivation)
# Task:   V101-L1846 (derive the masses in App. E), V101-L1860 (derive sigma_1, sigma_2 explicitly),
#         V101-L1877 (m_ax^2 > 0 on B, analytically), V101-L1624 (exponents in the form -3H/2 +- i mu)
# Method: The field equations (3.8)-(3.11), with H, Hw, y as functions of t, are linearised around a vacuum
#         (H0, W0, 0) by H = H0 + eps dH exp(sigma t), Hw = W0 + eps dW exp(sigma t), y = eps dy exp(sigma t),
#         and expanded to first order in eps. The axial amplitude dy decouples, since (3.11) is odd in y and the
#         other equations are even. For (dH, dW) the 2x2 system of the linearised constraint (3.8) and vector
#         equation (3.10) is solved by setting its determinant to zero; the pair (3.9), (3.10) is checked to give
#         the same roots. The background equations are used to eliminate lambda (and on the torsionful vacua
#         g1 through (3.15)). Everything is symbolic in g1, g3, Mp.
# Run:    cd code/cosmo && maple -q iso_perturbations.mpl > iso_perturbations.out
interface(quiet = true):

brk := (diff(Hw(t), t) + H(t)*Hw(t))^2 - (diff(yy(t), t) + H(t)*yy(t))^2 - Hw(t)^4 + 6*Hw(t)^2*yy(t)^2 - yy(t)^4:
En := g1*brk + Mp^2*(Hw(t)^2 - yy(t)^2 - lambda/3) - g3/4*(H(t)^2 - Hw(t)^2 + 4*yy(t)^2):
Ea := -g1*brk + Mp^2*(2*diff(Hw(t), t) + 2*H(t)*Hw(t) + Hw(t)^2 - yy(t)^2 - lambda)
      - g3/4*(2*diff(H(t), t) + 3*H(t)^2 - 2*diff(Hw(t), t) - 2*H(t)*Hw(t) - Hw(t)^2 + 4*yy(t)^2):
EU := g1*(diff(Hw(t), t, t) + 3*H(t)*diff(Hw(t), t) + (diff(H(t), t) + 2*H(t)^2)*Hw(t) - 2*Hw(t)^3
      + 6*Hw(t)*yy(t)^2) + (Mp^2 + g3/4)*(Hw(t) - H(t)):
EW := g1*(diff(yy(t), t, t) + 3*H(t)*diff(yy(t), t) + (diff(H(t), t) + 2*H(t)^2)*yy(t) - 6*Hw(t)^2*yy(t)
      + 2*yy(t)^3) + (Mp^2 + g3)*yy(t):

pert := {H = unapply(H0 + ep*dH*exp(sigma*t), t), Hw = unapply(W0 + ep*dW*exp(sigma*t), t),
         yy = unapply(ep*dy*exp(sigma*t), t)}:
lin := E -> simplify(coeff(series(eval(E, pert), ep, 2), ep, 1)/exp(sigma*t)):
LEn := lin(En): LEa := lin(Ea): LEU := lin(EU): LEW := lin(EW):
printf("Linearised equations (amplitudes dH, dW, dy; exponent sigma):\n");
printf("  constraint (3.8): %a\n", collect(LEn, [dH, dW, dy], factor));
printf("  a equation (3.9): %a\n", collect(LEa, [dH, dW, dy], factor));
printf("  vector    (3.10): %a\n", collect(LEU, [dH, dW, dy], factor));
printf("  axial     (3.11): %a\n", collect(LEW, [dH, dW, dy], factor));
printf("  dy appears in (3.8)-(3.10): %a;  dH, dW appear in (3.11): %a\n",
       has([LEn, LEa, LEU], dy), has(LEW, [dH, dW]));

# axial mode: g1 (sigma^2 + 3 H sigma + m_ax^2) dy = 0
max2 := simplify(coeff(LEW, dy)/g1 - (sigma^2 + 3*H0*sigma)):
printf("\nAxial: sigma^2 + 3H sigma + m_ax^2 = 0 with m_ax^2 = %a\n", max2);
printf("  on torsion-free de Sitter (W0 = H0): m_ax^2 = %a\n", simplify(eval(max2, W0 = H0)));

# ---- torsion-free de Sitter: W0 = H0, lambda = 3 H0^2
dS := {W0 = H0, lambda = 3*H0^2}:
M1 := Matrix([[coeff(LEn, dH), coeff(LEn, dW)], [coeff(LEU, dH), coeff(LEU, dW)]]):
D1 := factor(eval(LinearAlgebra:-Determinant(M1), dS)):
printf("\nTorsion-free de Sitter, det[(3.8),(3.10)] = %a\n", D1);
mv2 := Mp^2*(16*g1*H0^2 - 4*Mp^2 - g3)/(g1*g3):
printf("  check: det is proportional to sigma^2 + 3H sigma + m_v^2 with m_v^2 = Mp^2(16 g1 H^2 - 4Mp^2 - g3)/(g1 g3): %a\n",
       simplify(D1/(sigma^2 + 3*H0*sigma + mv2)));
M2 := Matrix([[coeff(LEa, dH), coeff(LEa, dW)], [coeff(LEU, dH), coeff(LEU, dW)]]):
printf("  det[(3.9),(3.10)] = %a\n", factor(eval(LinearAlgebra:-Determinant(M2), dS)));

# ---- torsionful vacua: W0 a root of (3.15) at H0, lambda from H0^2 = kappa
kap := (3*(4*Mp^2 + g3)^2 - 64*Mp^2*g1*lambda)/(48*g1*g3):
lamv := solve(H0^2 - kap, lambda):
g1v := solve(8*g1*W0^2 + 8*g1*H0*W0 - (4*Mp^2 + g3), g1):
D2 := factor(simplify(eval(eval(LinearAlgebra:-Determinant(M1), lambda = lamv), g1 = g1v))):
printf("\nTorsionful vacuum (A or B), det[(3.8),(3.10)] with lambda and g1 eliminated:\n  %a\n", D2);
D3 := factor(simplify(eval(eval(LinearAlgebra:-Determinant(M2), lambda = lamv), g1 = g1v))):
printf("  det[(3.9),(3.10)]: %a\n", D3);
printf("  roots in sigma: %a\n", [solve(D2, sigma)]);

# axial mass on B: g1 m_ax^2 = Mp^2 + g3 + 2 g1 (H^2 - 3 Hw^2). Monotonic in H on B, minimum at lambda_c.
f := Mp^2 + g3 + 2*g1*(h^2 - 3*w(h)^2):
wB := -h/2 + sqrt(h^2/4 + (4*Mp^2 + g3)/(8*g1)):
dwdh := simplify(diff(wB, h)):
printf("\nAxial mass on B: g1 m_ax^2 = %a\n", simplify(coeff(LEW, dy) - g1*(sigma^2 + 3*H0*sigma)));
printf("  dHw/dH on B = %a  (negative: Hw decreases as H grows)\n", dwdh);
hc := sqrt((4*Mp^2 + g3)/(16*g1)):
printf("  at lambda_c (H = Hw = sqrt((4Mp^2+g3)/(16 g1))): g1 m_ax^2 = %a\n", simplify(eval(Mp^2 + g3 + 2*g1*(h^2 - 3*h^2), h = hc)));
printf("  d/dH [g1 m_ax^2] on B = %a\n", simplify(diff(Mp^2 + g3 + 2*g1*(h^2 - 3*wB^2), h)));

# ---- Minkowski spacetime: H0 = W0 = 0, lambda = 0
fl := {H0 = 0, W0 = 0, lambda = 0}:
printf("\nMinkowski: linearised (3.8) = %a\n", simplify(eval(LEn, fl)));
printf("           linearised (3.9) = %a\n", collect(simplify(eval(LEa, fl)), [dH, dW]));
printf("           linearised (3.10) = %a\n", collect(simplify(eval(LEU, fl)), [dH, dW]));
sl := solve(eval(LEa, fl), dH):
printf("           (3.10) with dH from (3.9): %a\n", factor(simplify(eval(eval(LEU, fl), dH = sl))));
printf("           -> m_0+^2 = %a,  m_0-^2 = %a\n", simplify(eval(mv2, H0 = 0)), simplify(eval(max2, {H0 = 0, W0 = 0})));

# ---- exponents as -3H/2 +- i mu
printf("\nsigma^2 + 3 H sigma + m^2 = 0  <=>  sigma = -3H/2 +- sqrt(9H^2/4 - m^2) = -3H/2 +- i mu, mu^2 = m^2 - 9H^2/4\n");
printf("  check: %a\n", simplify(expand((-3*H0/2 + I*mu)^2 + 3*H0*(-3*H0/2 + I*mu) + (mu^2 + 9*H0^2/4))));
quit;
