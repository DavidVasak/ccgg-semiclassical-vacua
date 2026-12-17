# === CCGG semiclassical vacua, draft V12 ===
# code/cosmo/ds_aniso_masses.mpl
# Exact squared masses of the spin-1 and spin-2 multiplets on torsion-free de Sitter space
# Paper:  Sec. 4.3 (paragraph "Anisotropic thresholds of torsion-free de Sitter space", Eq. dSlines, Fig.
#         dsmasses), App. D; replaces the fitted slopes beta_2a, beta_1a = beta_2b, beta_1b and the fitted
#         thresholds lambda_2, lambda_1a of draft V10
# Task:   V101 rule "no equation that is not derived" (worklist, open derivations)
# Method: Background e = diag(1, a, a, a), a = exp(H t), Levi-Civita connection omega_{0bk} = H delta_bk in frame
#         components, lambda = 3 H^2. Perturbations in the frame of the background,
#           e^i_mu = (delta^i_k + h^i_k) ebar^k_mu,  omega_{ij mu} = (omegabar_{ijk} + w_{ijk}) ebar^k_mu,
#         restricted to ONE component of each spin multiplet (blocks of different spin and of different
#         magnetic quantum number do not couple at quadratic order on an isotropic background):
#           spin 2 ("xy" component): h_12 = h_21 = s, w_{0(12)} = p (symmetric boost part),
#                                    W_(12) = q (symmetric part of the rotation part w_{bca} = eps_bcd W_da);
#           spin 1 ("z" component):  w_{0[12]} = u, W_[12] = v, multipliers w_{030} = m1, w_{120} = m2.
#         The Lagrangian density of ../_maple/ccgg_core.mpl is expanded to second order in the amplitude; the
#         Euler-Lagrange equations of the quadratic Lagrangian are solved by exp(sigma t). The multipliers enter
#         algebraically and are eliminated. The characteristic polynomial is factorised into factors
#         sigma^2 + 3 H sigma + m^2, which gives the effective squared masses m^2(H) in closed form.
#         Check: at H = 0 the masses must be those of Eq. (spectrum).
# Run:    cd code/cosmo && maple -q ds_aniso_masses.mpl > ds_aniso_masses.out
read "../_maple/ccgg_core.mpl":
eps3 := (i, j, k) -> (i - j)*(j - k)*(k - i)/2:
X := [t, x1, x2, x3]:

# frame components of the connection perturbation: wf[i,j,k] = w_{ijk} (lower Lorentz, frame index k)
Pert := proc(hm, wf, Wb)
  local e, om, ebar, i, j, k, mu, ol;
  ebar := Matrix(4, 4, [[1, 0, 0, 0], [0, a(t), 0, 0], [0, 0, a(t), 0], [0, 0, 0, a(t)]]);
  e := (Matrix(4, 4, shape = identity) + ep*hm) . ebar;
  # background frame connection omegabar_{0bk} = H delta_bk, antisymmetric in the first two indices
  ol := Array(1..4, 1..4, 1..4, fill = 0);
  for i from 1 to 4 do for j from 1 to 4 do for k from 1 to 4 do
    ol[i, j, k] := ep*wf[i, j, k];
  end do end do end do;
  for k from 2 to 4 do ol[1, k, k] := ol[1, k, k] + Wb; ol[k, 1, k] := ol[k, 1, k] - Wb end do;
  # omega_{ij mu} = ol_{ijk} ebar^k_mu, then raise the first index with eta
  om := Array(1..4, 1..4, 1..4, (i, j, mu) -> ETA[i, i]*add(ol[i, j, k]*ebar[k, mu], k = 1..4));
  return e, om;
end proc:

Quadratic := proc(e, om, bg)
  local L, L2;
  L := LagrangianDensity(e, om, X);
  L := simplify(eval(eval(L, a = (t -> exp(H*t))), bg));
  L2 := simplify(coeff(series(L, ep, 3), ep, 2));
  printf("   linear term (must vanish on the background): %a\n",
         simplify(coeff(series(L, ep, 3), ep, 1)));
  return L2;
end proc:

Spectrum := proc(L2, fs::list, mult::list)
  local EL, eqs, sub, M, i, j, P, fac;
  EL := EulerLagrange(L2, t, map(f -> f(t), fs));
  sub := {seq(fs[i] = unapply(c[i]*exp(sigma*t), t), i = 1..nops(fs))};
  eqs := [seq(simplify(eval(EL[i], sub)/exp(sigma*t)*exp(-3*H*t)), i = 1..nops(fs))];
  M := Matrix(nops(fs), nops(fs), (i, j) -> coeff(expand(eqs[i]), c[j]));
  P := factor(LinearAlgebra:-Determinant(M));
  return P, M;
end proc:

# ------------------------------------------------------------------ spin 2
hm := Matrix(4, 4, fill = 0): hm[2, 3] := s(t): hm[3, 2] := s(t):
wf := Array(1..4, 1..4, 1..4, fill = 0):
# boost part w_{0ab} (i = 0, j = a, frame index k = b): symmetric part p
wf[1, 2, 3] := p(t): wf[1, 3, 2] := p(t): wf[2, 1, 3] := -p(t): wf[3, 1, 2] := -p(t):
# rotation part w_{bca} = eps_{bcd} W_{da} with W_12 = W_21 = q
for b from 2 to 4 do for c2 from 2 to 4 do for aa from 2 to 4 do
  Wda := proc(d, a2) if {d, a2} = {1, 2} then q(t) else 0 end if end proc;
  val := add(eps3(b - 1, c2 - 1, d)*Wda(d, aa - 1), d = 1..3);
  if val <> 0 then wf[b, c2, aa] := wf[b, c2, aa] + val end if;
end do end do end do:
hm2 := copy(hm): wf2 := copy(wf):
printf("Spin 2:\n");
e2, om2 := Pert(hm, wf, H):
L2s := Quadratic(e2, om2, {lambda = 3*H^2}):
P2, M2 := Spectrum(L2s, [s, p, q], []):
printf("   det M(sigma) = %a\n", P2);

# ------------------------------------------------------------------ spin 1
hm := Matrix(4, 4, fill = 0):
wf := Array(1..4, 1..4, 1..4, fill = 0):
wf[1, 2, 3] := u(t): wf[1, 3, 2] := -u(t): wf[2, 1, 3] := -u(t): wf[3, 1, 2] := u(t):
for b from 2 to 4 do for c2 from 2 to 4 do for aa from 2 to 4 do
  Wda := proc(d, a2) if [d, a2] = [1, 2] then v(t) elif [d, a2] = [2, 1] then -v(t) else 0 end if end proc;
  val := add(eps3(b - 1, c2 - 1, d)*Wda(d, aa - 1), d = 1..3);
  if val <> 0 then wf[b, c2, aa] := wf[b, c2, aa] + val end if;
end do end do end do:
# multipliers: w_{0 3 0} (i = 0, j = 3, frame index 0) and w_{1 2 0}
wf[1, 4, 1] := m1(t): wf[4, 1, 1] := -m1(t):
wf[2, 3, 1] := m2(t): wf[3, 2, 1] := -m2(t):
hm1 := copy(hm): wf1 := copy(wf):
printf("Spin 1:\n");
e1, om1 := Pert(hm, wf, H):
L2v := Quadratic(e1, om1, {lambda = 3*H^2}):
P1, M1 := Spectrum(L2v, [u, v, m1, m2], []):
printf("   det M(sigma) = %a\n", P1);

# ------------------------------------------------------------------ read off the masses
Masses := proc(P)
  local fs, f, res, q2, m2;
  res := [];
  for f in [op(factors(P)[2])] do
    q2 := f[1];
    if degree(q2, sigma) = 2 then
      m2 := simplify(coeff(q2, sigma, 0)/coeff(q2, sigma, 2));
      if simplify(coeff(q2, sigma, 1)/coeff(q2, sigma, 2) - 3*H) = 0 then
        res := [op(res), [m2, f[2]]];
      else
        res := [op(res), [cat("not of the form s^2+3Hs+m^2: ", convert(q2, string)), f[2]]];
      end if;
    elif degree(q2, sigma) > 0 then
      res := [op(res), [q2, f[2]]];
    end if;
  end do;
  return res;
end proc:
printf("\nSpin 2 factors [m^2 or factor, multiplicity]: %a\n", Masses(P2));
printf("Spin 1 factors [m^2 or factor, multiplicity]: %a\n", Masses(P1));
smp := {g1 = 7/3, g3 = 5/7, Mp = 1}:
printf("\nAt the sample couplings:\n  spin 2: %a\n  spin 1: %a\n",
       map(z -> `if`(type(z[1], string), z[1], expand(eval(z[1], smp))), Masses(P2)),
       map(z -> `if`(type(z[1], string), z[1], expand(eval(z[1], smp))), Masses(P1)));

# ------------------------------------------------------------------ the same on the torsionful vacua (A and B)
# background rates H and W (= Hw); lambda from H^2 = kappa, g1 from (3.15): 8 g1 W (W + H) = 4 Mp^2 + g3
kap := (3*(4*Mp^2 + g3)^2 - 64*Mp^2*g1*lambda)/(48*g1*g3):
bgB := {lambda = solve(H^2 - kap, lambda)}:
g1W := (4*Mp^2 + g3)/(8*W*(W + H)):
printf("\nTorsionful vacuum, background rates H, W:\n");
for blk in [[hm2, wf2, [s, p, q], "spin 2"], [hm1, wf1, [u, v, m1, m2], "spin 1"]] do
  eB, omB := Pert(blk[1], blk[2], W):
  L2B := Quadratic(eB, omB, bgB):
  L2B := simplify(eval(L2B, g1 = g1W)):
  PB, MB := Spectrum(L2B, blk[3], []):
  printf("%s on A/B: det M = %a\n", blk[4], factor(PB));
  printf("   masses: %a\n", Masses(PB));
end do:

# ------------------------------------------------------------------ thresholds in closed form
printf("\nThresholds on torsion-free de Sitter space (lambda = 3H^2, Mp = 1 below):\n");
lam2  := 3*(2*Mp^2 - g3)/(8*g1):
lam1a := 3*(2*Mp^2 - g3)*(Mp^2 + g3)/(8*g1*Mp^2):
lam1b := 3*(4*Mp^2 + g3)*(2*Mp^2 - g3)/(8*g1*(4*Mp^2 - g3)):
lamc  := 3*(4*Mp^2 + g3)/(16*g1):
mdS := [1/4*(8*H^2*g1-2*Mp^2+g3)/g1, 1/2*Mp^2*(8*H^2*g1-2*Mp^2+g3)/g1/g3,
        1/2*(-2*Mp^4+(8*H^2*g1-g3)*Mp^2+g3^2)/g1/g3, 1/4*(g3^2+2*(-4*H^2*g1+Mp^2)*g3+32*H^2*Mp^2*g1-8*Mp^4)/g1/g3]:
printf("  m^2 at lambda_2 (2a, 2b): %a, %a\n", simplify(eval(mdS[1], H^2 = lam2/3)), simplify(eval(mdS[2], H^2 = lam2/3)));
printf("  m^2_1a at lambda_1a: %a,  m^2_1b at lambda_1b: %a\n", simplify(eval(mdS[3], H^2 = lam1a/3)), simplify(eval(mdS[4], H^2 = lam1b/3)));
printf("  lambda_1a - lambda_c = %a   (positive for 0 < g3 < Mp^2/2)\n", factor(lam1a - lamc));
printf("  lambda_1b - lambda_c = %a\n", factor(lam1b - lamc));
printf("  lambda_2  - lambda_c = %a\n", factor(lam2 - lamc));
# on B: critical spin-1 mass f = (8H^2 + 6HW - 18W^2) Mp^2 + 2 H g3 (H + 3W); with r = W/H
fr := (8 + 6*r - 18*r^2)*Mp^2 + 2*g3*(1 + 3*r):
printf("\nOn B the spin-1 mass is H^2 f(r)/(4Mp^2+g3) with r = Hw/H in (0,1] and f(r) = %a\n", fr);
printf("  f(0) = %a, f(1) = %a  -> f > 0 on [0,1] (concave) iff g3 >= Mp^2/2\n", eval(fr, r = 0), factor(eval(fr, r = 1)));
rstar := max(solve(fr, r)):
printf("  zero of f: r* = %a\n", simplify(rstar));
# on the B branch: 8 g1 H^2 r (r + 1) = 4 Mp^2 + g3 and lambda from H^2 = kappa
kap := (3*(4*Mp^2 + g3)^2 - 64*Mp^2*g1*lambda)/(48*g1*g3):
lam1B := solve(eval(kap, {}) = (4*Mp^2 + g3)/(8*g1*rstar*(rstar + 1)), lambda):
for G3 in [0.05, 0.1, 0.2, 0.3, 0.4, 0.45, 0.5] do
  printf("  g3 = %.2f: lambda_1B = %.5f, lambda_c = %.5f, lambda_1a = %.5f, lambda_ax = %.5f  (units Mp^2/g1)\n", G3,
     evalf(eval(lam1B*g1, {Mp = 1, g3 = G3})), evalf(eval(lamc*g1, {Mp = 1, g3 = G3})),
     evalf(eval(lam1a*g1, {Mp = 1, g3 = G3})), evalf(eval(3*(Mp^2 + g3)/4, {Mp = 1, g3 = G3})));
end do;

# upper end of the de Sitter window: for g3 > 4 Mp^2 the slope of m_1b^2 is negative
printf("\nslope of m_1b^2 in H^2: %a  (negative for g3 > 4 Mp^2)\n", simplify(coeff(expand(mdS[4]), H, 2)));
printf("lambda_1b - lambda_ax = %a  (negative for g3 > 8 Mp^2 when g3 > 4 Mp^2)\n", factor(lam1b - 3*(Mp^2 + g3)/(4*g1)));
quit;