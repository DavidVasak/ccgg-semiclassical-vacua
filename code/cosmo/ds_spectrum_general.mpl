# === CCGG semiclassical vacua, draft V12 ===
# code/cosmo/ds_spectrum_general.mpl
# Homogeneous vacua and their complete homogeneous spectrum for the general torsion term c1 S.S + c2 S.S' + c3 v.v
# Paper:  Secs. 7.3 and 7.6 (homogeneous vacua of the modified theory and of CCGG plus the teleparallel term); basis of P4
# Task:   P4 item (iii) of notes/publication_plan.md: homogeneous vacua at a point of the CCGG+teleparallel window
# Method: Lagrangian -g1/4 R.R - Mp^2/2 (R + 2 lambda) + c1 S.S + c2 S_ikl S^lki + c3 v.v with the contraction of
#         ../mod/flat_spectrum_general.mpl (frame components Sf[i,k,l] = S^i_kl, S.S' = sum eta_kk Sf[i,k,l] Sf[l,k,i]).
#         (1) FLRW ansatz of flrw_vacua.mpl (lapse n, scale factor a, U, W): reduced Lagrangian, compared with the
#             CCGG one under g3 -> g_v in the vector and metric terms, g3 -> g_a in the axial term
#             (g_t = 2c1 + c2, g_s = 2c1 - c2, g_a = 2(c1 - c2), g_v = g_t + 3c3). Field equations, vacua.
#         (2) Isotropic perturbations (spin 0+ and 0-): as in iso_perturbations.mpl.
#         (3) Spin 1 and spin 2 blocks on torsion-free de Sitter space and on the torsionful vacua: as in
#             ds_aniso_masses.mpl, with the general Lagrangian. Masses from factors sigma^2 + 3H sigma + m^2.
#         Check: at H = 0 the masses must be those of eq. (spectrummod); for c2 = c3 = 0, c1 = g3/2 those of
#         ds_aniso_masses.mpl.
# Run:    cd code/cosmo && maple -q ds_spectrum_general.mpl > ds_spectrum_general.out
read "../_maple/ccgg_core.mpl":
eps3 := (i, j, k) -> (i - j)*(j - k)*(k - i)/2:
X := [t, x1, x2, x3]:
chk := proc(name, expr) printf("%-62s %s\n", name, `if`(simplify(expr) = 0, "OK (identically zero)", cat("DIFFERS: ", convert(simplify(expr), string)))) end proc:

# general Lagrangian density (with lambda); e, om in coordinates X
LagGenX := proc(e, om, X)
  local S, R, ei, eps, Sf, Rf, RR, Rs, SS, SX, vk, VV, i, j, k, l, m, n;
  S, R := FieldStrengths(e, om, X);
  ei := simplify(MatrixInverse(e)); eps := simplify(Determinant(e));
  Sf := Array(1..4, 1..4, 1..4, (i, k, l) -> add(add(S[i, m, n]*ei[m, k]*ei[n, l], m = 1..4), n = 1..4));
  Rf := Array(1..4, 1..4, 1..4, 1..4, (i, j, k, l) -> add(add(R[i, j, m, n]*ei[m, k]*ei[n, l], m = 1..4), n = 1..4));
  RR := add(add(add(add(ETA[i, i]*ETA[j, j]*ETA[k, k]*ETA[l, l]*Rf[i, j, k, l]^2, l = 1..4), k = 1..4), j = 1..4), i = 1..4);
  Rs := add(add(ETA[j, j]*Rf[i, j, i, j], j = 1..4), i = 1..4);
  SS := add(add(add(ETA[i, i]*ETA[k, k]*ETA[l, l]*Sf[i, k, l]^2, l = 1..4), k = 1..4), i = 1..4);
  SX := add(add(add(ETA[k, k]*Sf[i, k, l]*Sf[l, k, i], l = 1..4), k = 1..4), i = 1..4);
  vk := [seq(add(Sf[i, k, i], i = 1..4), k = 1..4)];
  VV := add(ETA[k, k]*vk[k]^2, k = 1..4);
  return simplify(eps*(-g1/4*RR - Mp^2/2*(Rs + 2*lambda) + c1*SS + c2*SX + c3*VV));
end proc:
gt := 2*c1 + c2: gs := 2*c1 - c2: ga := 2*(c1 - c2): gv := gt + 3*c3:
# check of LagGenX against the core procedure for CCGG (c1 = g3/2) on a generic FLRW configuration is in part 1

# ---------------------------------------------------------------- 1. FLRW reduction
printf("1. FLRW reduction\n");
e := Matrix(4, 4, [[n(t), 0, 0, 0], [0, a(t), 0, 0], [0, 0, a(t), 0], [0, 0, 0, a(t)]]):
om := Array(1..4, 1..4, 1..4, fill = 0):
for b from 2 to 4 do
  om[1, b, b] := U(t); om[b, 1, b] := U(t);
  for cc from 2 to 4 do for d from 2 to 4 do om[b, cc, d] := -W(t)*eps3(b - 1, cc - 1, d - 1) end do end do;
end do:
Lgen := LagGenX(e, om, X):
chk("LagGenX(c1 = g3/2, c2 = c3 = 0) - LagrangianDensity (CCGG)", eval(Lgen, {c1 = g3/2, c2 = 0, c3 = 0}) - LagrangianDensity(e, om, X));
# CCGG reduced Lagrangian (3.4) with g3 -> gv (vector, metric) and g3 -> ga (axial)
LUWg := Mp^2*(3*(U(t)^2 - W(t)^2)/a(t)^2 + 3*diff(U(t), t)/(a(t)*n(t)) - lambda)
       - 3*g1*((U(t)^4 - 6*U(t)^2*W(t)^2 + W(t)^4)/a(t)^4 + (diff(U(t), t)^2 - diff(W(t), t)^2)/(a(t)^2*n(t)^2))
       + 3*gv/(4*a(t)^2)*(U(t) - diff(a(t), t)/n(t))^2 - 3*ga*W(t)^2/a(t)^2:
chk("det(e) L_gen - n a^3 L_(3.4)[g3 -> g_v, g_a]", Lgen - n(t)*a(t)^3*LUWg);

# field equations in rates H = a'/a, Hw = U/a, y = W/a (n = 1), normalised as (3.8)-(3.11)
EL := EulerLagrange(Lgen, t, [n(t), a(t), U(t), W(t)]):
nrm := [3*a(t)^3, 3*a(t)^2, 6*a(t)^2, -6*a(t)^2]:
Ecomp := [seq(eval(EL[k], n = (t -> 1))/nrm[k], k = 1..4)]:
brk := (diff(Hw(t), t) + H(t)*Hw(t))^2 - (diff(yy(t), t) + H(t)*yy(t))^2 - Hw(t)^4 + 6*Hw(t)^2*yy(t)^2 - yy(t)^4:
En := g1*brk + Mp^2*(Hw(t)^2 - yy(t)^2 - lambda/3) - gv/4*(H(t)^2 - Hw(t)^2) - ga*yy(t)^2:
Ea := -g1*brk + Mp^2*(2*diff(Hw(t), t) + 2*H(t)*Hw(t) + Hw(t)^2 - yy(t)^2 - lambda)
      - gv/4*(2*diff(H(t), t) + 3*H(t)^2 - 2*diff(Hw(t), t) - 2*H(t)*Hw(t) - Hw(t)^2) - ga*yy(t)^2:
EU := g1*(diff(Hw(t), t, t) + 3*H(t)*diff(Hw(t), t) + (diff(H(t), t) + 2*H(t)^2)*Hw(t) - 2*Hw(t)^3
      + 6*Hw(t)*yy(t)^2) + (Mp^2 + gv/4)*(Hw(t) - H(t)):
EW := g1*(diff(yy(t), t, t) + 3*H(t)*diff(yy(t), t) + (diff(H(t), t) + 2*H(t)^2)*yy(t) - 6*Hw(t)^2*yy(t)
      + 2*yy(t)^3) + (Mp^2 + ga)*yy(t):
back := {H = unapply(diff(a(t), t)/a(t), t), Hw = unapply(U(t)/a(t), t), yy = unapply(W(t)/a(t), t)}:
chk("E_n /(3a^3)  - (3.8)[g3 -> g_v, g_a]", Ecomp[1] - eval(En, back));
chk("E_a /(3a^2)  - (3.9)[g3 -> g_v, g_a]", Ecomp[2] - eval(Ea, back));
chk("E_U /(6a^2)  - (3.10)[g3 -> g_v]", Ecomp[3] - eval(EU, back));
chk("E_W /(-6a^2) - (3.11)[g3 -> g_a]", Ecomp[4] - eval(EW, back));

# vacua with vector torsion: H^2 = kappa_gen, 8 g1 W (W + H) = 4 Mp^2 + g_v
const := {H = (t -> h), Hw = (t -> w), yy = (t -> 0)}:
n0 := eval(En, const): P0 := eval(EU, const):
kapg := (3*(4*Mp^2 + gv)^2 - 64*Mp^2*g1*lambda)/(48*g1*gv):
hofw := (4*Mp^2 + gv - 8*g1*w^2)/(8*g1*w):
chk("vector equation: (w - h)(4Mp^2 + g_v - 8 g1 w (w + h)) = 4 E_U", 4*P0 - (w - h)*(4*Mp^2 + gv - 8*g1*w*(w + h)));
rat := simplify(eval(n0, h = hofw)/(hofw^2 - kapg)):
printf("   E_n(h = h(w)) / (h(w)^2 - kappa_gen) = %a   (free of w: H^2 = kappa_gen on the branch)\n", rat);
printf("   E_n on the branch h = h(w): %a\n", factor(simplify(eval(n0, h = hofw))));
printf("   (h(w)^2 - kappa_gen) * 192 g1^2 g_v w^2 = %a\n", factor(simplify((hofw^2 - kapg)*192*g1^2*gv*w^2)));

# ---------------------------------------------------------------- 2. isotropic perturbations (spin 0+, 0-)
printf("\n2. Isotropic perturbations\n");
pert := {H = unapply(H0 + ep*dH*exp(sigma*t), t), Hw = unapply(W0 + ep*dW*exp(sigma*t), t),
         yy = unapply(ep*dy*exp(sigma*t), t)}:
lin := E -> simplify(coeff(series(eval(E, pert), ep, 2), ep, 1)/exp(sigma*t)):
LEn := lin(En): LEU := lin(EU): LEW := lin(EW):
max2 := simplify(coeff(LEW, dy)/g1 - (sigma^2 + 3*H0*sigma)):
printf("   axial: m_ax^2 = %a\n", max2);
printf("   on torsion-free de Sitter: m_ax^2 = %a\n", factor(simplify(eval(max2, W0 = H0))));
dS := {W0 = H0, lambda = 3*H0^2}:
Mv := Matrix([[coeff(LEn, dH), coeff(LEn, dW)], [coeff(LEU, dH), coeff(LEU, dW)]]):
Dv := factor(eval(LinearAlgebra:-Determinant(Mv), dS)):
printf("   torsion-free de Sitter, det[(3.8),(3.10)] = %a\n", Dv);
mv2g := Mp^2*(16*g1*H0^2 - 4*Mp^2 - gv)/(g1*gv):
chk("   det ~ sigma^2 + 3 H sigma + m_v^2, m_v^2 = Mp^2(16 g1 H^2 - 4Mp^2 - g_v)/(g1 g_v)",
    diff(simplify(Dv/(sigma^2 + 3*H0*sigma + mv2g)), sigma));

# ---------------------------------------------------------------- 3. spin 1 and spin 2 blocks
Pert := proc(hm, wf, Wb)
  local e, om, ebar, i, j, k, mu, ol;
  ebar := Matrix(4, 4, [[1, 0, 0, 0], [0, a(t), 0, 0], [0, 0, a(t), 0], [0, 0, 0, a(t)]]);
  e := (Matrix(4, 4, shape = identity) + ep*hm) . ebar;
  ol := Array(1..4, 1..4, 1..4, fill = 0);
  for i from 1 to 4 do for j from 1 to 4 do for k from 1 to 4 do ol[i, j, k] := ep*wf[i, j, k] end do end do end do;
  for k from 2 to 4 do ol[1, k, k] := ol[1, k, k] + Wb; ol[k, 1, k] := ol[k, 1, k] - Wb end do;
  om := Array(1..4, 1..4, 1..4, (i, j, mu) -> ETA[i, i]*add(ol[i, j, k]*ebar[k, mu], k = 1..4));
  return e, om;
end proc:
Quadratic := proc(e, om, bg)
  local L, L2;
  L := LagGenX(e, om, X);
  L := simplify(eval(eval(L, a = (t -> exp(H*t))), bg));
  L2 := simplify(coeff(series(L, ep, 3), ep, 2));
  printf("   linear term (must vanish on the background): %a\n", simplify(coeff(series(L, ep, 3), ep, 1)));
  return L2;
end proc:
Spectrum := proc(L2, fs::list)
  local EL, eqs, sub, M, i, j, P;
  EL := EulerLagrange(L2, t, map(f -> f(t), fs));
  sub := {seq(fs[i] = unapply(cq[i]*exp(sigma*t), t), i = 1..nops(fs))};
  eqs := [seq(simplify(eval(EL[i], sub)/exp(sigma*t)*exp(-3*H*t)), i = 1..nops(fs))];
  M := Matrix(nops(fs), nops(fs), (i, j) -> coeff(expand(eqs[i]), cq[j]));
  P := factor(LinearAlgebra:-Determinant(M));
  return P, M;
end proc:
Masses := proc(P)
  local f, res, q2, m2;
  res := [];
  for f in [op(factors(P)[2])] do
    q2 := f[1];
    if degree(q2, sigma) = 2 then
      m2 := simplify(coeff(q2, sigma, 0)/coeff(q2, sigma, 2));
      if simplify(coeff(q2, sigma, 1)/coeff(q2, sigma, 2) - 3*H) = 0 then res := [op(res), [m2, f[2]]];
      else res := [op(res), [cat("not s^2+3Hs+m^2: ", convert(q2, string)), f[2]]]; end if;
    elif degree(q2, sigma) > 0 then res := [op(res), [q2, f[2]]];
    end if;
  end do;
  return res;
end proc:
# spin 2 ("xy"): h_12 = h_21 = s, w_{0(12)} = p, W_(12) = q
hm := Matrix(4, 4, fill = 0): hm[2, 3] := s(t): hm[3, 2] := s(t):
wf := Array(1..4, 1..4, 1..4, fill = 0):
wf[1, 2, 3] := p(t): wf[1, 3, 2] := p(t): wf[2, 1, 3] := -p(t): wf[3, 1, 2] := -p(t):
for b from 2 to 4 do for cb from 2 to 4 do for aa from 2 to 4 do
  Wda := proc(d, a2) if {d, a2} = {1, 2} then q(t) else 0 end if end proc;
  val := add(eps3(b - 1, cb - 1, d)*Wda(d, aa - 1), d = 1..3);
  if val <> 0 then wf[b, cb, aa] := wf[b, cb, aa] + val end if;
end do end do end do:
hm2 := copy(hm): wf2 := copy(wf):
# spin 1 ("z"): w_{0[12]} = u, W_[12] = v, multipliers w_{030} = m1, w_{120} = m2
hm := Matrix(4, 4, fill = 0): wf := Array(1..4, 1..4, 1..4, fill = 0):
wf[1, 2, 3] := u(t): wf[1, 3, 2] := -u(t): wf[2, 1, 3] := -u(t): wf[3, 1, 2] := u(t):
for b from 2 to 4 do for cb from 2 to 4 do for aa from 2 to 4 do
  Wda := proc(d, a2) if [d, a2] = [1, 2] then v(t) elif [d, a2] = [2, 1] then -v(t) else 0 end if end proc;
  val := add(eps3(b - 1, cb - 1, d)*Wda(d, aa - 1), d = 1..3);
  if val <> 0 then wf[b, cb, aa] := wf[b, cb, aa] + val end if;
end do end do end do:
wf[1, 4, 1] := m1(t): wf[4, 1, 1] := -m1(t): wf[2, 3, 1] := m2(t): wf[3, 2, 1] := -m2(t):
hm1 := copy(hm): wf1 := copy(wf):

printf("\n3. Spin 2 and spin 1 on torsion-free de Sitter space (lambda = 3H^2)\n");
e2, om2 := Pert(hm2, wf2, H): L2s := Quadratic(e2, om2, {lambda = 3*H^2}):
P2, M2 := Spectrum(L2s, [s, p, q]):
printf("   spin 2: det M = %a\n   masses: %a\n", P2, Masses(P2));
e1, om1 := Pert(hm1, wf1, H): L2v := Quadratic(e1, om1, {lambda = 3*H^2}):
P1, M1 := Spectrum(L2v, [u, v, m1, m2]):
printf("   spin 1: det M = %a\n   masses: %a\n", P1, Masses(P1));
# checks: H = 0 against eq. (spectrummod); CCGG against ds_aniso_masses.mpl
flat := [(gt - 2*Mp^2)/(4*g1), Mp^2*(gt - 2*Mp^2)/(2*g1*gt), (gt - 2*Mp^2)*(ga + Mp^2)/(2*g1*gs),
         (gt - 2*Mp^2)*(gv + 4*Mp^2)/(4*g1*(gt + c3))]:
mlist := [op(map(z -> z[1], Masses(P2))), op(map(z -> z[1], Masses(P1)))]:
printf("   at H = 0: %a\n   eq. spectrummod (2a, 2b, 1a, 1b): %a\n", map(z -> factor(eval(z, H = 0)), mlist), map(factor, flat));
mdSccgg := [1/4*(8*H^2*g1-2*Mp^2+g3)/g1, 1/2*Mp^2*(8*H^2*g1-2*Mp^2+g3)/g1/g3,
        1/2*(-2*Mp^4+(8*H^2*g1-g3)*Mp^2+g3^2)/g1/g3, 1/4*(g3^2+2*(-4*H^2*g1+Mp^2)*g3+32*H^2*Mp^2*g1-8*Mp^4)/g1/g3]:
printf("   CCGG limit (c1 = g3/2): %a\n   ds_aniso_masses.mpl:      %a\n",
       map(z -> factor(eval(z, {c1 = g3/2, c2 = 0, c3 = 0})), mlist), map(factor, mdSccgg));

printf("\n4. Torsionful vacua (rates H, W; lambda from H^2 = kappa_gen, g1 from 8 g1 W (W + H) = 4Mp^2 + g_v)\n");
bgB := {lambda = solve(H^2 - kapg, lambda)}:
g1W := (4*Mp^2 + gv)/(8*W*(W + H)):
for blk in [[hm2, wf2, [s, p, q], "spin 2"], [hm1, wf1, [u, v, m1, m2], "spin 1"]] do
  eB, omB := Pert(blk[1], blk[2], W):
  L2B := Quadratic(eB, omB, bgB):
  L2B := simplify(eval(L2B, g1 = g1W)):
  PB, MB := Spectrum(L2B, blk[3]):
  printf("   %s on A/B: masses %a\n", blk[4], Masses(PB));
end do:
mB := eval(max2, {lambda = solve(H0^2 - kapg, lambda)}):
printf("   axial on A/B: m_ax^2 = %a\n", factor(simplify(eval(mB, {g1 = eval(g1W, {H = H0, W = W0})}))));

# ---------------------------------------------------------------- 5. CCGG plus the teleparallel term, two points
printf("\n5. CCGG plus the teleparallel term: c1 = g3/2 + Ups, c2 = 2 Ups, c3 = -4 Ups (Mp = 1, g1 = 1)\n");
tele := {c1 = g3/2 + Ups, c2 = 2*Ups, c3 = -4*Ups}:
printf("   g_t = %a, g_s = %a, g_a = %a, g_v = %a, g_t + c3 = %a\n", eval(gt, tele), eval(gs, tele), eval(ga, tele), eval(gv, tele), eval(gt + c3, tele));
# closed forms on torsion-free de Sitter space (order 2a, 2b, 1a, 1b), checked against the factors of part 3
mdSg := [(gt - 2*Mp^2)/(4*g1) + 2*H^2, Mp^2*(gt - 2*Mp^2)/(2*g1*gt) + 4*Mp^2/gt*H^2,
         (gt - 2*Mp^2)*(ga + Mp^2)/(2*g1*gs) + 4*(Mp^2 - c2)/gs*H^2,
         (gt - 2*Mp^2)*(gv + 4*Mp^2)/(4*g1*(gt + c3)) + 2*(4*Mp^2 - gt + c3)/(gt + c3)*H^2]:
mcomp := select(z -> not has(z, sigma), [op(map(z -> z[1], Masses(P2))), op(map(z -> z[1], Masses(P1)))]):
chk("   closed forms 2a, 2b, 1a, 1b = the factors of the determinants (as a set)",
    add(min(seq(`if`(simplify(a - b) = 0, 0, 1), b = mcomp)), a = mdSg) + abs(nops(mcomp) - 4));
printf("   de Sitter, slopes d m^2/d H^2 (2a, 2b, 1a, 1b): %a\n", map(z -> factor(eval(coeff(expand(z), H, 2), tele)), mdSg));
# isotropic exponents on the torsionful vacua: det of the linearised (3.8), (3.10) at (H0, W0)
DvB := LinearAlgebra:-Determinant(Mv):
for pt in [[3, 1/2], [5/7, 9/20]] do
  num := {g3 = pt[1], Ups = pt[2], Mp = 1, g1 = 1}:
  sb := eval(tele, num): nm := sb union {Mp = 1, g1 = 1}:
  lc := evalf(eval(3*(4*Mp^2 + gv)/(16*g1), nm)): lk := evalf(eval(3*(4*Mp^2 + gv)^2/(64*Mp^2*g1), nm)):
  lax := evalf(eval(3*(Mp^2 + ga)/(4*g1), nm)):
  printf("\n   g3 = %a, Ups = %a: lambda_kappa = %.4f, lambda_c = %.4f, lambda_ax = %.4f\n", pt[1], pt[2], lk, lc, lax);
  thr := [seq(evalf(3*fsolve(eval(eval(z, nm), H = sqrt(h2)), h2 = 0..100)), z = mdSg)];
  printf("   de Sitter: lambda at which m^2 (2a, 2b, 1a, 1b) would cross zero (if any in 0..300): %a\n",
         [seq(`if`(type(z, numeric), z, none), z = thr)]);
  for la in [0, lc/2, 0.9*lc, 1.1*lc, 2*lc, 4*lc] do
    if la < lc then
      printf("   lambda = %.4f, de Sitter H = %.4f: m_v^2 = %.4f, m_ax^2 = %.4f, m^2 (2a, 2b, 1a, 1b) = %a\n", la,
        sqrt(la/3), evalf(eval(mv2g, nm union {H0 = sqrt(la/3)})), evalf(eval(max2, nm union {H0 = sqrt(la/3), W0 = sqrt(la/3)})),
        evalf(eval(mdSg, nm union {H = sqrt(la/3)})));
    else
      hB := evalf(sqrt(eval(kapg, nm union {lambda = la}))):
      wB := evalf(eval((-hB + sqrt(hB^2 + 4*(4*Mp^2 + gv)/(8*g1)))/2, nm)):
      rts := [fsolve(eval(DvB, nm union {lambda = la, H0 = hB, W0 = wB}), sigma, complex)];
      printf("   lambda = %.4f, vacuum B H = %.4f, Hw = %.4f: isotropic exponents %a, m_ax^2 = %.4f\n", la, hB, wB, rts,
        evalf(eval(max2, nm union {H0 = hB, W0 = wB})));
      for blk in [[hm2, wf2, [s, p, q], "spin 2"], [hm1, wf1, [u, v, m1, m2], "spin 1"]] do
        eB, omB := Pert(blk[1], blk[2], W):
        L2B := Quadratic(eB, omB, nm union {lambda = la}):
        PB, MB := Spectrum(L2B, blk[3]):
        printf("      %s: exponents %a\n", blk[4], [fsolve(evalf(eval(PB, {H = hB, W = wB})), sigma, complex)]);
      end do:
    end if;
  end do:
end do:

# ---------------------------------------------------------------- 6. CCGG plus the teleparallel term, whole window
# Claim: in the window max(g3/8, (2 - g3)/4) < Ups < (g3 + 4)/8 (Mp = 1) all six masses are positive at H = 0, and
# every mass that falls with H vanishes only above lambda_c = 3 (4 + g_v)/(16 g1).
printf("\n6. Whole window of CCGG plus the teleparallel term\n");
lamc := 3*(4*Mp^2 + gv)/(16*g1):
mz := proc(m) local h2; h2 := solve(eval(m, H = sqrt(hh)), hh); 3*h2 end proc:
lax := 3*(Mp^2 + ga)/(4*g1):
l1a := mz(mdSg[3]): l1b := mz(mdSg[4]):
printf("   lambda_ax - lambda_c = %a\n", factor(eval(lax - lamc, tele)));
printf("   lambda_1a / lambda_c = %a\n", factor(eval(l1a/lamc, tele)));
printf("   lambda_1b / lambda_c = %a\n", factor(eval(l1b/lamc, tele)));
# with u = 2 Ups - 1 > 0 (1a falls only for Ups > 1/2): ratio - 1 has numerator 2 g3^2 + g3 u (> 0)
printf("   1a, with Ups = (1 + u)/2: lambda_1a/lambda_c - 1 = %a\n", factor(eval(eval(l1a/lamc, tele) - 1, {Mp = 1, Ups = (1 + u)/2})));
printf("   1b, Ups free: lambda_1b/lambda_c - 1 = %a\n", factor(eval(eval(l1b/lamc, tele) - 1, Mp = 1)));
# numerical check on a grid of the window
bad := 0: cnt := 0:
for G3 in [0.1, 0.3, 0.5, 1, 2, 3, 5, 10, 30] do
  ulo := max(G3/8, (2 - G3)/4): uhi := (G3 + 4)/8:
  for k from 1 to 9 do
    U := ulo + k*(uhi - ulo)/10: nm := {g3 = G3, Ups = U, Mp = 1, g1 = 1}: cnt := cnt + 1:
    m0 := [seq(evalf(eval(eval(z, tele), nm union {H = 0})), z = mdSg), evalf(eval(eval(mv2g, tele), nm union {H0 = 0})),
           evalf(eval(eval(max2, tele), nm union {H0 = 0, W0 = 0}))]:
    lc := evalf(eval(eval(lamc, tele), nm)):
    # every mass at lambda just below lambda_c, on a fine grid of lambda
    mins := min(seq(seq(evalf(eval(eval(z, tele), nm union {H = sqrt(j*lc/900)})), z = mdSg), j = 0..299),
                seq(evalf(eval(eval(mv2g, tele), nm union {H0 = sqrt(j*lc/900)})), j = 0..299),
                seq(evalf(eval(eval(max2, tele), nm union {H0 = sqrt(j*lc/900), W0 = sqrt(j*lc/900)})), j = 0..299)):
    if min(m0) <= 0 or mins <= 0 then bad := bad + 1; printf("   FAILS at g3 = %a, Ups = %.4f: min m^2(0) = %.3e, min on [0, lambda_c) = %.3e\n", G3, U, min(m0), mins) end if;
  end do:
end do:
printf("   grid of %d points inside the window: all masses positive for 0 <= lambda < lambda_c at %d of them\n", cnt, cnt - bad);
