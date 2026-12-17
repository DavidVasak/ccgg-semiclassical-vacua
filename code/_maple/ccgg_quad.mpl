# === CCGG semiclassical vacua, draft V12 ===
# code/_maple/ccgg_quad.mpl
# Quadratic Lagrangian of perturbations, truncated at second order from the start (memory-lean version)
# Paper:  Sec. 4.5 (plane-wave perturbations); same definitions as ccgg_core.mpl (Sec. 2.1-2.2, Eq. 2.13)
# Task:   programme step A3 (plane waves of helicity 1 and 0)
# Method: LagrangianDensity of ccgg_core.mpl builds the full nonlinear Lagrangian with the expansion parameter ep
#         kept symbolic, inverts the metric symbolically (large rational functions) and expands in ep at the end.
#         For 20-28 perturbation functions this needs more than 5 GB. Here every quantity is carried as a triple
#         [c0, c1, c2] of its coefficients of ep^0, ep^1, ep^2, and every product is truncated at ep^2:
#           (a*b)_0 = a0 b0, (a*b)_1 = a0 b1 + a1 b0, (a*b)_2 = a0 b2 + a1 b1 + a2 b0.
#         For e = e0 + ep e1 and om = om0 + ep om1 (exactly linear in ep, as in the perturbation ansatz):
#           inverse vierbein  ei = ei0 - ep ei0.e1.ei0 + ep^2 ei0.e1.ei0.e1.ei0     (Neumann series)
#           metric            g  = e^T eta e,  gm0 = e0^T eta e0, gm1 = e0^T eta e1 + e1^T eta e0, gm2 = e1^T eta e1
#           inverse metric    gi = gi0 - ep gi0.gm1.gi0 + ep^2 (gi0.gm1.gi0.gm1.gi0 - gi0.gm2.gi0)
#           determinant       det e = d0 (1 + ep tr A + ep^2 ((tr A)^2 - tr A^2)/2),  A = e0^-1 e1
#         S, R, the invariants and L follow from the formulas of ccgg_core.mpl with truncated products.
#         Checked against LagrangianDensity on the helicity-2 ansatz (code/_maple/test_quad.mpl).
# Run:    read "../_maple/ccgg_quad.mpl":   after ccgg_core.mpl (uses ETA)

# truncated product and sum of triples
# (Maple adds lists elementwise and multiplies them by numbers, but leaves symbol*list unevaluated: use SC)
TP := (a, b) -> [a[1]*b[1], a[1]*b[2] + a[2]*b[1], a[1]*b[3] + a[2]*b[2] + a[3]*b[1]]:
SC := (c, a) -> [c*a[1], c*a[2], c*a[3]]:

# QuadLagrangian(e0, e1, om0, om1, X): triple [L0, L1, L2] of det(e) L, Eq. (2.13)
#   e0, e1   Matrix 4x4, e^i_mu = e0 + ep e1
#   om0, om1 Array 4x4x4, om^i_{j mu} = om0 + ep om1
QuadLagrangian := proc(e0, e1, om0, om1, X)
  local E, OM, S, R, ei0, ei1, ei2, EI, gm0, gm1, gm2, gi0, gi1, gi2, GI, A, d, T1, Rup, Sup, RR, Rs, SS, br,
        i, j, k, m, nu, al, be;
  E := Array(1..4, 1..4, (i, m) -> [e0[i, m], e1[i, m], 0]);
  OM := Array(1..4, 1..4, 1..4, (i, j, m) -> [om0[i, j, m], om1[i, j, m], 0]);
  # torsion S^i_{mu nu} = 1/2 (d_nu e^i_mu - d_mu e^i_nu + om^i_{j nu} e^j_mu - om^i_{j mu} e^j_nu)
  S := Array(1..4, 1..4, 1..4, (i, m, nu) -> (map(diff, E[i, m], X[nu]) - map(diff, E[i, nu], X[m])
          + add(TP(OM[i, j, nu], E[j, m]) - TP(OM[i, j, m], E[j, nu]), j = 1..4))/2);
  # curvature R^i_{j mu nu} = d_mu om^i_{j nu} - d_nu om^i_{j mu} + om^i_{k mu} om^k_{j nu} - om^i_{k nu} om^k_{j mu}
  R := Array(1..4, 1..4, 1..4, 1..4, (i, j, m, nu) -> map(diff, OM[i, j, nu], X[m]) - map(diff, OM[i, j, m], X[nu])
          + add(TP(OM[i, k, m], OM[k, j, nu]) - TP(OM[i, k, nu], OM[k, j, m]), k = 1..4));
  # inverse vierbein ei[mu, i] = e_i^mu, metric, inverse metric, determinant
  ei0 := MatrixInverse(e0); ei1 := -ei0 . e1 . ei0; ei2 := ei0 . e1 . ei0 . e1 . ei0;
  EI := Array(1..4, 1..4, (m, i) -> [ei0[m, i], ei1[m, i], ei2[m, i]]);
  gm0 := Transpose(e0) . ETA . e0; gm1 := Transpose(e0) . ETA . e1 + Transpose(e1) . ETA . e0;
  gm2 := Transpose(e1) . ETA . e1;                            # (gm: metric; g1, g3 are the couplings)
  gi0 := MatrixInverse(gm0); gi1 := -gi0 . gm1 . gi0; gi2 := gi0 . gm1 . gi0 . gm1 . gi0 - gi0 . gm2 . gi0;
  GI := Array(1..4, 1..4, (m, nu) -> [gi0[m, nu], gi1[m, nu], gi2[m, nu]]);
  A := ei0 . e1;
  d := SC(Determinant(e0), [1, Trace(A), (Trace(A)^2 - Trace(A . A))/2]);
  # R^{i}_{j}^{al be} = R^i_{j mu nu} g^{mu al} g^{nu be}, raised one index at a time
  T1 := Array(1..4, 1..4, 1..4, 1..4, (i, j, al, nu) -> add(TP(R[i, j, m, nu], GI[m, al]), m = 1..4));
  Rup := Array(1..4, 1..4, 1..4, 1..4, (i, j, al, be) -> add(TP(T1[i, j, al, nu], GI[nu, be]), nu = 1..4));
  RR := add(add(add(add(ETA[i, i]*ETA[j, j]*TP(R[i, j, m, nu], Rup[i, j, m, nu]),
          nu = 1..4), m = 1..4), j = 1..4), i = 1..4);
  # R = e_i^mu e^{j nu} R^i_{j mu nu},  e^{j nu} = eta^jj e_j^nu
  Rs := add(add(add(add(ETA[j, j]*TP(TP(EI[m, i], EI[nu, j]), R[i, j, m, nu]),
          nu = 1..4), m = 1..4), j = 1..4), i = 1..4);
  # S_{l mu nu} S^{l mu nu}
  T1 := Array(1..4, 1..4, 1..4, (i, al, nu) -> add(TP(S[i, m, nu], GI[m, al]), m = 1..4));
  Sup := Array(1..4, 1..4, 1..4, (i, al, be) -> add(TP(T1[i, al, nu], GI[nu, be]), nu = 1..4));
  SS := add(add(add(ETA[i, i]*TP(S[i, m, nu], Sup[i, m, nu]), nu = 1..4), m = 1..4), i = 1..4);
  br := SC(-g1/4, RR) + SC(-Mp^2/2, Rs + [2*lambda, 0, 0]) + SC(g3/2, SS);
  return TP(d, br);
end proc:

# z-average of a quadratic form in plane waves u cos(kk x3) + v sin(kk x3): every term of the second-order
# Lagrangian carries exactly two trigonometric factors, so <cos^2> = <sin^2> = 1/2 and <cos sin> = 0
ZAverage := proc(L2, kk, x3)
  local Lx, C, Sn;
  Lx := expand(subs({cos(kk*x3) = C, sin(kk*x3) = Sn}, expand(L2)));
  if has(Lx, x3) then error "x3 left after substitution" end if;
  if coeff(coeff(Lx, C, 0), Sn, 0) <> 0 or coeff(coeff(Lx, C, 1), Sn, 0) <> 0 or coeff(coeff(Lx, C, 0), Sn, 1) <> 0 then
    error "a term is not quadratic in the plane waves" end if;
  return (coeff(coeff(Lx, C, 2), Sn, 0) + coeff(coeff(Lx, C, 0), Sn, 2))/2;
end proc:
