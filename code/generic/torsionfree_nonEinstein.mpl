# === CCGG semiclassical vacua, draft V12 ===
# code/generic/torsionfree_nonEinstein.mpl
# Torsion-free vacua whose Ricci tensor is not proportional to the metric
# Paper:  Sec. 2.6, class (ii) of the vacua (torsion-free vacua), answer to the author's question
# Task:   V101-L816 ("Does such a Ricci tensor exist? Example?")
# Method: For a torsion-free connection the connection equation reduces to g1 Nabla_mu R^mu_{nu alpha beta} = 0,
#         i.e. by the contracted Bianchi identity to the Codazzi condition
#         Nabla_alpha R_{nu beta} = Nabla_beta R_{nu alpha}, and the vierbein equation to
#           E^rho_sigma = g1 (R^{ab rho nu} R_{ab sigma nu} - 1/4 delta R_{abmn}R^{abmn})
#                       + Mp^2 (R^rho_sigma - 1/2 delta R - lambda delta) = 0 .
#         Conventions of the paper: signature (+,-,-,-), Riemann tensor of MTW,
#           R^r_{s m n} = d_m G^r_{s n} - d_n G^r_{s m} + G^r_{l m} G^l_{s n} - G^r_{l n} G^l_{s m},
#         Ricci R_{s n} = R^r_{s r n}; then de Sitter space has R_{mn} = -3 H^2 g_{mn} (checked below).
#         Everything is computed from the metric with explicit loops, no tensor package, so that each step
#         can be followed. Tested metrics: de Sitter (check), Einstein static universe R x S^3, and the
#         products dS2 x S2 and AdS2 x S2 with independent radii (covariantly constant Ricci tensor).
# Run:    cd code/generic && maple -q torsionfree_nonEinstein.mpl > torsionfree_nonEinstein.out
interface(quiet = true):

# ---------------------------------------------------------------- geometry of a metric
Geometry := proc(g::Matrix, X::list)
  local n, gi, Gam, Rie, Ric, Rs, Rud, i, j, k, l, m, s;
  n := nops(X);
  gi := simplify(LinearAlgebra:-MatrixInverse(g));
  # Christoffel symbols G^i_{jk}, symmetric in j,k (no torsion)
  Gam := Array(1..n, 1..n, 1..n, (i, j, k) -> simplify(add(gi[i, l]*(diff(g[l, j], X[k]) + diff(g[l, k], X[j])
                                                            - diff(g[j, k], X[l])), l = 1..n)/2));
  # Riemann tensor R^i_{j k l} (MTW sign)
  Rie := Array(1..n, 1..n, 1..n, 1..n, (i, j, k, l) -> simplify(diff(Gam[i, j, l], X[k]) - diff(Gam[i, j, k], X[l])
            + add(Gam[i, m, k]*Gam[m, j, l] - Gam[i, m, l]*Gam[m, j, k], m = 1..n)));
  # Ricci tensor R_{jl} = R^i_{j i l} and scalar
  Ric := Matrix(n, n, (j, l) -> simplify(add(Rie[i, j, i, l], i = 1..n)));
  Rs := simplify(add(add(gi[j, l]*Ric[j, l], j = 1..n), l = 1..n));
  # mixed Riemann R^{i j}_{k l} = g^{j s} R^i_{s k l}
  Rud := Array(1..n, 1..n, 1..n, 1..n, (i, j, k, l) -> simplify(add(gi[j, s]*Rie[i, s, k, l], s = 1..n)));
  return gi, Gam, Rie, Ric, Rs, Rud;
end proc:

# ---------------------------------------------------------------- torsion-free CCGG equations
CCGG := proc(g::Matrix, X::list)
  local n, gi, Gam, Rie, Ric, Rs, Rud, RR, Y, E, Cod, cov, i, j, k, l, m, r, s;
  n := nops(X);
  gi, Gam, Rie, Ric, Rs, Rud := Geometry(g, X);
  # R_{ab mn} R^{ab mn} written with mixed components: R^{ab}_{mn} R^{mn}_{ab}
  RR := simplify(add(add(add(add(Rud[i, j, k, l]*Rud[k, l, i, j], i = 1..n), j = 1..n), k = 1..n), l = 1..n));
  # Y^r_s = R^{ab r nu} R_{ab s nu} = R^{ab}_{s nu} R^{r nu}_{ab}   (mixed form, metric signs absorbed)
  Y := Matrix(n, n, (r, s) -> simplify(add(add(add(Rud[i, j, s, k]*Rud[r, k, i, j], i = 1..n), j = 1..n), k = 1..n)
                                       - RR/4*`if`(r = s, 1, 0)));
  # vierbein equation, mixed indices E^r_s
  E := Matrix(n, n, (r, s) -> simplify(g1*Y[r, s]
         + Mp^2*(add(gi[r, k]*Ric[k, s], k = 1..n) - `if`(r = s, Rs/2 + lambda, 0))));
  # Codazzi condition C_{a n b} = Nabla_a R_{n b} - Nabla_b R_{n a}
  cov := (a, u, v) -> diff(Ric[u, v], X[a]) - add(Gam[m, a, u]*Ric[m, v] + Gam[m, a, v]*Ric[u, m], m = 1..n);
  Cod := [seq(seq(seq(simplify(cov(i, j, k) - cov(k, j, i)), k = 1..n), j = 1..n), i = 1..n)];
  return E, Ric, Rs, RR, convert(Cod, set);
end proc:

# ---------------------------------------------------------------- 1. check: de Sitter space
X := [t, x, y, z]:
gdS := Matrix(4, 4, [[1, 0, 0, 0], [0, -exp(2*H*t), 0, 0], [0, 0, -exp(2*H*t), 0], [0, 0, 0, -exp(2*H*t)]]):
E, Ric, Rs, RR, Cod := CCGG(gdS, X):
printf("1. de Sitter: R_mn + 3H^2 g_mn = %a,  Codazzi residues %a\n",
       simplify(convert(Ric + 3*H^2*gdS, set)), Cod);
printf("   E^r_s = diag(%a)  ->  solution H^2 = %a\n",
       [seq(simplify(E[i, i]), i = 1..4)], solve(E[1, 1], H^2));

# ---------------------------------------------------------------- 2. Einstein static universe R x S^3
X := [t, chi, theta, phi]:
gESU := Matrix(4, 4, [[1, 0, 0, 0], [0, -A^2, 0, 0], [0, 0, -A^2*sin(chi)^2, 0],
                      [0, 0, 0, -A^2*sin(chi)^2*sin(theta)^2]]):
E, Ric, Rs, RR, Cod := CCGG(gESU, X):
printf("\n2. Einstein static universe, radius A:\n   Ricci (mixed) = diag(%a), Codazzi residues %a\n",
       [seq(simplify(add(LinearAlgebra:-MatrixInverse(gESU)[i, k]*Ric[k, i], k = 1..4)), i = 1..4)], Cod);
printf("   E^t_t = %a\n   E^chi_chi = %a\n", simplify(E[1, 1]), simplify(E[2, 2]));
sol := solve({E[1, 1], E[2, 2]}, {A, lambda}):
printf("   solutions: %a\n", sol);
printf("   lambda/lambda0 with lambda0 = 3 Mp^2/(2 g1): %a\n",
       map(s -> simplify(subs(s, lambda)/(3*Mp^2/(2*g1))), [sol]));

# ---------------------------------------------------------------- 3. dS2 x S2 with independent radii
X := [t, x, theta, phi]:
gP := Matrix(4, 4, [[1, 0, 0, 0], [0, -cosh(t/a1)^2*a1^2, 0, 0], [0, 0, -a2^2, 0], [0, 0, 0, -a2^2*sin(theta)^2]]):
E, Ric, Rs, RR, Cod := CCGG(gP, X):
printf("\n3. dS2 x S2, radii a1 (dS2), a2 (S2):\n   Ricci (mixed) = diag(%a), Codazzi residues %a\n",
       [seq(simplify(add(LinearAlgebra:-MatrixInverse(gP)[i, k]*Ric[k, i], k = 1..4)), i = 1..4)], Cod);
eqs := {simplify(E[1, 1]), simplify(E[3, 3])}:
printf("   E^t_t = %a\n   E^th_th = %a\n", op(1, eqs), op(2, eqs));
sol := solve(subs(a1 = 1/sqrt(u1), a2 = 1/sqrt(u2), eqs), {u1, lambda}):
printf("   solutions for u1 = 1/a1^2 and lambda at given u2 = 1/a2^2: %a\n", [sol]);

# ---------------------------------------------------------------- 4. AdS2 x S2 with independent radii
gQ := Matrix(4, 4, [[cosh(x/a1)^2, 0, 0, 0], [0, -1, 0, 0], [0, 0, -a2^2, 0], [0, 0, 0, -a2^2*sin(theta)^2]]):
E, Ric, Rs, RR, Cod := CCGG(gQ, X):
printf("\n4. AdS2 x S2, radii a1 (AdS2), a2 (S2):\n   Ricci (mixed) = diag(%a), Codazzi residues %a\n",
       [seq(simplify(add(LinearAlgebra:-MatrixInverse(gQ)[i, k]*Ric[k, i], k = 1..4)), i = 1..4)], Cod);
eqs := {simplify(E[1, 1]), simplify(E[3, 3])}:
sol := solve(subs(a1 = 1/sqrt(u1), a2 = 1/sqrt(u2), eqs), {u1, lambda}):
printf("   solutions for u1 = 1/a1^2 and lambda at given u2 = 1/a2^2: %a\n", [sol]);
quit;
