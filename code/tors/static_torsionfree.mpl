# === CCGG semiclassical vacua, draft V12 ===
# code/tors/static_torsionfree.mpl
# Torsion-free static, spherically symmetric equations in terms of the four plane curvatures R1..R4
# Paper:  Sec. 5.2 (Eqs. abcd and E, Schwarzschild-de Sitter as the only solution)
# Task:   V101 rule "no underived equations" (Sec. 5.2)
# Method: Metric diag(F^2, -G^2, -r^2, -r^2 sin^2 theta), Levi-Civita connection, Riemann tensor from the
#         Christoffel symbols (convention of the paper). The torsion-free vierbein equation
#         E^r_s = g1 (R^{ab r n} R_{ab s n} - 1/4 delta R^2) + Mp^2 (R^r_s - 1/2 delta R - lambda delta)
#         is evaluated in its t, r and theta components and compared with Eqs. (E) of the paper, written with
#         R1 = R^{tr}_{tr}, R2 = R^{t theta}_{t theta}, R3 = R^{r theta}_{r theta}, R4 = R^{theta phi}_{theta phi}.
#         Then the Schwarzschild-de Sitter metric is inserted.
# Run:    cd code/tors && maple -q static_torsionfree.mpl > static_torsionfree.out
interface(quiet = true):
X := [t, r, theta, phi]:
g := Matrix(4, 4, [[F(r)^2, 0, 0, 0], [0, -G(r)^2, 0, 0], [0, 0, -r^2, 0], [0, 0, 0, -r^2*sin(theta)^2]]):
gi := LinearAlgebra:-MatrixInverse(g):
Gam := Array(1..4, 1..4, 1..4, (i, j, k) -> simplify(add(gi[i, l]*(diff(g[l, j], X[k]) + diff(g[l, k], X[j]) - diff(g[j, k], X[l])), l = 1..4)/2)):
Rie := Array(1..4, 1..4, 1..4, 1..4, (i, j, k, l) -> simplify(diff(Gam[i, j, l], X[k]) - diff(Gam[i, j, k], X[l])
        + add(Gam[i, m, k]*Gam[m, j, l] - Gam[i, m, l]*Gam[m, j, k], m = 1..4))):
Rud := Array(1..4, 1..4, 1..4, 1..4, (i, j, k, l) -> simplify(add(gi[j, s]*Rie[i, s, k, l], s = 1..4))):
R1 := Rud[1, 2, 1, 2]: R2 := Rud[1, 3, 1, 3]: R3 := Rud[2, 3, 2, 3]: R4 := Rud[3, 4, 3, 4]:
RR := simplify(add(add(add(add(Rud[i, j, k, l]*Rud[k, l, i, j], i = 1..4), j = 1..4), k = 1..4), l = 1..4)):
Ric := Matrix(4, 4, (j, l) -> simplify(add(Rie[i, j, i, l], i = 1..4))):
Rs := simplify(add(add(gi[j, l]*Ric[j, l], j = 1..4), l = 1..4)):
Y := (rr, ss) -> simplify(add(add(add(Rud[i, j, ss, k]*Rud[rr, k, i, j], i = 1..4), j = 1..4), k = 1..4) - `if`(rr = ss, RR/4, 0)):
E := (rr, ss) -> simplify(g1*Y(rr, ss) + Mp^2*(add(gi[rr, k]*Ric[k, ss], k = 1..4) - `if`(rr = ss, Rs/2 + lambda, 0))):
Ett := g1*(R1^2 + 2*R2^2 - 2*R3^2 - R4^2) - Mp^2*(2*R3 + R4 + lambda):
Err := g1*(R1^2 - 2*R2^2 + 2*R3^2 - R4^2) - Mp^2*(2*R2 + R4 + lambda):
Ethth := g1*(R4^2 - R1^2) - Mp^2*(R1 + R2 + R3 + lambda):
printf("E^t_t - (E.a) = %a\nE^r_r - (E.b) = %a\nE^th_th - (E.c) = %a\n",
       simplify(E(1, 1) - Ett), simplify(E(2, 2) - Err), simplify(E(3, 3) - Ethth));
printf("difference of the first two, factorised: %a\n", factor(simplify(Ett - Err)));
sds := {F = unapply(sqrt(1 - rs/r - lambda*r^2/3), r), G = unapply(1/sqrt(1 - rs/r - lambda*r^2/3), r)}:
printf("Schwarzschild-de Sitter: E^t_t = %a, E^r_r = %a, E^th_th = %a\n",
       simplify(eval(Ett, sds)), simplify(eval(Err, sds)), simplify(eval(Ethth, sds)));
quit;
