# === CCGG semiclassical vacua, draft V12 ===
# code/tors/static_derive.mpl
# Static, spherically symmetric reduction: reduced Lagrangian and the twelve Euler-Lagrange equations
# Paper:  Sec. 5.1 (ansatz, Eqs. ansatz, ansatzomega), Sec. 5.2 (Eqs. abcd, E), App. H (the twelve equations)
# Task:   programme step B2; V101-L4895 (second derivatives on the left-hand side in App. G); V101 rule
#         "no underived equations" for Sec. 5
# Method: The ansatz (5.1), (5.2) of the paper (vierbein F, N, G, rho; connection w1..w8 and the sphere part
#         omega_{23 phi} = cos(theta), all functions of r) is inserted into the core procedures of
#         ../_maple/ccgg_core.mpl. The density divided by sin(theta) must be free of theta. The Euler-Lagrange
#         equations of the twelve functions are taken with N, rho general and then evaluated at N = 0, rho = r.
#         Output tors/static_el_maple.txt (one line per equation, Maple syntax), compared with the SymPy
#         equations of draft V10 (el.pkl) by static_compare.py, which also writes the LaTeX of App. G.
#         The torsion-free curvature components R1..R4 (Eq. abcd) and the three vierbein equations (E) are
#         recomputed from the metric as a further check.
# Run:    cd code/tors && maple -q static_derive.mpl > static_derive.out
read "../_maple/ccgg_core.mpl":
X := [t, r, theta, phi]:
FN := [F, N, G, rho, w1, w2, w3, w4, w5, w6, w7, w8]:
e := Matrix(4, 4, [[F(r), N(r), 0, 0], [0, G(r), 0, 0], [0, 0, rho(r), 0], [0, 0, 0, rho(r)*sin(theta)]]):
ol := Array(1..4, 1..4, 1..4, fill = 0):
setp := proc(A, i, j, m, val) A[i, j, m] := val; A[j, i, m] := -val end proc:
# omega_{ij mu} (lower Lorentz indices 0..3 -> 1..4, coordinate index t, r, theta, phi -> 1..4)
setp(ol, 1, 2, 1, w1(r)): setp(ol, 1, 2, 2, w2(r)):
setp(ol, 3, 4, 1, w7(r)): setp(ol, 3, 4, 2, w8(r)): setp(ol, 3, 4, 4, cos(theta)):
setp(ol, 1, 3, 3, w3(r)): setp(ol, 1, 3, 4, w4(r)*sin(theta)):
setp(ol, 1, 4, 3, -w4(r)): setp(ol, 1, 4, 4, w3(r)*sin(theta)):
setp(ol, 2, 3, 3, w5(r)): setp(ol, 2, 3, 4, w6(r)*sin(theta)):
setp(ol, 2, 4, 3, -w6(r)): setp(ol, 2, 4, 4, w5(r)*sin(theta)):
om := Array(1..4, 1..4, 1..4, (i, j, m) -> ETA[i, i]*ol[i, j, m]):
L := LagrangianDensity(e, om, X):
Lr := simplify(L/sin(theta)):
printf("reduced density free of theta: %a\n", not has(Lr, theta));
EL := EulerLagrange(Lr, r, map(f -> f(r), FN)):
fd := fopen("static_el_maple.txt", WRITE):
for k from 1 to nops(FN) do
  ex := simplify(eval(EL[k], {N = (r -> 0), rho = (r -> r)}));
  fprintf(fd, "%s %s\n", convert(FN[k], string), convert(ex, string));
end do:
fclose(fd):
printf("written static_el_maple.txt\n");

# torsion-free check: Levi-Civita connection w1 = F'/G, w5 = 1/G, others zero, N = 0, rho = r
tf := {N = (r -> 0), rho = (r -> r), w1 = (r -> diff(F(r), r)/G(r)), w5 = (r -> 1/G(r)),
       w2 = (r -> 0), w3 = (r -> 0), w4 = (r -> 0), w6 = (r -> 0), w7 = (r -> 0), w8 = (r -> 0)}:
S0, R0 := FieldStrengths(eval(e, tf), eval(om, tf), X):
printf("torsion vanishes for the Levi-Civita values: %a\n", evalb(map(simplify, {seq(seq(seq(S0[i, m, n], n = 1..4), m = 1..4), i = 1..4)}) = {0}));
# mixed curvature R^{ij}_{mn} in frame components -> coordinate-plane curvatures
ei := simplify(LinearAlgebra:-MatrixInverse(eval(e, tf))):
Rud := (i, j, m, n) -> simplify(add(add(ETA[j, j]*R0[i, j, mm, nn]*ei[mm, m]*ei[nn, n], mm = 1..4), nn = 1..4)):
R1 := Rud(1, 2, 1, 2): R2 := Rud(1, 3, 1, 3): R3 := Rud(2, 3, 2, 3): R4 := Rud(3, 4, 3, 4):
printf("R1 - (G F'' - F' G')/(F G^3) = %a\n", simplify(R1 - (G(r)*diff(F(r), r, r) - diff(F(r), r)*diff(G(r), r))/(F(r)*G(r)^3)));
printf("R2 - F'/(r F G^2) = %a\n", simplify(R2 - diff(F(r), r)/(r*F(r)*G(r)^2)));
printf("R3 + G'/(r G^3) = %a\n", simplify(R3 + diff(G(r), r)/(r*G(r)^3)));
printf("R4 - (1 - G^2)/(r^2 G^2) = %a\n", simplify(R4 - (1 - G(r)^2)/(r^2*G(r)^2)));
quit;
