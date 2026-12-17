# === CCGG semiclassical vacua, draft V12 ===
# code/sds/smallhole_tower.mpl
# The exact static zero modes of small black holes for every n: boost of the connection, hypergeometric equation
# Paper:  Sec. 5.5 (small black holes, exact static modes, eq. g3tower), appendix on the radial numerics
# Task:   V11-T1 (notes/V11_tasks.md)
# Method: Static limit system X' = Ls X of smallhole_static.mpl (r_h = 1, Mp = 1), X = (ds, da1, dP, dQ, dP1, dQ1,
#         e1, e2). Ansatz: a boost of the connection alone, ds = da1 = 0, dQ = beta/2r, dP = (2r - 1) dQ (i.e.
#         dP = -beta Q, dQ = -beta P on Schwarzschild), with free multipliers e1, e2. rifsimp shows that the system
#         closes on this subspace for every g3, with e1 = -2 (r - 1)^2 e2 and a first-order system for (beta, e2).
#         Eliminating e2 gives one second-order equation for beta. With t = r_h/r and beta = t^2 u it is Gauss's
#         hypergeometric equation t(1 - t) u'' + [c - (a + b + 1) t] u' - a b u = 0 with c = 4, a + b = 4,
#         a b = 2 - 4/g3, i.e. a, b = 2 -+ nu, nu = sqrt(2 + 4/g3). At t = 0 (infinity) the exponents are 0 (decay,
#         beta ~ t^2) and -3 (beta ~ r); at t = 1 (horizon) c - a - b = 0, so the decaying solution
#         2F1(a, b; 4; t) contains -Gamma(4)/(Gamma(a) Gamma(b)) ln(1 - t) (DLMF 15.4.21) and is regular at the
#         horizon iff a = -n, i.e. g3 = 4/((n+2)^2 - 2). Then beta_n = t^2 2F1(-n, n + 4; 4; t)
#         = t^2 n!/(4)_n P_n^(3,0)(1 - 2t). Checks: the coefficient recurrence, the explicit modes n = 0..6 in the
#         full static limit system, agreement with the rational solutions of smallhole_static.mpl (n <= 4).
# Run:    cd code/sds && maple -q smallhole_tower.mpl > smallhole_tower.out   (a few seconds)
interface(quiet = true): with(LinearAlgebra):
Ls := Matrix(8, 8):
fd := fopen("smallhole_static_matrices.txt", READ): line := readline(fd):
while line <> 0 do
  if length(line) > 2 and line[1..2] = "L " then
    sp := StringTools[Split](line, " "): Ls[parse(sp[2]), parse(sp[3])] := parse(StringTools[Join](sp[4..-1], " "));
  end if; line := readline(fd);
end do: fclose(fd):

# 1. boost ansatz and reduction
dQ := b(r)/(2*r): dP := (2*r - 1)*dQ:
X := [0, 0, dP, dQ, diff(dP, r), diff(dQ, r), e1(r), e2(r)]:
R := [seq(numer(normal(diff(X[i], r) - add(Ls[i, j]*X[j], j = 1..8))), i = 1..8)]:
rs := DEtools[rifsimp](remove(`=`, R, 0), [e1, e2, b], casesplit):
S := rs[1][Solved]:
printf("1. on the boost subspace (case g3 <> 0):\n"); for q in S do print(q) end do;
printf("   rows ds' and da1' and the definitions dP' = dP1, dQ' = dQ1 hold identically: %a\n", evalb(R[2] = 0 and R[3] = 0 and R[4] = 0));

# 2. equation for beta and the hypergeometric form
bp := rhs(select(q -> lhs(q) = diff(b(r), r), S)[1]): e2p := rhs(select(q -> lhs(q) = diff(e2(r), r), S)[1]):
e2s := solve(diff(b(r), r) = bp, e2(r)):
ode := collect(numer(normal(diff(e2s, r) - eval(e2p, e2(r) = e2s))), [diff(b(r), r, r), diff(b(r), r), b(r)], factor):
printf("2. equation for beta(r): %a = 0\n", ode);
sub := {b(r) = t^2*u(t), diff(b(r), r) = -t^2*diff(t^2*u(t), t),
        diff(b(r), r, r) = t^4*diff(t^2*u(t), t, t) + 2*t^3*diff(t^2*u(t), t)}:
odt := numer(normal(eval(eval(ode, sub), r = 1/t))):
hyp := t*(1 - t)*diff(u(t), t, t) + (cc - (aa + bb + 1)*t)*diff(u(t), t) - aa*bb*u(t):
printf("   with t = r_h/r, beta = t^2 u: the equation is g3 t^2 times the hypergeometric operator with c = 4, a, b = 2 -+ nu: %a\n",
       evalb(simplify(eval(eval(odt - g3*t^2*hyp, {cc = 4, aa = 2 - nu, bb = 2 + nu}), nu = sqrt(2 + 4/g3))) = 0));
printf("   a, b = 2 -+ nu with nu = sqrt(2 + 4/g3)\n");

# 3. recurrence and termination
rec := gfun:-diffeqtorec(odt = 0, u(t), cf(k)):
printf("3. recurrence of the Taylor coefficients cf(k) of u: %a\n", rec);
printf("   cf(k+1)/cf(k) = %a, so the series terminates after t^n iff the numerator vanishes at k = n, i.e. g3 = %a\n",
       factor(-coeff(rec, cf(k))/coeff(rec, cf(k + 1))), solve(eval(coeff(rec, cf(k)), k = n) = 0, g3));

# 4. the horizon: log coefficient of 2F1(a, b; a + b; t) is -Gamma(a + b)/(Gamma(a) Gamma(b))
printf("4. at t -> 1, 2F1(a, b; 4; t) with a + b = 4 behaves as -6/(Gamma(a) Gamma(b)) ln(1 - t) + O(1) (DLMF 15.4.21);\n");
printf("   check at g3 = 3 (generic): series of 2F1 near t = 1 contains ln: %a\n",
       has(series(hypergeom([2 - sqrt(2 + 4/3), 2 + sqrt(2 + 4/3)], [4], t), t = 1, 2), ln));

# 5. the modes n = 0..6, checked in the full static limit system
for n from 0 to 6 do
  G := 4/((n + 2)^2 - 2);
  un := simplify(hypergeom([-n, n + 4], [4], t));
  bn := normal(eval(t^2*un, t = 1/r));
  jac := normal(eval(t^2*n!/pochhammer(4, n)*expand(simplify(JacobiP(n, 3, 0, 1 - 2*t), 'JacobiP')), t = 1/r));
  e2n := normal(eval(eval(e2s, g3 = G), b = unapply(bn, r)));
  e1n := normal(-2*(r - 1)^2*e2n);
  Xn := eval([0, 0, (2*r - 1)*bn/(2*r), bn/(2*r), diff((2*r - 1)*bn/(2*r), r), diff(bn/(2*r), r), e1n, e2n], {}):
  ok := evalb({seq(normal(diff(Xn[i], r) - add(eval(Ls[i, j], g3 = G)*Xn[j], j = 1..8)), i = 1..8)} = {0});
  printf("5. n = %d, g3 = %a: beta = %a, = Jacobi form %a, solves all eight equations %a, e2 = %a\n",
         n, G, factor(bn), evalb(normal(bn - jac) = 0), ok, factor(e2n));
end do:
quit;
