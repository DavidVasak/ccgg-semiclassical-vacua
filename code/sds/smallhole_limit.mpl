# === CCGG semiclassical vacua, draft V12 ===
# code/sds/smallhole_limit.mpl
# Radial perturbations of Schwarzschild-de Sitter in the small-hole limit r_h << L = sqrt(g1)/Mp
# Paper:  Sec. 5.5 (small black holes and the torsion coupling, threshold g3*), appendix on the radial numerics
# Task:   A2 (notes/STATUS.md): the limit r_h/L -> 0 of the radial equations, so that the rates Omega/kappa_h and
#         the threshold g3* follow from equations that contain g3/Mp^2 only
# Method: By the scaling symmetry the limit is r_h = 1 fixed (Mp = 1, M = 1/2), g1 -> infinity, lam = O(1/g1) -> 0,
#         i.e. Schwarzschild with a large quadratic-curvature coupling. Field ansatz, Lagrangian and ingoing gauge
#         exactly as in ../tdep/tdep_derive.mpl; perturbations ~ exp(Om v).
#         Part A (why g3 survives the limit): the term -g1/4 R_ijkl R^ijkl is a Yang-Mills action of the connection
#         with the metric e.e. It is blind to a boost of the connection alone and to a Weyl rescaling of the
#         vierbein, so the trace TR and the antisymmetric part AS of the vierbein equation contain no g1 (checked
#         off shell). Around Schwarzschild its linearisation has three flat directions (free functions): the two
#         symmetries and a third one found here. Along them the dynamics is set by the Einstein and torsion
#         terms, hence by g3.
#         Part B (the limit system): the full linearised equations reduce (rifsimp) to a first-order system
#         Y' = M(r) Y of dimension 7, Y = (dh, ds, da1, da2, dP, dQ, dQ'), with M = g1 M1 + M0 + M_1/g1 + ...
#         M1 = v w^T is nilpotent of rank one and (w^T)' + w^T M0 = c w^T, so the combination w^T Y is not
#         fast but small: with eta = g1 w^T Y the limit g1 -> infinity is regular,
#             Y' = M0 Y + v eta,   eta' = c eta + w^T M_1 Y,   w^T Y = 0,
#         a system of order 7 (as the full one) in X = (ds, da1, da2, dP, dQ, dQ', eta), dh from w^T Y = 0.
#         Part C: singular points of the limit system. Horizon r = 1: exponents 0 (four times), -2 Om, -2 Om - 1
#         (twice), so four regular solutions. Infinity: rates 0 (four) and -2 Om (three outgoing). 4 + 3 = 7, so
#         a mode is a zero of a 7x7 matching determinant. The root r_s of 2 Om r^2 - 4 r + 1 is an apparent
#         singularity of this elimination (exponents 0 and 1), avoided by a path in the complex r plane.
#         Output: smallhole_limit_matrices.txt with the limit matrix L(r; Om, g3) and, for checks at finite g1,
#         the full matrix M(r; Om, g3, g1) at lam = 0; read by smallhole_modes.py.
# Run:    cd code/sds && maple -q smallhole_limit.mpl > smallhole_limit.out   (about 10 s)
interface(quiet = true):
with(LinearAlgebra):
st := time():
X := [v, r, theta, phi]:
ETA := Matrix(4, 4, [[1, 0, 0, 0], [0, -1, 0, 0], [0, 0, -1, 0], [0, 0, 0, -1]]):
FN := [E00, E01, E10, E11, rho, a1, a2, P, Q]:
NAMES := ["E00", "E01", "E10", "E11", "rho", "a1", "a2", "P", "Q"]:
e := Matrix(4, 4, [[E00(v, r), E01(v, r), 0, 0], [E10(v, r), E11(v, r), 0, 0],
                   [0, 0, rho(v, r), 0], [0, 0, 0, rho(v, r)*sin(theta)]]):
ei := simplify(MatrixInverse(e)):                       # ei[mu, k] = e_k^mu
dete := simplify(Determinant(e)):
ol := Array(1..4, 1..4, 1..4, fill = 0):                # omega_{ij mu}, lower Lorentz indices
setp := proc(A, i, j, vec) local m; for m from 1 to 4 do A[i, j, m] := vec[m]; A[j, i, m] := -vec[m] end do end proc:
setp(ol, 1, 2, [a1(v, r), a2(v, r), 0, 0]):
setp(ol, 1, 3, [0, 0, P(v, r), 0]): setp(ol, 1, 4, [0, 0, 0, P(v, r)*sin(theta)]):
setp(ol, 2, 3, [0, 0, Q(v, r), 0]): setp(ol, 2, 4, [0, 0, 0, Q(v, r)*sin(theta)]):
setp(ol, 3, 4, [0, 0, 0, cos(theta)]):
om := Array(1..4, 1..4, 1..4, (i, j, m) -> ETA[i, i]*ol[i, j, m]):
R := Array(1..4, 1..4, 1..4, 1..4, (i, j, m, n) -> diff(om[i, j, n], X[m]) - diff(om[i, j, m], X[n])
        + add(om[i, q, m]*om[q, j, n] - om[i, q, n]*om[q, j, m], q = 1..4)):
S := Array(1..4, 1..4, 1..4, (i, m, n) -> (diff(e[i, m], X[n]) - diff(e[i, n], X[m])
        + add(om[i, j, n]*e[j, m] - om[i, j, m]*e[j, n], j = 1..4))/2):
Rf := Array(1..4, 1..4, 1..4, 1..4, (i, j, k, l) -> normal(add(add(R[i, j, m, n]*ei[m, k]*ei[n, l], m = 1..4), n = 1..4))):
Sf := Array(1..4, 1..4, 1..4, (i, k, l) -> normal(add(add(S[i, m, n]*ei[m, k]*ei[n, l], m = 1..4), n = 1..4))):
RR := add(add(add(add(ETA[i, i]*ETA[j, j]*ETA[k, k]*ETA[l, l]*Rf[i, j, k, l]^2, l = 1..4), k = 1..4), j = 1..4), i = 1..4):
SS := add(add(add(ETA[i, i]*ETA[k, k]*ETA[l, l]*Sf[i, k, l]^2, l = 1..4), k = 1..4), i = 1..4):
Rs := add(add(ETA[j, j]*Rf[i, j, i, j], j = 1..4), i = 1..4):
Lag := -g1/4*RR - (Rs + 2*lam)/2 + g3/2*SS:
Ld := expand(simplify(dete*Lag/sin(theta))):
printf("Lagrangian density / sin(theta) free of theta: %a  (%.0f s)\n", not has(Ld, theta), time() - st);
# Euler-Lagrange equations EL[k] = delta S / delta FN[k] for functions of (v, r)
subsin := []: subsout := []:
for k from 1 to nops(FN) do
  f := FN[k](v, r);
  subsin := [op(subsin), diff(f, v) = Fv[k], diff(f, r) = Fr[k], f = F0[k]];
  subsout := [op(subsout), F0[k] = f, Fv[k] = diff(f, v), Fr[k] = diff(f, r)];
end do:
Ls := subs(op(subsin), Ld):
EL := table():
for k from 1 to nops(FN) do
  EL[k] := expand(subs(op(subsout), diff(Ls, F0[k])) - diff(subs(op(subsout), diff(Ls, Fv[k])), v)
           - diff(subs(op(subsout), diff(Ls, Fr[k])), r));
end do:
printf("Euler-Lagrange equations done (%.0f s)\n", time() - st);
# background: Schwarzschild-de Sitter in the ingoing gauge, torsion-free connection (../tdep/tdep_num.bg_sds)
h0 := 1 - 2*M/r - lam*r^2/3:
BGF := [(1 + h0)/2, -1, (h0 - 1)/2, -1, r, -diff(h0, r)/2, 0, (h0 - 1)/2, -(h0 + 1)/2]:
bgsub := {seq(FN[k] = unapply(BGF[k], v, r), k = 1..9)}:
linon := proc(ex, K) local s, k;        # linearisation along a change K (list of 9), divided by exp(Om v)
  s := {seq(FN[k] = unapply(BGF[k] + ep*K[k], v, r), k = 1..9)};
  return normal(eval(diff(eval(ex, s), ep), ep = 0)/exp(Om*v));
end proc:
tf := {seq(seq(seq(normal(eval(Sf[i, k, l], bgsub)), l = 1..4), k = 1..4), i = 1..4)}:
printf("CHECK  background torsion-free: %a;  g1-part and rest of all nine equations vanish on it: %a\n",
       evalb(tf = {0}), evalb({seq(normal(coeff(eval(EL[k], bgsub), g1, 1)), k = 1..9),
                               seq(normal(coeff(eval(EL[k], bgsub), g1, 0)), k = 1..9)} = {0}));

# ===============================================================================================================
# Part A: flat directions of the quadratic-curvature term around Schwarzschild
# Weyl:  delta e^i_mu = psi e^i_mu, delta rho = psi rho.   Boost of e alone: delta e^0 = chi e^1, delta e^1 = chi e^0.
TR := add(FN[k](v, r)*EL[k], k = 1..5):
AS := E10(v, r)*EL[1] + E11(v, r)*EL[2] + E00(v, r)*EL[3] + E01(v, r)*EL[4]:
printf("A1  g1-part of the trace TR / of the antisymmetric part AS of the vierbein equation, off shell: %a / %a\n",
       normal(coeff(TR, g1, 1)), normal(coeff(AS, g1, 1)));
# (i) boost of the connection alone: omega -> omega + [X, omega] - dX, X^0_1 = X^1_0 = bt(r) exp(Om v)
Xb := c -> Matrix(4, 4, [[0, c, 0, 0], [c, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]):
dconn := proc(c) local A, m, Om_m, Xm, i, j;
  A := Array(1..4, 1..4, 1..4, fill = 0); Xm := Xb(c);
  for m from 1 to 4 do
    Om_m := Matrix(4, 4, (i, j) -> eval(om[i, j, m], bgsub));
    Om_m := Xm . Om_m - Om_m . Xm - map(diff, Xm, X[m]);
    for i from 1 to 4 do for j from 1 to 4 do A[i, j, m] := ETA[i, i]*Om_m[i, j] end do end do;
  end do;
  return A;
end proc:
dcb := dconn(bt(r)*exp(Om*v)):
KB := [0, 0, 0, 0, 0, dcb[1, 2, 1], dcb[1, 2, 2], dcb[1, 3, 3], dcb[2, 3, 3]]:
# (ii) Weyl factor ps(r) exp(Om v), returned to the gauge by xi^r = -r psi and a boost chi = psi (solved below)
psv := ps(r)*exp(Om*v): xr := XR(v, r): ch := CH(v, r):
eb := Matrix(2, 2, [[BGF[1], BGF[2]], [BGF[3], BGF[4]]]):
lie := (fv, fr) -> [xr*diff(fv, r) + fr*diff(xr, v), xr*diff(fr, r) + fr*diff(xr, r)]:
de := Matrix(2, 2):
for i from 1 to 2 do
  lv := lie(eb[i, 1], eb[i, 2]);
  for m from 1 to 2 do de[i, m] := psv*eb[i, m] + lv[m] + ch*eb[3 - i, m] end do;
end do:
drho := psv*r + xr:
gs0 := solve({drho = 0, de[1, 1] - de[2, 1] = 0, de[1, 2] - de[2, 2] = 0}, {XR(v, r), CH(v, r)}):
gsol := {XR = unapply(eval(XR(v, r), gs0), v, r), CH = unapply(eval(CH(v, r), gs0), v, r)}:
dcw := dconn(eval(ch, gsol)):
for m from 1 to 4 do for i to 4 do for j to 4 do
  bgc := eval(ol[i, j, m], bgsub);
  if m <= 2 then lv := eval(xr*diff(bgc, r) + eval(ol[i, j, 2], bgsub)*diff(xr, X[m]), gsol)
  else lv := eval(xr*diff(bgc, r), gsol) end if;
  dcw[i, j, m] := dcw[i, j, m] + lv;
end do end do end do:
dEw := map(ex -> normal(eval(ex, gsol)), de):
KW := [dEw[1, 1], dEw[1, 2], dEw[2, 1], dEw[2, 2], normal(eval(drho, gsol)), dcw[1, 2, 1], dcw[1, 2, 2], dcw[1, 3, 3], dcw[2, 3, 3]]:
# (iii) third flat direction: in the gauge ds = da2 = 0 (which removes bt and ps) rifsimp leaves dh free, with
#       (dP + dQ)' = 0; for dP + dQ = 0 it is local in al(r) = da1
K0 := [dh(r)/2*exp(Om*v), 0, dh(r)/2*exp(Om*v), 0, 0, da1(r)*exp(Om*v), 0, dP(r)*exp(Om*v), dQ(r)*exp(Om*v)]:
rs := DEtools[rifsimp]([seq(numer(normal(eval(linon(coeff(EL[k], g1, 1), K0), lam = 0))), k = 1..9)], [[da1, dP, dQ], [dh]]):
sl := {op(rs[Solved])}:
e1 := eval(eval(diff(da1(r), r) - eval(diff(da1(r), r), sl), dP(r) = -dQ(r)), da1 = al):
dQs := solve(e1, dQ(r)):
e2 := eval(eval(diff(dQ(r), r) - eval(diff(dQ(r), r), sl), dP(r) = -dQ(r)), da1 = al):
dhs := normal(solve(eval(e2, dQ = unapply(dQs, r)), dh(r))):
K3 := [dhs/2*exp(Om*v), 0, dhs/2*exp(Om*v), 0, 0, al(r)*exp(Om*v), 0, -dQs*exp(Om*v), dQs*exp(Om*v)]:
printf("A2  third direction: da1 = al, dQ = -dP = %a,\n    dh = %a\n", dQs, collect(dhs, al, factor));
for k from 1 to 9 do
  c1 := coeff(EL[k], g1, 1);
  printf("A3  %-3s  g1-part vanishes on: boost of connection %a, Weyl %a, third direction (lam = 0) %a\n", NAMES[k],
         evalb(linon(c1, KB) = 0), evalb(linon(c1, KW) = 0), evalb(normal(eval(linon(c1, K3), lam = 0)) = 0));
end do:
# count of free functions: local solutions of the g1-part among Taylor polynomials of degree n around r0 = 2
Kg := [dh(r)/2*exp(Om*v), -ds(r)*exp(Om*v), dh(r)/2*exp(Om*v), -ds(r)*exp(Om*v), 0,
       da1(r)*exp(Om*v), da2(r)*exp(Om*v), dP(r)*exp(Om*v), dQ(r)*exp(Om*v)]:
UN := [dh, ds, da1, da2, dP, dQ]:
Ag := [seq(normal(eval(linon(coeff(EL[k], g1, 1), Kg), {M = 1/2, lam = 0, Om = 9/20})), k = 1..9)]:
nulldim := proc(ops, n) local sub, eqs, k, j, ex, vars;
  sub := {seq(UN[k] = unapply(add(c[k, j]*(r - 2)^j, j = 0..n), r), k = 1..6)};
  vars := [seq(seq(c[k, j], j = 0..n), k = 1..6)]; eqs := [];
  for k from 1 to nops(ops) do
    ex := series(numer(normal(eval(ops[k], sub))), r = 2, n - 1);
    eqs := [op(eqs), seq(coeff(convert(ex, polynom), r - 2, j), j = 0..n - 2)];
  end do;
  return nops(vars) - Rank(GenerateMatrix(eqs, vars)[1]);
end proc:
nd := [seq(nulldim(Ag, n), n = [8, 10, 12])]:
printf("A4  local solutions of the g1-part at degree 8, 10, 12: %a -> %a free functions  (%.0f s)\n",
       nd, (nd[3] - nd[1])/4, time() - st);

# ===============================================================================================================
# Part B: the full linearised system as a first-order system and its limit g1 -> infinity (M = 1/2, lam = 0)
Lfull := [seq(numer(normal(eval(linon(EL[k], Kg), {M = 1/2, lam = 0}))), k = 1..9)]:
rsf := DEtools[rifsimp](Lfull, [[dh, ds, da1, da2, dP, dQ]]):
printf("B1  full system, leading derivatives %a, pivots %a\n", map(lhs, rsf[Solved]), rsf[Pivots]);
Yv := [dh(r), ds(r), da1(r), da2(r), dP(r), dQ(r), dQ1]:
sub1 := diff(dQ(r), r) = dQ1:
rhsY := table(): rhsY[6] := dQ1:
for q in rsf[Solved] do
  if lhs(q) = diff(dQ(r), r, r) then rhsY[7] := subs(sub1, rhs(q)) end if;
  for i from 1 to 5 do if lhs(q) = diff(UN[i](r), r) then rhsY[i] := subs(sub1, rhs(q)) end if end do;
end do:
Mm := Matrix(7, 7, (i, j) -> normal(coeff(collect(expand(numer(rhsY[i])), Yv, distributed), Yv[j], 1)/denom(rhsY[i]))):
printf("B1  matrix form exact: %a\n", evalb({seq(normal(add(Mm[i, j]*Yv[j], j = 1..7) - rhsY[i]), i = 1..7)} = {0}));
M1 := map(x -> normal(limit(x/g1, g1 = infinity)), Mm):
M0 := map(x -> normal(limit(x, g1 = infinity)), map(normal, Mm - g1*M1)):
Mm1 := map(x -> normal(limit(x, g1 = infinity)), map(normal, g1*(Mm - g1*M1 - M0))):
vv := Column(M1, 1): ww := Row(M1, 1)/vv[1]:
printf("B2  M1 = v w^T: %a, rank %d, w^T v = %a\n", Equal(map(normal, M1 - vv . ww), ZeroMatrix(7)), Rank(M1), normal(ww . vv));
C2 := map(normal, map(diff, ww, r) + ww . M0):
cc := normal(C2[1]/ww[1]):
printf("B2  (w^T)' + w^T M0 = c w^T: %a,  c = %a\n", evalb({seq(normal(C2[j] - cc*ww[j]), j = 1..7)} = {0}), factor(cc));
wl := convert(ww, list):
Y1 := -add(wl[j]*Yv[j], j = 2..7)/wl[1]:
Xv := [op(Yv[2..7]), eta]:
Ysub := [Y1, op(Yv[2..7])]:
rhsL := [seq(add(M0[i, j]*Ysub[j], j = 1..7) + vv[i]*eta, i = 2..7),
         cc*eta + add(add(wl[i]*Mm1[i, j], i = 1..7)*Ysub[j], j = 1..7)]:
Lm := Matrix(7, 7, (i, j) -> normal(coeff(expand(rhsL[i]), Xv[j], 1))):
printf("B3  limit system built: exact %a, free of g1 %a, contains g3 %a  (%.0f s)\n",
       evalb({seq(normal(add(Lm[i, j]*Xv[j], j = 1..7) - rhsL[i]), i = 1..7)} = {0}), not has(Lm, g1), has(Lm, g3), time() - st);

# ===============================================================================================================
# Part C: singular points of the limit system
R1 := map(x -> normal(limit((r - 1)*x, r = 1)), Lm):
printf("C1  horizon r = 1: simple pole %a, exponents %a\n",
       Equal(map(x -> normal(limit((r - 1)^2*x, r = 1)), Lm), ZeroMatrix(7)), [Eigenvalues(R1)]);
Lo := eval(Lm, Om = 9/20): rsv := (2 + sqrt(4 - 2*9/20))/(2*9/20):
Rs := map(x -> simplify(limit((r - rsv)*x, r = rsv)), Lo):
printf("C2  apparent point r_s = %.4f (Om = 9/20): exponents %a\n", evalf(rsv), evalf([Eigenvalues(Rs)]));
Lsc := Matrix(7, 7, (i, j) -> normal(Lm[i, j]*r^(6*(`if`(j = 7, 1, 0) - `if`(i = 7, 1, 0))))):   # eta = r^6 Z7
printf("C3  infinity (eta = r^6 Z7): bounded %a, rates %a\n",
       Equal(map(x -> `if`(limit(abs(eval(x, {Om = 9/20, g3 = 5/7})), r = infinity) = infinity, 1, 0), Lsc), ZeroMatrix(7)),
       [Eigenvalues(map(x -> limit(x, r = infinity), Lsc))]);

# ===============================================================================================================
fd := fopen("smallhole_limit_matrices.txt", WRITE):
fprintf(fd, "# limit system X' = L X, X = %s, dh = %s; full system Y' = M Y, Y = %s (M = 1/2, lam = 0)\n",
        convert(Xv, string), convert(Y1, string), convert(Yv, string)):
for i to 7 do for j to 7 do fprintf(fd, "L %d %d %s\n", i, j, convert(Lm[i, j], string)) end do end do:
for i to 7 do for j to 7 do fprintf(fd, "M %d %d %s\n", i, j, convert(Mm[i, j], string)) end do end do:
fclose(fd):
printf("written smallhole_limit_matrices.txt  (%.0f s)\n", time() - st);
quit;
