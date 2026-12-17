# === CCGG semiclassical vacua, draft V12 ===
# code/sds/smallhole_static_lam.mpl
# Static small-hole limit with g1*lambda kept: does the limit system depend on Lt = g1 lambda?
# Paper:  Sec. 5.5 (static modes of small black holes, eqs. g3tower, betahyp), V11-T5 (black hole inside vacuum B)
# Task:   V11-T5 (notes/T5_bhB.md): smallhole_static.mpl takes lambda = O(1/g1) -> 0 and drops g1 lambda, which is
#         O(1) for every lambda in the stable windows (g1 lambda_c = 3(4 + g3)/16); smallhole_limit.mpl notes that the
#         third flat direction of the g1 term is flat only at lambda = 0.
# Method: As smallhole_static.mpl Part A (static linearisation around Schwarzschild-de Sitter, ingoing gauge, r_h = 1
#         at leading order, M = 1/2), but with lambda = Lt/g1 before the limit g1 -> infinity. Reports the rank-2
#         split M = g1 M1 + M0 + M_1/g1 and the condition (W^T)' + W^T M0 = C W^T, the Lt-dependence of the limit
#         matrix Ls, its exponents at the horizon and at infinity, whether the boost subspace still closes (rifsimp as
#         in smallhole_tower.mpl), and whether the exact modes n = 0, 1 (g3 = 2, 4/7) survive for Lt <> 0.
# Run:    cd code/sds && maple -q smallhole_static_lam.mpl > smallhole_static_lam.out   (a few minutes)
interface(quiet = true):
with(LinearAlgebra):
st := time():
# Run:    cd code/sds && maple -q smallhole_static.mpl > smallhole_static.out   (about 1 min)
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
# Part A: static linearised equations and their limit g1 -> infinity

# ===============================================================================================================
# Part A with lambda = Lt/g1
UN := [dh, ds, da1, da2, dP, dQ]:
Kg := [dh(r)/2, -ds(r), dh(r)/2, -ds(r), 0, da1(r), da2(r), dP(r), dQ(r)]:
Lst := [seq(numer(normal(eval(eval(linon(EL[k], Kg), {Om = 0, M = 1/2}), lam = Lt/g1))), k = 1..9)]:
rsf := DEtools[rifsimp](Lst, [[dh, ds, da1, da2, dP, dQ]]):
printf("A1  static system (lam = Lt/g1): leading derivatives %a, pivots %a  (%.0f s)\n", map(lhs, rsf[Solved]), rsf[Pivots], time() - st);
Yv := [dh(r), ds(r), da1(r), da2(r), dP(r), dQ(r), dP1, dQ1]:
sub1 := {diff(dP(r), r) = dP1, diff(dQ(r), r) = dQ1}:
rhsY := table(): rhsY[5] := dP1: rhsY[6] := dQ1:
for q in rsf[Solved] do
  if lhs(q) = diff(dP(r), r, r) then rhsY[7] := subs(sub1, rhs(q)) end if;
  if lhs(q) = diff(dQ(r), r, r) then rhsY[8] := subs(sub1, rhs(q)) end if;
  for i from 1 to 4 do if lhs(q) = diff(UN[i](r), r) then rhsY[i] := subs(sub1, rhs(q)) end if end do;
end do:
Mm := Matrix(8, 8, (i, j) -> normal(coeff(collect(expand(numer(rhsY[i])), Yv, distributed), Yv[j], 1)/denom(rhsY[i]))):
M1 := map(x -> normal(limit(x/g1, g1 = infinity)), Mm):
M0 := map(x -> normal(limit(x, g1 = infinity)), map(normal, Mm - g1*M1)):
Mm1 := map(x -> normal(limit(x, g1 = infinity)), map(normal, g1*(Mm - g1*M1 - M0))):
printf("A2  M - g1 M1 - M0 - M_1/g1 = O(1/g1^2): %a;  rank M1 = %d;  M1^2 = 0: %a;  M1 depends on Lt: %a\n",
       Equal(map(x -> normal(limit(x*g1, g1 = infinity)), map(normal, g1*(Mm - g1*M1 - M0 - Mm1/g1))), ZeroMatrix(8)),
       Rank(M1), Equal(map(normal, M1 . M1), ZeroMatrix(8)), has(M1, Lt));
printf("A2  M0 depends on Lt: %a;  entries of M0 that do: %a\n", has(M0, Lt),
       [seq(seq(`if`(has(M0[i, j], Lt), [i, j], NULL), j = 1..8), i = 1..8)]);
WT := Matrix([[Row(M1, 1)], [Row(M1, 4)]]):
Vs := Matrix(8, 2, symbol = vv):
V := map(normal, eval(Vs, solve({seq(seq(numer(normal((M1 - Vs . WT)[i, j])), j = 1..8), i = 1..8)},
                                 {seq(seq(vv[i, j], j = 1..2), i = 1..8)}))):
printf("A2  M1 = V W^T: %a;  W^T V = 0: %a\n", Equal(map(normal, M1 - V . WT), ZeroMatrix(8)), Equal(map(normal, WT . V), ZeroMatrix(2)));
D2 := map(normal, map(diff, WT, r) + WT . M0):
Cs := Matrix(2, 2, symbol = cc):
solC := solve({seq(seq(numer(normal((D2 - Cs . WT)[i, j])), j = 1..8), i = 1..2)}, {seq(seq(cc[i, j], j = 1..2), i = 1..2)}):
if solC = NULL or solC = {} then
  printf("A3  (W^T)' + W^T M0 = C W^T has NO solution for Lt <> 0: the limit is not regular (fast solutions)\n");
  D2r := map(normal, D2);
  printf("A3  W^T M0 + (W^T)' = %a\n", convert(D2r, listlist));
  quit;
end if:
C := map(factor, eval(Cs, solC)):
printf("A3  (W^T)' + W^T M0 = C W^T: %a,  C = %a\n", Equal(map(normal, D2 - C . WT), ZeroMatrix(2, 8)), convert(C, listlist));
Ysym := [dh, ds, da1, da2, dP, dQ, dP1, dQ1]:
cs := solve(convert(WT . Vector(Ysym), list), {dh, da2}):
Xv := [ds, da1, dP, dQ, dP1, dQ1, e1, e2]:
Ysub := Vector(eval(Ysym, cs)):
rhsYl := M0 . Ysub + V . Vector([e1, e2]):
rhsE := C . Vector([e1, e2]) + (WT . Mm1) . Ysub:
rhsX := [seq(rhsYl[i], i = [2, 3, 5, 6, 7, 8]), rhsE[1], rhsE[2]]:
LsL := Matrix(8, 8, (i, j) -> normal(coeff(expand(rhsX[i]), Xv[j], 1))):
dL := map(normal, LsL - eval(LsL, Lt = 0)):
printf("A4  limit system with Lt: entries that depend on Lt: %a\n", [seq(seq(`if`(dL[i, j] <> 0, [i, j], NULL), j = 1..8), i = 1..8)]);
for i to 8 do for j to 8 do if dL[i, j] <> 0 then printf("    Ls[%d,%d] - Ls(Lt=0) = %a\n", i, j, factor(dL[i, j])) end if end do end do:
# compare with the stored lambda = 0 limit system
Ls0 := Matrix(8, 8):
fd := fopen("smallhole_static_matrices.txt", READ): line := readline(fd):
while line <> 0 do
  if length(line) > 2 and line[1..2] = "L " then
    sp := StringTools[Split](line, " "): Ls0[parse(sp[2]), parse(sp[3])] := parse(StringTools[Join](sp[4..-1], " "));
  end if; line := readline(fd);
end do: fclose(fd):
printf("A4  at Lt = 0 identical to smallhole_static_matrices.txt: %a  (%.0f s)\n", Equal(map(normal, eval(LsL, Lt = 0) - Ls0), ZeroMatrix(8)), time() - st);

# exponents
printf("B1  horizon exponents (Lt symbolic): %a\n", [Eigenvalues(map(x -> normal(limit((r - 1)*x, r = 1)), LsL))]);
pp := [2, 0, 2, 1, 1, 0, 1, 0]:
Lz := Matrix(8, 8, (i, j) -> normal(r^(pp[j] - pp[i])*LsL[i, j] - `if`(i = j, pp[i]/r, 0))):
Ainf := map(x -> normal(limit(r*x, r = infinity)), Lz):
printf("B2  infinity: r Lz bounded %a, exponents nu = %a\n", not has(Ainf, infinity), [Eigenvalues(Ainf)]);

# boost subspace with Lt
dQb := b(r)/(2*r): dPb := (2*r - 1)*dQb:
Xb := [0, 0, dPb, dQb, diff(dPb, r), diff(dQb, r), e1(r), e2(r)]:
Rb := [seq(numer(normal(diff(Xb[i], r) - add(LsL[i, j]*Xb[j], j = 1..8))), i = 1..8)]:
rsb := DEtools[rifsimp](remove(`=`, Rb, 0), [e1, e2, b], casesplit):
printf("C1  boost subspace with Lt (rifsimp): %a\n", rsb[1][Solved]);
if assigned(rsb[1][Constraint]) then printf("    constraints: %a\n", rsb[1][Constraint]) end if;
# exact modes n = 0 (g3 = 2, beta = 1/r^2) and n = 1 (g3 = 4/7, beta = (4r-5)/(4r^3), e2 = 5/r^5, e1 = -2(r-1)^2 e2)
for md in [[2, 1/r^2, 0], [4/7, (4*r - 5)/(4*r^3), 5/r^5]] do
  G := md[1]; bb := md[2]; ee := md[3];
  Xm := [0, 0, (2*r - 1)*bb/(2*r), bb/(2*r), diff((2*r - 1)*bb/(2*r), r), diff(bb/(2*r), r), -2*(r - 1)^2*ee, ee]:
  res := [seq(normal(diff(Xm[i], r) - add(eval(LsL[i, j], g3 = G)*Xm[j], j = 1..8)), i = 1..8)]:
  printf("C2  g3 = %a: exact mode of the lambda = 0 limit solves the Lt system: %a; residuals %a\n", G,
         evalb({op(res)} = {0}), map(factor, res));
end do:
printf("done (%.0f s)\n", time() - st);
quit;
