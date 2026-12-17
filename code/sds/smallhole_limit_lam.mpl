# === CCGG semiclassical vacua, draft V12 ===
# code/sds/smallhole_limit_lam.mpl
# Time-dependent small-hole limit with g1*lambda kept: is the limit system for Omega <> 0 independent of Lt = g1 lam?
# Paper:  Sec. 5.5 (radial rates of small black holes, Fig. g3scan), appendix on the radial numerics
# Task:   V11-T5 (notes/T5_bhB.md): smallhole_limit.mpl sets lambda = O(1/g1) -> 0 and drops g1 lambda = O(1); the
#         static limit does depend on it (smallhole_static_lam.mpl). Here Part B of smallhole_limit.mpl is repeated with
#         lambda = Lt/g1 and the limit matrix compared with smallhole_limit_matrices.txt.
# Run:    cd code/sds && maple -q smallhole_limit_lam.mpl > smallhole_limit_lam.out   (about a minute)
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
# Part B: the full linearised system as a first-order system and its limit g1 -> infinity (M = 1/2, lam = Lt/g1)
Kg := [dh(r)/2*exp(Om*v), -ds(r)*exp(Om*v), dh(r)/2*exp(Om*v), -ds(r)*exp(Om*v), 0,
       da1(r)*exp(Om*v), da2(r)*exp(Om*v), dP(r)*exp(Om*v), dQ(r)*exp(Om*v)]:
UN := [dh, ds, da1, da2, dP, dQ]:
Lfull := [seq(numer(normal(eval(linon(EL[k], Kg), {M = 1/2, lam = Lt/g1}))), k = 1..9)]:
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


dL := map(normal, Lm - eval(Lm, Lt = 0)):
printf("B4  limit system depends on Lt: %a; entries: %a\n", has(Lm, Lt), [seq(seq(`if`(dL[i, j] <> 0, [i, j], NULL), j = 1..7), i = 1..7)]);
L0 := Matrix(7, 7):
fd := fopen("smallhole_limit_matrices.txt", READ): line := readline(fd):
while line <> 0 do
  if length(line) > 2 and line[1..2] = "L " then
    sp := StringTools[Split](line, " "): L0[parse(sp[2]), parse(sp[3])] := parse(StringTools[Join](sp[4..-1], " "));
  end if; line := readline(fd);
end do: fclose(fd):
printf("B4  at Lt = 0 identical to smallhole_limit_matrices.txt: %a\n", Equal(map(normal, eval(Lm, Lt = 0) - L0), ZeroMatrix(7)));
for i to 7 do for j to 7 do if dL[i, j] <> 0 then printf("    L[%d,%d] - L(Lt=0) = %a\n", i, j, factor(dL[i, j])) end if end do end do:
for LtV in [1, 13/5, 4] do
  fn := sprintf("smallhole_limit_lam%s_matrices.txt", StringTools[SubstituteAll](convert(evalf(LtV, 3), string), ".", "p"));
  fd := fopen(fn, WRITE):
  fprintf(fd, "# limit system X' = L X with g1 lambda = Lt = %a (smallhole_limit_lam.mpl), X = %s\n", LtV, convert(Xv, string)):
  for i to 7 do for j to 7 do fprintf(fd, "L %d %d %s\n", i, j, convert(eval(Lm[i, j], Lt = LtV), string)) end do end do:
  fclose(fd): printf("written %s\n", fn);
end do:
printf("done (%.0f s)\n", time() - st);
quit;
