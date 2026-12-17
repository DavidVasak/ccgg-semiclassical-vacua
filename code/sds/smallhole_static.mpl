# === CCGG semiclassical vacua, draft V12 ===
# code/sds/smallhole_static.mpl
# Static perturbations of Schwarzschild in the small-hole limit: the zero modes where radial rates cross Omega = 0
# Paper:  Sec. 5.5 (small black holes and the torsion coupling, zero crossings, threshold g3* of the slow mode),
#         appendix on the radial numerics
# Task:   A2b (notes/STATUS.md): the exact g3* of the slow mode from the static limit equations (rank-2 split)
# Method: Field ansatz, Lagrangian, ingoing gauge and background exactly as in smallhole_limit.mpl (r_h = 1, Mp = 1,
#         M = 1/2, lam = 0). There the linear system was reduced for Omega <> 0 (rifsimp pivot Om <> 0); here the
#         static case Omega = 0 is reduced separately.
#         Part A: the static linearised equations are a first-order system Y' = M Y of order 8 (one more than for
#         Omega <> 0: the mass perturbation dM solves them only at Omega = 0). M = g1 M1 + M0 + M_1/g1 + O(1/g1^2)
#         with M1 = V W^T of rank 2, M1^2 = 0, and (W^T)' + W^T M0 = C W^T with a diagonal 2x2 matrix C. Hence
#         W^T Y is not fast; with eta = g1 W^T Y (two components e1, e2) the limit g1 -> infinity is regular:
#             Y' = M0 Y + V eta,   eta' = C eta + W^T M_1 Y,   W^T Y = 0,
#         a system of order 8 in X = (ds, da1, dP, dQ, dP1, dQ1, e1, e2) (dh and da2 follow from W^T Y = 0).
#         Part B: singular points. Horizon r = 1: exponents 0 (six times, one Jordan block of size 2), -1, -2, so five
#         analytic solutions (set A5). Infinity: Fuchsian after X_j = r^p_j Z_j; Z ~ r^nu with nu = 1, -1, -2, -2,
#         -3, -3, -4, -6, independent of g3; the eigenvectors fix the asymptotic solutions (two at nu = -3: a, b).
#         r = 0 is irregular (inside the horizon, irrelevant).
#         Part C: exact solutions. For every g3: the mass perturbation dM and the rescaling of the time coordinate
#         (with its compensating boost). Rational zero modes exist exactly at g3 = 4/((n+2)^2 - 2) = 2, 4/7, 2/7,
#         4/23, 2/17 (n = 0..4, checked), not at the other g3 = 4/(m+2) tested; n = 0 is the boost of the connection
#         with beta = 1/r^2 (exact for every g1, see the paper), n >= 1 need eta and exist in the limit only.
#         Output: smallhole_static_matrices.txt (limit matrix, scaling p, asymptotic eigenvectors), read by
#         smallhole_static.py, which finds the remaining zero modes (zeros of the coefficient of solution a).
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
UN := [dh, ds, da1, da2, dP, dQ]:
Kg := [dh(r)/2, -ds(r), dh(r)/2, -ds(r), 0, da1(r), da2(r), dP(r), dQ(r)]:       # static perturbation, gauge as before
Lst := [seq(numer(normal(eval(linon(EL[k], Kg), {Om = 0, M = 1/2, lam = 0}))), k = 1..9)]:
rsf := DEtools[rifsimp](Lst, [[dh, ds, da1, da2, dP, dQ]]):
printf("A1  static system: leading derivatives %a, pivots %a\n", map(lhs, rsf[Solved]), rsf[Pivots]);
Yv := [dh(r), ds(r), da1(r), da2(r), dP(r), dQ(r), dP1, dQ1]:
sub1 := {diff(dP(r), r) = dP1, diff(dQ(r), r) = dQ1}:
rhsY := table(): rhsY[5] := dP1: rhsY[6] := dQ1:
for q in rsf[Solved] do
  if lhs(q) = diff(dP(r), r, r) then rhsY[7] := subs(sub1, rhs(q)) end if;
  if lhs(q) = diff(dQ(r), r, r) then rhsY[8] := subs(sub1, rhs(q)) end if;
  for i from 1 to 4 do if lhs(q) = diff(UN[i](r), r) then rhsY[i] := subs(sub1, rhs(q)) end if end do;
end do:
Mm := Matrix(8, 8, (i, j) -> normal(coeff(collect(expand(numer(rhsY[i])), Yv, distributed), Yv[j], 1)/denom(rhsY[i]))):
printf("A1  matrix form Y' = M Y exact: %a\n", evalb({seq(normal(add(Mm[i, j]*Yv[j], j = 1..8) - rhsY[i]), i = 1..8)} = {0}));
M1 := map(x -> normal(limit(x/g1, g1 = infinity)), Mm):
M0 := map(x -> normal(limit(x, g1 = infinity)), map(normal, Mm - g1*M1)):
Mm1 := map(x -> normal(limit(x, g1 = infinity)), map(normal, g1*(Mm - g1*M1 - M0))):
printf("A2  M - g1 M1 - M0 - M_1/g1 = O(1/g1^2): %a;  rank M1 = %d;  M1^2 = 0: %a\n",
       Equal(map(x -> normal(limit(x*g1, g1 = infinity)), map(normal, g1*(Mm - g1*M1 - M0 - Mm1/g1))), ZeroMatrix(8)),
       Rank(M1), Equal(map(normal, M1 . M1), ZeroMatrix(8)));
WT := Matrix([[Row(M1, 1)], [Row(M1, 4)]]):
Vs := Matrix(8, 2, symbol = vv):
V := map(normal, eval(Vs, solve({seq(seq(numer(normal((M1 - Vs . WT)[i, j])), j = 1..8), i = 1..8)},
                                 {seq(seq(vv[i, j], j = 1..2), i = 1..8)}))):
printf("A2  M1 = V W^T: %a;  W^T V = 0: %a\n", Equal(map(normal, M1 - V . WT), ZeroMatrix(8)), Equal(map(normal, WT . V), ZeroMatrix(2)));
D2 := map(normal, map(diff, WT, r) + WT . M0):
Cs := Matrix(2, 2, symbol = cc):
C := map(factor, eval(Cs, solve({seq(seq(numer(normal((D2 - Cs . WT)[i, j])), j = 1..8), i = 1..2)}, {seq(seq(cc[i, j], j = 1..2), i = 1..2)}))):
printf("A3  (W^T)' + W^T M0 = C W^T: %a,  C = %a\n", Equal(map(normal, D2 - C . WT), ZeroMatrix(2, 8)), convert(C, listlist));
Ysym := [dh, ds, da1, da2, dP, dQ, dP1, dQ1]:
cs := solve(convert(WT . Vector(Ysym), list), {dh, da2}):
printf("A4  W^T Y = 0 gives  %a\n", map(q -> lhs(q) = collect(rhs(q), Ysym, factor), cs));
Xv := [ds, da1, dP, dQ, dP1, dQ1, e1, e2]:
Ysub := Vector(eval(Ysym, cs)):
rhsYl := M0 . Ysub + V . Vector([e1, e2]):
rhsE := C . Vector([e1, e2]) + (WT . Mm1) . Ysub:
rhsX := [seq(rhsYl[i], i = [2, 3, 5, 6, 7, 8]), rhsE[1], rhsE[2]]:
Ls := Matrix(8, 8, (i, j) -> normal(coeff(expand(rhsX[i]), Xv[j], 1))):
printf("A5  limit system X' = Ls X built: exact %a, dP' = dP1 %a, dQ' = dQ1 %a, free of g1 %a\n",
       evalb({seq(normal(add(Ls[i, j]*Xv[j], j = 1..8) - rhsX[i]), i = 1..8)} = {0}),
       evalb(normal(rhsX[3] - dP1) = 0), evalb(normal(rhsX[4] - dQ1) = 0), not has(Ls, g1));
for k in [1, 4] do                       # the eliminated dh, da2 must evolve consistently
  ex := eval(Ysym[k], cs);
  printf("A5  consistency of eliminated %a: %a\n", Ysym[k],
         evalb(normal(add(diff(ex, Xv[j])*rhsX[j], j = 1..8) + diff(ex, r) - rhsYl[k]) = 0));
end do:
printf("A6  ds and dP enter only as u = ds - dP (columns 1 and 3 opposite outside row dP' = dP1): %a\n",
       evalb({seq(normal(Ls[i, 1] + Ls[i, 3]), i = [1, 2, 5, 6, 7, 8])} = {0}));
printf("A6  denominators of the limit system: %a  (%.0f s)\n",
       {seq(seq(op(map(q -> `if`(type(q, `^`), op(1, q), q), [op(factor(denom(Ls[i, j])))])), j = 1..8), i = 1..8)}
       minus {-2, 1, 2, 3, 4, g3}, time() - st);

# ===============================================================================================================
# Part B: singular points and asymptotic solutions
printf("B1  horizon: simple pole %a, exponents %a, Jordan blocks %a\n",
       Equal(map(x -> normal(limit((r - 1)^2*x, r = 1)), Ls), ZeroMatrix(8)),
       [Eigenvalues(map(x -> normal(limit((r - 1)*x, r = 1)), Ls))],
       convert(JordanForm(map(x -> normal(limit((r - 1)*x, r = 1)), Ls)), listlist));
pp := [2, 0, 2, 1, 1, 0, 1, 0]:
Lz := Matrix(8, 8, (i, j) -> normal(r^(pp[j] - pp[i])*Ls[i, j] - `if`(i = j, pp[i]/r, 0))):
Ainf := map(x -> normal(limit(r*x, r = infinity)), Lz):
printf("B2  infinity with X_j = r^p_j Z_j, p = %a: Lz = Ainf/r + O(1/r^2) %a, Z ~ r^nu with nu = %a\n", pp,
       not has(Ainf, infinity) and not has(map(x -> limit(x, r = infinity), map(normal, r*(r*Lz - Ainf))), infinity),
       [Eigenvalues(Ainf)]);
EV := table():
for nu in [1, -1, -2, -3, -4, -6] do
  EV[nu] := map(v -> map(factor, convert(v, list)), NullSpace(map(normal, Ainf - nu*IdentityMatrix(8))));
  printf("B3  nu = %2d: leading vectors of Z (X = %a): %a\n", nu, Xv, EV[nu]);
end do:

# ===============================================================================================================
# Part C: exact solutions
h0 := 1 - 1/r:
isSol := proc(Xs, G) local R; R := [seq(diff(Xs[i], r) - add(eval(Ls[i, j], g3 = G)*Xs[j], j = 1..8), i = 1..8)];
  evalb({seq(normal(R[i]), i = 1..8)} = {0}) end proc:
XdM := [0, -1/r^2, -1/r, 1/r, 1/r^2, -1/r^2, 0, 0]:
Xtr := [1, 0, 1, 0, 0, 0, 0, 0]:
dhof := Xs -> normal(eval(eval(dh, cs), {seq(Xv[j] = Xs[j], j = 1..6)})):
printf("C1  for all g3: mass perturbation dM (dh = %a) solves: %a;  Xtr = (1,0,1,0,0,0,0,0) (dh = %a) solves: %a\n",
       dhof(XdM), isSol(XdM, g3), dhof(Xtr), isSol(Xtr, g3));
# rescaling v -> (1+c) v: e^0_v, e^1_v and omega_v scale by (1+c); the boost chi that restores the gauge
# dE00 = dE10, dE01 = dE11 is chi = c; a constant boost changes P, Q by dP = -chi Q, dQ = -chi P (cf. eq. g3twomode)
BG := eval(BGF, {M = 1/2, lam = 0}):
dEt := [BG[1] + BG[3], BG[4], BG[3] + BG[1], BG[2]]:       # c (E00, 0, E10, 0) + chi (E10, E11, E00, E01), c = chi = 1
Xtime := [-dEt[2], BG[6], -BG[9], -BG[8]]:                    # ds = -dE01, da1 = c a1, dP = -chi Q, dQ = -chi P
Xtime := [op(Xtime), diff(Xtime[3], r), diff(Xtime[4], r), 0, 0]:
printf("C1  time rescaling with its compensating boost: gauge kept %a, = Xtr + dM/2: %a, dh = 2h from the vierbein %a / from W^T Y = 0 %a\n",
       evalb(normal(dEt[1] - dEt[3]) = 0 and normal(dEt[2] - dEt[4]) = 0),
       evalb(map(normal, Xtime - Xtr - XdM/2) = [0$8]), evalb(normal(2*dEt[1] - 2*h0) = 0), evalb(normal(dhof(Xtime) - 2*h0) = 0));
F := [seq(x||i(r), i = 1..8)]:
ratsol := proc(G) local sys;
  sys := [seq(diff(F[i], r) - add(eval(Ls[i, j], g3 = G)*F[j], j = 1..8), i = 1..8)];
  LinearFunctionalSystems[RationalSolution](sys, F) end proc:
for G in [7/2, 3, 5/7] do
  rs := ratsol(G);
  printf("C2  g3 = %a: rational solutions have %d free constants (dM and time rescaling only)\n", G, nops(indets(rs, name) minus {r}));
end do:
for n from 0 to 4 do
  G := 4/((n + 2)^2 - 2); rs := ratsol(G); cn := indets(rs, name) minus {r};
  # the direction outside span(dM, Xtr); then the Xtr part (ds) and the dM part (1/r^2 term of da1) removed
  for c in cn do
    Xt := map(normal, eval(rs, {seq(`if`(cc = c, cc = 1, cc = 0), cc = cn)}));
    if Rank(Matrix([XdM, Xtr, Xt])) = 3 then Xn := Xt end if;
  end do;
  Xn := map(normal, Xn - Xn[1]*Xtr);
  Xn := map(normal, Xn + coeff(expand(Xn[2]*r^2), r, 0)*XdM);
  printf("C3  n = %d, g3 = %a: %d free constants; extra solution solves %a, denominators %a (analytic at r = 1), decays %a\n",
         n, G, nops(cn), isSol(Xn, G), {op(map(q -> factor(denom(q)), Xn))}, evalb(map(q -> limit(q, r = infinity), Xn) = [0$8]));
  printf("    (ds, da1, da2, dP, dQ, dh, e1, e2) = %a\n",
         map(factor, [Xn[1], Xn[2], -(Xn[5] + Xn[6]), Xn[3], Xn[4], dhof(Xn), Xn[7], Xn[8]]));
end do:
for m in [1, 2, 3, 4, 6, 7, 8, 9, 10, 11] do
  G := 4/(m + 2); rs := ratsol(G);
  printf("C4  g3 = 4/(m+2) = %a (m = %d, not of the form n(n+4)): free constants %d\n", G, m, nops(indets(rs, name) minus {r}));
end do:

# ===============================================================================================================
fd := fopen("smallhole_static_matrices.txt", WRITE):
fprintf(fd, "# static limit system X' = Ls X, X = %s; dh, da2 = %s; infinity: X_j = r^p_j Z_j, p = %a\n",
        convert(Xv, string), convert(cs, string), pp):
for i to 8 do for j to 8 do fprintf(fd, "L %d %d %s\n", i, j, convert(Ls[i, j], string)) end do end do:
for nu in [-3, -4, -6] do for v in EV[nu] do fprintf(fd, "E %d %s\n", nu, convert(v, string)) end do end do:
fclose(fd):
printf("written smallhole_static_matrices.txt  (%.0f s)\n", time() - st);
quit;
