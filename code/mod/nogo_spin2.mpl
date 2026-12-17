# === CCGG semiclassical vacua, draft V12 ===
# code/mod/nogo_spin2.mpl
# No-go for flat spacetime: with -g1/4 R.R as the only curvature-squared term, every quadratic torsion term leaves a
# ghost or a tachyon in the spin-2 sector, for every g1 <> 0, including all exceptional coupling surfaces
# Paper:  Sec. 7.2 (paragraph "Ghosts for every torsion term", Proposition nogo), App. B (proof, map to the couplings of
#         Lin, Hobson & Lasenby 2019)
# Task:   V12-R-M4 (referee report on V11, major comment 4: short proof, exceptional surfaces, conserved source on the
#         line g_t = 2 Mp^2, domain g1 <> 0, map to the standard parity-even PGT couplings)
# Method: Quadratic Lagrangian of L = det(e)[-g1/4 R.R - Mp^2/2 R + c1 S.S + c2 S.S' + c3 v.v] around flat spacetime and
#         its plane-wave matrix O(k) (40 x 40, Hermitian), built exactly as in spin_projection.mpl. The proof uses only
#         the spin-2 sector:
#         (A) The rest-frame blocks 2+ (2b) and 2- (2a) and the light-cone helicity-2 block depend on the torsion
#             couplings only through g_t = 2 c1 + c2 (checked by substituting c2 = g_t - 2 c1).
#         (B) The ten gauge vectors (translations, local Lorentz rotations) have no component in these blocks (spin and
#             helicity at most 1), and for g1 <> 0 the blocks are nondegenerate for generic k, so no accidental gauge
#             symmetry has a component there either. Every source in these blocks is conserved: their poles and residues
#             are physical on every coupling surface.
#         (C) Kinetic coefficients (w^2 terms) of the spin-2 components: g_t (metric), -4 g1 (boost part of the
#             connection), +4 g1 (rotation part). Torsion contains no derivative of the connection, so no torsion term
#             changes the last two.
#         (D) Masses and residues in closed form; residues normalised so that a healthy scalar has +1; helicity-2
#             residues at the massive poles for general on-shell momentum (sign independent of the frame).
#         (E) The line g_t = 2 Mp^2: the helicity-2 block for general light-like momentum, its Laurent expansion at
#             k^2 = 0, the inertia of the residue matrix and an explicit (automatically conserved) source with a
#             negative residue.
#         (F) Map to the parity-even PGT couplings (lambda, r1..r6, t1..t3) of Lin, Hobson & Lasenby, PRD 99, 064001
#             (2019), eq. (49), signature (+,-,-,-), torsion T = -2 S: their root-theory masses and no-ghost
#             conditions (their eqs. 58, 59) evaluated on the map, and their critical surfaces in our couplings.
# Run:    cd code/mod && maple -q nogo_spin2.mpl > nogo_spin2.out
interface(quiet = true, rtablesize = 50): with(LinearAlgebra):
st := time():
cnj := X -> map(x -> evalc(conjugate(x)), X):
ETA := [1, -1, -1, -1]:
pairs := [[1, 2], [1, 3], [1, 4], [2, 3], [2, 4], [3, 4]]:
qf := (i, m) -> 4*(i - 1) + m:
qa := proc(i, j, m) local p; p := ListTools:-Search([i, j], pairs); 16 + 4*(p - 1) + m end proc:
Af := proc(i, j, m) if i < j then X0[qa(i, j, m)] elif i > j then -X0[qa(j, i, m)] else 0 end if end proc:
dAf := proc(i, j, m, n) if i < j then X1[qa(i, j, m), n] elif i > j then -X1[qa(j, i, m), n] else 0 end if end proc:
# ---------------------------------------------------------------- quadratic Lagrangian and O(k) (as spin_projection.mpl)
S1 := Array(1..4, 1..4, 1..4, (i, m, n) -> (X1[qf(i, m), n] - X1[qf(i, n), m] + ETA[i]*(Af(i, m, n) - Af(i, n, m)))/2):
R1 := Array(1..4, 1..4, 1..4, 1..4, (i, j, m, n) -> ETA[i]*(dAf(i, j, n, m) - dAf(i, j, m, n))):
R2 := Array(1..4, 1..4, 1..4, 1..4, (i, j, m, n) -> add(ETA[i]*Af(i, kk, m)*ETA[kk]*Af(kk, j, n)
                                                    - ETA[i]*Af(i, kk, n)*ETA[kk]*Af(kk, j, m), kk = 1..4)):
RR := add(add(add(add(ETA[i]*ETA[j]*ETA[kk]*ETA[l]*R1[i, j, kk, l]^2, l = 1..4), kk = 1..4), j = 1..4), i = 1..4):
SS := add(add(add(ETA[i]*ETA[kk]*ETA[l]*S1[i, kk, l]^2, l = 1..4), kk = 1..4), i = 1..4):
SX := add(add(add(ETA[kk]*S1[i, kk, l]*S1[l, kk, i], l = 1..4), kk = 1..4), i = 1..4):
VV := add(ETA[kk]*add(S1[i, kk, i], i = 1..4)^2, kk = 1..4):
Fm := Matrix(4, 4, (i, m) -> X0[qf(i, m)]):
eiM := IdentityMatrix(4) - ep*Fm + ep^2*Fm . Fm:
dete := 1 + ep*Trace(Fm) + ep^2*(Trace(Fm)^2 - Trace(Fm . Fm))/2:
Rs := add(add(ETA[j]*add(add((ep*R1[i, j, m, n] + ep^2*R2[i, j, m, n])*eiM[m, i]*eiM[n, j], m = 1..4), n = 1..4), j = 1..4), i = 1..4):
EH2 := coeff(expand(dete*Rs), ep, 2):
L2 := expand(-g1/4*RR - Mp^2/2*EH2 + c1*SS + c2*SX + c3*VV):
Xall := [seq(X0[q], q = 1..40), seq(seq(X1[q, n], n = 1..4), q = 1..40)]:
Hs := GenerateMatrix([seq(diff(L2, x), x in Xall)], Xall)[1]:
Omat := proc(kl) local T, Tc, q, n;
  T := Matrix(200, 40): Tc := Matrix(200, 40);
  for q to 40 do T[q, q] := 1; Tc[q, q] := 1;
    for n to 4 do T[40 + 4*(q - 1) + n, q] := -I*kl[n]; Tc[40 + 4*(q - 1) + n, q] := I*kl[n] end do end do;
  map(expand, Transpose(Tc) . Hs . T);
end proc:
Ok := Omat([k1, k2, k3, k4]):
kl4 := [k1, k2, k3, k4]:
gvec := proc(typ, a, b) local v, m;            # gauge vectors (Lorentz rotations with delta A = -d lam, see spin_projection)
  v := Vector(40);
  if typ = "xi" then for m to 4 do v[qf(a, m)] := -I*kl4[m] end do;
  else v[qf(a, b)] := ETA[a]; v[qf(b, a)] := -ETA[b]; for m to 4 do v[qa(a, b, m)] := I*kl4[m] end do end if;
  v;
end proc:
GV := [seq(gvec("xi", a, 0), a = 1..4), seq(gvec("lam", pr[1], pr[2]), pr in pairs)]:
printf("gauge vectors null for all k: %a\n", andmap(v -> Equal(map(expand, Ok . v), ZeroVector(40)), GV));
gtsub := c2 = gt - 2*c1:                        # g_t = 2 c1 + c2
indep := X -> Equal(map(x -> simplify(diff(subs(gtsub, x), c1)), X), ZeroMatrix(RowDimension(X), ColumnDimension(X)))
                and Equal(map(x -> simplify(diff(subs(gtsub, x), c3)), X), ZeroMatrix(RowDimension(X), ColumnDimension(X))):
# ---------------------------------------------------------------- rest frame, spin-2 blocks
vec := proc(ex) local v, q; v := Vector(40); for q to 40 do v[q] := coeff(ex, X0[q]) end do; v end proc:
Ff := (i, m) -> X0[qf(i, m)]:
V2p := Matrix([vec(Ff(2, 3) + Ff(3, 2)), vec(Af(1, 2, 3) + Af(1, 3, 2))]):   # 2+: metric h_xy, boost part w_0(xy)
V2m := Matrix([vec(Af(3, 4, 3) + Af(4, 2, 2))]):                               # 2-: rotation part
O0 := subs(k1 = w, k2 = 0, k3 = 0, k4 = 0, Ok):
a2p := map(expand, Transpose(V2p) . O0 . V2p): a2m := map(expand, Transpose(V2m) . O0 . V2m):
printf("\n=== (A) spin-2 blocks depend only on g1, g_t ===\n");
printf("  a(2+) = %a\n  a(2-) = %a\n", convert(map(factor, subs(gtsub, a2p)), listlist), convert(map(factor, subs(gtsub, a2m)), listlist));
printf("  independent of c1, c3 at fixed g_t: 2+ %a, 2- %a\n", indep(a2p), indep(a2m));
printf("\n=== (C) kinetic coefficients (w^2 terms) ===\n");
printf("  2+: metric %a, boost part of the connection %a;  2-: rotation part %a\n",
       factor(coeff(subs(gtsub, a2p[1, 1]), w, 2)), factor(coeff(a2p[2, 2], w, 2)), factor(coeff(a2m[1, 1], w, 2)));
printf("  derivatives of the connection in the torsion terms: %a (must be 0)\n",
       nops(select(has, indets(expand(c1*SS + c2*SX + c3*VV)), {seq(seq(X1[q, n], n = 1..4), q = 17..40)})));
# ---------------------------------------------------------------- light cone, helicity-2 block, general k
printf("\n=== helicity-2 block for general k = (k0, 0, 0, kz) ===\n");
Okz := subs(k4 = -kz, k1 = k0, k2 = 0, k3 = 0, Ok):
ev := [Vector([1, 0, 0, 0]), Vector([0, 0, 0, 1]), Vector([0, 1, I, 0])/sqrt(2), Vector([0, 1, -I, 0])/sqrt(2)]:
hel := [0, 0, 1, -1]:
hb2 := []:
for al to 4 do for be to 4 do
  v := Vector(40); for i to 4 do for m to 4 do v[qf(i, m)] := ev[al][i]*ev[be][m] end do end do;
  if hel[al] + hel[be] = 2 then hb2 := [op(hb2), v] end if;
end do end do:
for al to 4 do for be from al + 1 to 4 do for ga to 4 do
  v := Vector(40);
  for pr in pairs do for m to 4 do
    v[qa(pr[1], pr[2], m)] := (ev[al][pr[1]]*ev[be][pr[2]] - ev[be][pr[1]]*ev[al][pr[2]])*ev[ga][m];
  end do end do;
  if hel[al] + hel[be] + hel[ga] = 2 then hb2 := [op(hb2), v] end if;
end do end do end do:
U2 := Matrix(hb2):
printf("  helicity +2 subspace: %d components (vierbein e_+ e_+, connection (e_+ ^ e_t) e_+, (e_+ ^ e_z) e_+)\n", nops(hb2));
O2 := map(x -> expand(evalc(x)), Transpose(cnj(U2)) . Okz . U2):
printf("  O_2 Hermitian: %a; independent of c1, c3 at fixed g_t: %a\n",
       Equal(map(expand, O2 - Transpose(cnj(O2))), ZeroMatrix(3)), indep(O2));
O2g := map(x -> factor(subs(gtsub, x)), O2):
printf("  O_2 = %a\n", convert(O2g, listlist));
dO2 := factor(Determinant(O2g)):
dO2K := factor(simplify(subs(k0 = sqrt(K2 + kz^2), dO2)) assuming K2 > 0, kz > 0):
printf("  det O_2 = %a   (K2 = k^2)\n", dO2K);
# ---------------------------------------------------------------- (B) gauge vectors and spin-2 sources
printf("\n=== (B) gauge vectors have no spin-2 component ===\n");
GVz := map(v -> map(x -> subs(k4 = -kz, k1 = k0, k2 = 0, k3 = 0, x), v), GV):
pr2 := add(add(abs(expand(evalc((Transpose(cnj(U2)) . v)[i]))), i = 1..3), v in GVz):
pr2r := add(add(abs(expand((Transpose(V2p) . map(x -> subs(k1 = w, k2 = 0, k3 = 0, k4 = 0, x), v))[i])), i = 1..2)
            + abs(expand((Transpose(V2m) . map(x -> subs(k1 = w, k2 = 0, k3 = 0, k4 = 0, x), v))[1])), v in GV):
printf("  sum of |projections| onto helicity 2: %a, onto the rest-frame 2+ and 2- blocks: %a\n", simplify(pr2), simplify(pr2r));
printf("  an accidental gauge symmetry with a helicity-2 component needs det O_2 = 0 for all k. In det O_2 above the\n");
printf("  factor (4 g1 K2 + 2 Mp^2 - g_t) has the K2-coefficient 4 g1 <> 0, and (2 g1 g_t K2 + Mp^2 (2 Mp^2 - g_t)) vanishes\n");
printf("  identically only if g_t = 0 and g_t = 2 Mp^2 at once: det O_2 is not identically zero for any g1 <> 0.\n");
printf("  det O_2 at g_t = 0: %a;  on the line g_t = 2 Mp^2: %a\n", factor(subs(gt = 0, dO2)), factor(subs(gt = 2*Mp^2, dO2)));
# ---------------------------------------------------------------- (D) masses and residues
printf("\n=== (D) masses and residues (healthy scalar: residue +1) ===\n");
d2m := factor(Determinant(subs(gtsub, a2m))): d2p := factor(Determinant(subs(gtsub, a2p))):
m2a := solve(subs(w = sqrt(s), d2m), s): m2b := remove(x -> x = 0, [solve(subs(w = sqrt(s), d2p), s)])[1]:
printf("  det a(2-) = %a,  m_2a^2 = %a\n  det a(2+) = %a,  m_2b^2 = %a\n", d2m, factor(m2a), d2p, factor(m2b));
printf("  m_2b^2 - 2 Mp^2 m_2a^2/g_t = %a\n", simplify(m2b - 2*Mp^2*m2a/gt));
resA := simplify(1/diff(subs(w = sqrt(s), d2m), s)):
adjp := Adjoint(subs(gtsub, a2p)):
resB := factor(simplify(subs(w = sqrt(m2b), Trace(adjp))/subs(s = m2b, diff(subs(w = sqrt(s), d2p), s)), symbolic)):
printf("  residue 2a = %a\n  residue 2b = %a\n  residue 2b + (Mp^4 + 4 g1^2 m_2b^2)/(4 g1 Mp^4) = %a\n", resA, resB,
       simplify(resB + (Mp^4 + 4*g1^2*m2b)/(4*g1*Mp^4)));
printf("  rank of the 2b residue matrix: %a\n", Rank(map(x -> simplify(subs(w = sqrt(m2b), x), symbolic), adjp)));
# helicity-2 residues at the massive poles, general on-shell momentum k0 = E + p, kz = E - p, k^2 = 4 E p
O2E := map(x -> expand(subs(k0 = E + p, kz = E - p, x)), O2g):
dE := factor(Determinant(O2E)):
printf("  det O_2(k0 = E + p, kz = E - p) = %a\n", dE);
adjE := Adjoint(O2E):
for nm in [["2a", m2a], ["2b", m2b]] do
  p0 := nm[2]/(4*E);
  trR := factor(simplify(subs(p = p0, Trace(adjE))/subs(p = p0, diff(dE, p))*4*E));   # residue in k^2: d(k^2)/dp = 4E
  printf("  helicity-2 residue at the %s pole (trace, general E): %a\n", nm[1], trR);
  printf("     rank of the residue matrix: %a\n", Rank(map(x -> simplify(subs(p = p0, x)), adjE)));
end do:
W2 := map(x -> convert(series(normal(x), p = 0, 2), polynom), MatrixInverse(O2E)):
R0 := map(x -> factor(coeff(expand(x*p), p, 0)*4*E), W2):                                # residue in k^2 at k^2 = 0
printf("  massless pole off the line: residue matrix rank %a, characteristic polynomial %a\n", Rank(R0),
       factor(CharacteristicPolynomial(R0, z)));
# ---------------------------------------------------------------- (E) the line g_t = 2 Mp^2
printf("\n=== (E) the line g_t = 2 Mp^2, general light-like momentum ===\n");
OL := map(x -> factor(subs(gt = 2*Mp^2, x)), O2g):
printf("  O_2 on the line = %a\n", convert(OL, listlist));
KK := k0^2 - kz^2:
NL := map(x -> factor(normal(x/KK)), OL):
printf("  O_2 = k^2 N with N polynomial in k: %a;  N = %a\n", andmap(x -> type(x, polynom), convert(NL, list)), convert(NL, listlist));
NLc := map(x -> factor(subs(k0 = kz, x)), NL):            # k on the light cone, k0 = kz > 0
printf("  det N on the light cone (k0 = kz) = %a\n", factor(Determinant(NLc)));
RL := map(factor, MatrixInverse(NLc)):                    # W = J^+ R J / k^2 + regular
printf("  residue matrix R = N^-1 at k^2 = 0: %a\n  characteristic polynomial of R: %a\n", convert(RL, listlist),
       factor(CharacteristicPolynomial(RL, z)));
printf("  det R = %a, trace R = %a\n", factor(Determinant(RL)), factor(Trace(RL)));
# inertia for all kz > 0 and g1 <> 0: product and sum of the 2 x 2 principal minors decide the signs
printf("  2 x 2 principal minors: %a\n", map(c -> factor(Determinant(RL[c, c])), [[1, 2], [1, 3], [2, 3]]));
# an explicit source: the eigenvector of R with a negative eigenvalue at kz = 1
for gv in [1, -1] do
  Rn := map(x -> simplify(subs(kz = 1, g1 = gv*g1a, Mp = 1, x)), RL);
  evs := Eigenvectors(Rn);
  for i to 3 do
    if is(evs[1][i] < 0) assuming g1a > 0 then
      J := Column(evs[2], i);
      Wn := simplify(Transpose(cnj(J)) . Rn . J) assuming g1a > 0;
      printf("  g1 %s 0: negative eigenvalue %a of R, source J = %a (helicity 2, conserved since no gauge vector has\n     helicity 2), J^+ R J = %a < 0: W(k) = %a/k^2 near k^2 = 0, a massless ghost\n",
             `if`(gv = 1, ">", "<"), simplify(evs[1][i]), convert(J, list), Wn, Wn);
    end if;
  end do;
end do:
# ---------------------------------------------------------------- the case analysis
printf("\n=== case analysis (g1 <> 0, all c1, c2, c3) ===\n");
printf("  residue 2a = 1/(4 g1); residue 2b = -(Mp^4 + 4 g1^2 m_2b^2)/(4 g1 Mp^4), sign -sign(g1) wherever m_2b^2 > 0;\n");
printf("  m_2a^2 = (g_t - 2 Mp^2)/(4 g1), m_2b^2 = 2 Mp^2 m_2a^2/g_t.\n");
printf("  g1 > 0, g_t < 2 Mp^2: 2a tachyon.   g1 > 0, g_t > 2 Mp^2: m_2a^2, m_2b^2 > 0, 2b ghost.\n");
printf("  g1 < 0, g_t < 2 Mp^2: 2a ghost.     g1 < 0, g_t > 2 Mp^2: 2a tachyon.\n");
printf("  g_t = 2 Mp^2: massless helicity-2 ghost (above). g_t = 0 is covered by 2a (no 2b pole there).\n");
for pt in [[1, 1], [1, 3], [-1, 1], [-1, 3], [1, 0], [-1, 0], [1, -1], [-1, -1]] do
  vals := {g1 = pt[1], gt = pt[2], Mp = 1};
  ma := eval(m2a, vals);
  mb := `if`(pt[2] = 0, "none", eval(m2b, vals));
  printf("   g1 = %2d, g_t = %2d: m_2a^2 = %6.3f residue %6.3f; m_2b^2 = %a residue %a\n", pt[1], pt[2], ma, eval(resA, vals),
         `if`(mb = "none", mb, evalf[4](mb)), `if`(mb = "none", "-", evalf[4](eval(resB, vals))));
end do:
# ---------------------------------------------------------------- (F) map to Lin, Hobson & Lasenby (2019)
printf("\n=== (F) map to the parity-even PGT couplings of Lin, Hobson & Lasenby (2019), eq. (49) ===\n");
# their curvature terms: (r4+r5) Ric.Ric + (r4-r5) Ric.Ric' + (r1/3+r2/6) R_ABCD R^ABCD + (2r1/3-2r2/3) R_ABCD R^ACBD
#   + (r1/3+r2/6-r3) R_ABCD R^CDAB; ours: -g1/4 R_ABCD R^ABCD
rsol := solve({r4 + r5 = 0, r4 - r5 = 0, r1/3 + r2/6 = -g1/4, 2*r1/3 - 2*r2/3 = 0, r1/3 + r2/6 - r3 = 0}, {r1, r2, r3, r4, r5}):
# torsion: T = -2 S, so T.T = 4 S.S, T_ABC T^BCA = -4 S_Abc S^cbA, T^B_AB T_C^AC = 4 v.v; Einstein-Cartan term -lam R
tsol := solve({lam/4 + t1/3 + t2/12 = c1/4, -lam/2 - t1/3 + t2/6 = -c2/4, -lam - t1/3 + 2*t3/3 = c3/4}, {t1, t2, t3}):
mp := {lam = Mp^2/2, op(rsol), op(eval(tsol, lam = Mp^2/2))}:
GT := 2*c1 + c2: GS := 2*c1 - c2: GA := 2*(c1 - c2): GVv := GT + 3*c3:
printf("  r1..r5 = %a\n", map(x -> x, eval([r1, r2, r3, r4, r5], rsol)));
printf("  lambda = Mp^2/2; t1 - (g_t - 2Mp^2)/4 = %a, t2 - (g_a + Mp^2)/2 = %a, t3 - (g_v + 4Mp^2)/8 = %a\n",
       simplify(eval(t1, mp) - (GT - 2*Mp^2)/4), simplify(eval(t2, mp) - (GA + Mp^2)/2), simplify(eval(t3, mp) - (GVv + 4*Mp^2)/8));
# their root-theory masses (eq. 58) and no-ghost expressions (eq. 59)
LHLm := [["0-", -t2/r2], ["0+", t3*lam/(2*(r1 - r3 + 2*r4)*(t3 - lam))], ["1-", -3*t1*t3/(2*(r1 + r4 + r5)*(t1 + t3))],
         ["1+", -3*t1*t2/(2*(2*r3 + r5)*(t1 + t2))], ["2-", -t1/(2*r1)], ["2+", -t1*lam/(2*(2*r1 - 2*r3 + r4)*(t1 + lam))]]:
ours := table(["0-" = (Mp^2 + GA)/g1, "0+" = -Mp^2*(GVv + 4*Mp^2)/(g1*GVv), "1+" = (GT - 2*Mp^2)*(GA + Mp^2)/(2*g1*GS),
               "1-" = (GT - 2*Mp^2)*(GVv + 4*Mp^2)/(4*g1*(GT + c3)), "2-" = (GT - 2*Mp^2)/(4*g1),
               "2+" = Mp^2*(GT - 2*Mp^2)/(2*g1*GT)]):
for mm in LHLm do
  printf("  %s: their m^2 - eq. (spectrummod) = %a\n", mm[1], simplify(eval(mm[2], mp) - ours[mm[1]]));
end do:
LHLg := [["0-", -1/r2], ["0+", (-r1*t3 + r3*t3 - 2*r4*t3 - t3*lam + lam^2)/(2*(r1 - r3 + 2*r4)*lam*(-t3 + lam))],
         ["1-", -3*(t1^2 + 2*t3^2)/(2*(r1 + r4 + r5)*(t1 + t3)^2)], ["1+", 3*(t1^2 + 2*t2^2)/(2*(2*r3 + r5)*(t1 + t2)^2)],
         ["2-", -1/r1], ["2+", (-2*r1*t1 + 2*r3*t1 - r4*t1 + t1*lam + lam^2)/((2*r1 - 2*r3 + r4)*lam*(t1 + lam))]]:
printf("  their no-ghost expressions (> 0 healthy) on the map:\n");
for mm in LHLg do printf("     %s: %a\n", mm[1], factor(eval(mm[2], mp))) end do;
# sign comparison at random couplings: their no-ghost expression and our residue (spin_projection.mpl, section 5)
ourres := table(["0-" = 1/(6*g1), "2-" = 1/(4*g1),
  "1-" = ((GT + c3)^2 + (2*c3 + 4*Mp^2)^2)/(4*g1*(GT + c3)^2),
  "1+" = -(2*Mp^4 + 4*Mp^2*c1 - 6*Mp^2*c2 + 4*c1^2 - 8*c1*c2 + 5*c2^2)/(2*g1*GS^2),
  "2+" = -(Mp^2 + 4*g1^2*ours["2+"]/Mp^2)/(4*g1*Mp^2), "0+" = -(g1*ours["0+"]/Mp^4 + 1/g1)/6]):
rnd := rand(-40..40): nok := 0: ntest := 0: nmass := 0:
for it to 400 do
  vals := {g1 = rnd()/10 + 1/97, c1 = rnd()/10 + 1/89, c2 = rnd()/10 + 1/83, c3 = rnd()/10 + 1/79, Mp = 1};
  for mm in LHLg do
    m2v := eval(ours[mm[1]], vals); ntest := ntest + 1;
    if m2v > 0 then nmass := nmass + 1;
      if signum(eval(eval(mm[2], mp), vals)) = signum(eval(ourres[mm[1]], vals)) then nok := nok + 1 end if;
    end if;
  end do;
end do:
printf("  random couplings: %d (pole, coupling) pairs, %d with m^2 > 0, signs of their no-ghost expression and our residue\n     agree in %d of them\n", ntest, nmass, nok);
printf("  their critical conditions on the map (where their root-theory analysis does not apply):\n");
for cc in [["t1 = 0", t1], ["t2 = 0", t2], ["t3 = 0", t3], ["t1 + t2 = 0", t1 + t2], ["t1 + t3 = 0", t1 + t3],
           ["t1 + lambda = 0", t1 + lam], ["t3 - lambda = 0", t3 - lam]] do
  printf("     %s  <=>  %a = 0\n", cc[1], factor(eval(cc[2], mp)));
end do:
printf("  r-conditions (2r1-2r3+r4, r1-r3+2r4, r1+r4+r5, 2r3+r5, r1, r2): %a, all nonzero for g1 <> 0\n",
       eval([2*r1 - 2*r3 + r4, r1 - r3 + 2*r4, r1 + r4 + r5, 2*r3 + r5, r1, r2], rsol));
printf("\ntotal time %.0f s\n", time() - st);
quit;
