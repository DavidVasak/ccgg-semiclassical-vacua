# === CCGG semiclassical vacua, draft V12 ===
# code/mod/spin_projection.mpl
# Particle spectrum of flat spacetime from the saturated propagator: spin-parity blocks, masses, ghosts, massless sector
# Paper:  Sec. 4 (eq. spectrum, ghosts of flat spacetime), Sec. 7.2 (eq. spectrummod, ghosts of the modified theory)
# Task:   V11-T13 (notes/V11_tasks.md): cross-check of the rest-frame masses and of the energy signs with the
#         propagator method of Sezgin & van Nieuwenhuizen (1980) and Lin, Hobson & Lasenby (2019), and analysis of the
#         massless sector, which the rest-frame method does not reach
# Method: (1) Quadratic Lagrangian L2 of L = det(e)[-g1/4 R.R - Mp^2/2 R + c1 S.S + c2 S.S' + c3 v.v] (lambda = 0)
#         around e = 1, omega = 0, for all 40 components (f^i_mu: 16, A_{ij mu}, i < j: 24), contractions as in
#         flat_spectrum_general.mpl. Plane wave phi = u exp(-i k.x) + c.c.: the x-average of L2 is u^+ O(k) u with a
#         Hermitian 40 x 40 matrix O(k). The ten gauge vectors (translations xi^i, Lorentz rotations lambda_ij) are
#         verified to be exact null vectors of O(k) for all k.
#         (2) Saturated propagator W = J^+ O^-1 J for sources J that satisfy the source constraints J^+ n = 0 for every
#         gauge vector n. Gauge fixing: the r field components S on which the r gauge vectors have an invertible
#         r x r submatrix N_S are set to zero; the other components K keep M = O_KK. For conserved sources J_S follows
#         from J_K, and W = J_K^+ M^-1 J_K with J_K free, so the poles of W are the zeros of det M and the residue of W
#         at a pole has the signature of the residue of M^-1. S is chosen with det N_S nonzero at the poles (rest
#         frame: c w^k; light cone: nonzero at k^2 = 0). (A basis B of the constrained sources, M = B^+ O B, adds the
#         factor det(B^+B), e.g. 1 + w^2 in 1+; it vanishes where a gauge vector is null in the metric continued to
#         complex w and gave a spurious double root m^2 = -1.)
#         Normalisation: a healthy scalar, L2 = (1/2)(d phi)^2 - (1/2) m^2 phi^2, gives O = k^2 - m^2 and residue +1
#         in k^2; a negative residue is a ghost (negative norm), m^2 < 0 a tachyon.
#         (3) Massive sector in the rest frame k = (omega, 0, 0, 0): O splits into spin-parity blocks a(J^P),
#         J^P = 2+, 2-, 1+, 1-, 0+, 0- of sizes 2, 1, 3, 4, 3, 1 (one magnetic component of each multiplet: z component
#         of vectors, xy component of tensors). These are the coefficient matrices of the spin-projection method. Gauge
#         vectors in 1+ (1), 1- (2), 0+ (1). Masses m^2 = omega^2 at the zeros of det M(J^P), residue sign of M^-1.
#         (4) Massless sector: k = (k0, 0, 0, k3), helicity basis (e_t, e_z, e_+-), O splits into helicity blocks
#         h = 0, +-1, +-2 (sizes 14, 10, 3). Laurent expansion of M_h^-1 at k^2 = 0 with k0 = E + p, k3 = E - p
#         (k^2 = 4 E p), E = 1 (E only normalises the momentum; with E symbolic the 10 x 10 adjoint exhausted the
#         memory): pole order and the eigenvalues of the residue matrix (number = massless degrees of freedom,
#         sign = healthy or ghost). The other zeros of det M_h give the masses of helicity h, m^2 = 4Ep: a check of
#         (3). Zeros of det N_S (k0 = 0 or kz = 0, m^2 = -+4E^2) are removed, and E = 1 and 3/2 are combined so that a
#         genuine mass at such a point is not lost. Checks: Einstein-Cartan (g1 = 0, c = 0) and the teleparallel
#         equivalent of GR give exactly the graviton, two positive helicity +-2 residues and nothing else.
#         (5) Residue signs of the closed forms of (3) for all couplings, each residue written through its own mass
#         (printed before (4)).
# Run:    cd code/mod && maple -q spin_projection.mpl > spin_projection.out
#         with a memory cap: tools/run_job.sh -o spin_projection.out spinproj 4G code/mod maple -q spin_projection.mpl
interface(quiet = true, rtablesize = 50): with(LinearAlgebra):
st := time():
cnj := X -> map(x -> evalc(conjugate(x)), X):           # complex conjugation, all symbols real
clearden := proc(B) local C, i, j, d;  # multiply each column by the lcm of its denominators
  C := Matrix(B);
  for j to ColumnDimension(C) do d := lcm(seq(denom(normal(C[i, j])), i = 1..RowDimension(C)));
    for i to RowDimension(C) do C[i, j] := normal(C[i, j]*d) end do end do;
  C;
end proc:
# gauge fixing, Method (2): components S with det N_S <> 0 that passes the test ok are set to zero; returns the kept
# components K, the components S and det N_S
gfix := proc(nn, ns, ok) local N, r, S, d;
  r := nops(ns);
  if r = 0 then return [[seq(1..nn)], [], 1] end if;
  N := clearden(Matrix([op(ns)]));
  for S in combinat:-choose([seq(1..nn)], r) do
    d := factor(Determinant(N[S, 1..r]));
    if d <> 0 and ok(d) then return [remove(j -> member(j, S), [seq(1..nn)]), S, d] end if;
  end do;
  error "no admissible gauge fixing";
end proc:
monomial_in := (d, x) -> evalb(degree(expand(numer(d)), x) = ldegree(expand(numer(d)), x)
                               and degree(expand(denom(d)), x) = ldegree(expand(denom(d)), x)):
ETA := [1, -1, -1, -1]:
pairs := [[1, 2], [1, 3], [1, 4], [2, 3], [2, 4], [3, 4]]:
qf := (i, m) -> 4*(i - 1) + m:
qa := proc(i, j, m) local p; p := ListTools:-Search([i, j], pairs); 16 + 4*(p - 1) + m end proc:
# field values X0[q] and first derivatives X1[q, n] = d_n X0[q]
Af := proc(i, j, m) if i < j then X0[qa(i, j, m)] elif i > j then -X0[qa(j, i, m)] else 0 end if end proc:
dAf := proc(i, j, m, n) if i < j then X1[qa(i, j, m), n] elif i > j then -X1[qa(j, i, m), n] else 0 end if end proc:
# ---------------------------------------------------------------- (1) quadratic Lagrangian
# first-order torsion S^i_{mn} and curvature R^i_{jmn} (frame and coordinate indices coincide at zeroth order)
S1 := Array(1..4, 1..4, 1..4, (i, m, n) -> (X1[qf(i, m), n] - X1[qf(i, n), m] + ETA[i]*(Af(i, m, n) - Af(i, n, m)))/2):
R1 := Array(1..4, 1..4, 1..4, 1..4, (i, j, m, n) -> ETA[i]*(dAf(i, j, n, m) - dAf(i, j, m, n))):
R2 := Array(1..4, 1..4, 1..4, 1..4, (i, j, m, n) -> add(ETA[i]*Af(i, k, m)*ETA[k]*Af(k, j, n)
                                                    - ETA[i]*Af(i, k, n)*ETA[k]*Af(k, j, m), k = 1..4)):
RR := add(add(add(add(ETA[i]*ETA[j]*ETA[k]*ETA[l]*R1[i, j, k, l]^2, l = 1..4), k = 1..4), j = 1..4), i = 1..4):
SS := add(add(add(ETA[i]*ETA[k]*ETA[l]*S1[i, k, l]^2, l = 1..4), k = 1..4), i = 1..4):
SX := add(add(add(ETA[k]*S1[i, k, l]*S1[l, k, i], l = 1..4), k = 1..4), i = 1..4):
VV := add(ETA[k]*add(S1[i, k, i], i = 1..4)^2, k = 1..4):
# Einstein-Cartan term to second order: det(e) e_i^m e_j^n R^ij_mn with e = 1 + ep F
Fm := Matrix(4, 4, (i, m) -> X0[qf(i, m)]):
eiM := IdentityMatrix(4) - ep*Fm + ep^2*Fm . Fm:                         # eiM[m, i] = e_i^m
dete := 1 + ep*Trace(Fm) + ep^2*(Trace(Fm)^2 - Trace(Fm . Fm))/2:
Rs := add(add(ETA[j]*add(add((ep*R1[i, j, m, n] + ep^2*R2[i, j, m, n])*eiM[m, i]*eiM[n, j], m = 1..4), n = 1..4), j = 1..4), i = 1..4):
EH2 := coeff(expand(dete*Rs), ep, 2):
L2 := expand(-g1/4*RR - Mp^2/2*EH2 + c1*SS + c2*SX + c3*VV):
Xall := [seq(X0[q], q = 1..40), seq(seq(X1[q, n], n = 1..4), q = 1..40)]:
Hs := GenerateMatrix([seq(diff(L2, x), x in Xall)], Xall)[1]:           # L2 = (1/2) X^T Hs X
printf("quadratic Lagrangian: %d terms, Hessian %d x %d, symmetric: %a  (%.0f s)\n", nops(L2), RowDimension(Hs),
       ColumnDimension(Hs), Equal(Hs, Transpose(Hs)), time() - st);
# plane wave: X1[q, n] -> -I k_n u_q for the u part, +I k_n for its conjugate; O = Tc^T Hs T
Omat := proc(kl) local T, Tc, q, n;
  T := Matrix(200, 40): Tc := Matrix(200, 40);
  for q to 40 do T[q, q] := 1; Tc[q, q] := 1;
    for n to 4 do T[40 + 4*(q - 1) + n, q] := -I*kl[n]; Tc[40 + 4*(q - 1) + n, q] := I*kl[n] end do end do;
  map(expand, Transpose(Tc) . Hs . T);
end proc:
Ok := Omat([k1, k2, k3, k4]):                                           # k1..k4 = covariant components k_mu
printf("O(k) Hermitian: %a\n", Equal(map(expand, Ok - map(x -> subs(I = -I, x), Transpose(Ok))), ZeroMatrix(40)));
# gauge vectors: translation delta f^i_m = d_m xi^i; Lorentz delta f^i_m = eta_ii lam_im, delta A_ijm = sg d_m lam_ij
kl4 := [k1, k2, k3, k4]:
gvec := proc(typ, a, b, sg) local v, i, m, j, p;
  v := Vector(40);
  if typ = "xi" then for m to 4 do v[qf(a, m)] := -I*kl4[m] end do;
  else
    v[qf(a, b)] := ETA[a]; v[qf(b, a)] := -ETA[b];
    for m to 4 do v[qa(a, b, m)] := sg*(-I*kl4[m]) end do;
  end if;
  v;
end proc:
for sg in [1, -1] do
  ok := true;
  for a to 4 do ok := ok and Equal(map(expand, Ok . gvec("xi", a, 0, sg)), ZeroVector(40)) end do;
  okl := true;
  for pr in pairs do okl := okl and Equal(map(expand, Ok . gvec("lam", pr[1], pr[2], sg)), ZeroVector(40)) end do;
  printf("gauge vectors null for all k: translations %a, Lorentz rotations (delta A = %+d d lam) %a\n", ok, sg, okl);
  if okl then SGL := sg end if;
end do:
# ---------------------------------------------------------------- (3) rest frame: spin-parity blocks
vec := proc(ex) local v, q; v := Vector(40); for q to 40 do v[q] := coeff(ex, X0[q]) end do; v end proc:
Ff := (i, m) -> X0[qf(i, m)]:
JP := [["2+", [Ff(2, 3) + Ff(3, 2), Af(1, 2, 3) + Af(1, 3, 2)]],
       ["2-", [Af(3, 4, 3) + Af(4, 2, 2)]],
       ["1+", [Ff(2, 3) - Ff(3, 2), Af(1, 2, 3) - Af(1, 3, 2), Af(2, 3, 1)]],
       ["1-", [Ff(1, 4), Ff(4, 1), Af(1, 4, 1), Af(4, 2, 2) + Af(4, 3, 3)]],
       ["0+", [Ff(1, 1), Ff(2, 2) + Ff(3, 3) + Ff(4, 4), Af(1, 2, 2) + Af(1, 3, 3) + Af(1, 4, 4)]],
       ["0-", [Af(2, 3, 4) + Af(3, 4, 2) + Af(4, 2, 3)]]]:
O0 := subs(k1 = w, k2 = 0, k3 = 0, k4 = 0, Ok):
printf("\n=== massive sector, rest frame k = (w, 0, 0, 0), s = w^2 = k^2 ===\n");
blocks := table(): Mred := table():
for jp in JP do
  V := Matrix([seq(vec(x), x in jp[2])]);
  a := map(expand, Transpose(V) . O0 . V);
  # invariance of the block subspace: O V = V a (V^T V)^-1
  inv_ok := Equal(map(expand, O0 . V - V . (MatrixInverse(Transpose(V) . V) . a)), ZeroMatrix(40, ColumnDimension(V)));
  blocks[jp[1]] := a;
  ns := NullSpace(a);
  printf("\n%s: block %d x %d, subspace invariant %a, gauge null vectors %d\n", jp[1], RowDimension(a), ColumnDimension(a), inv_ok, nops(ns));
  printf("   a(%s) = %a\n", jp[1], convert(map(factor, a), listlist));
  gf := gfix(RowDimension(a), ns, d -> monomial_in(d, w));   # gauge fixing valid for all w <> 0
  M := map(x -> factor(expand(evalc(x))), a[gf[1], gf[1]]);
  Mred[jp[1]] := M;
  dM := factor(Determinant(M));
  printf("   gauge fixing: components %a set to zero (det N_S = %a)\n   det M(%s) = %a\n", gf[2], gf[3], jp[1], dM);
end do:
# masses and residue signs: closed forms
MASSES := table():
printf("\nmasses (zeros of det M in s = w^2 other than s = 0) and residue of M^-1 (rank 1: sign = sign of trace):\n");
for jp in JP do
  M := Mred[jp[1]]; dM := factor(Determinant(M));
  ds := factor(subs(w = sqrt(s), dM));
  rts := [op({solve(ds, s)})]; rts := remove(x -> x = 0, rts);
  for s0 in rts do
    dd := factor(simplify(subs(s = s0, diff(ds, s))));
    if dd = 0 then printf("  %s: m^2 = %a is a multiple root, residue not computed\n", jp[1], factor(s0)); next end if;
    adjM := Adjoint(M);
    tr := factor(simplify(subs(w = sqrt(s0), Trace(adjM)), symbolic));
    printf("  %s: m^2 = %a\n      residue trace = %a\n", jp[1], factor(s0), factor(simplify(tr/dd, symbolic)));
    MASSES[jp[1]] := [op(`if`(assigned(MASSES[jp[1]]), MASSES[jp[1]], [])), [s0, simplify(tr/dd, symbolic)]];
  end do;
  if nops(rts) = 0 then printf("  %s: no massive pole\n", jp[1]) end if;
end do:
printf("(%.0f s)\n", time() - st);
# numerical evaluation of masses and residues at the coupling points of the paper
PTS := [["Einstein-Cartan", [g1 = 0, c1 = 0, c2 = 0, c3 = 0]],
        ["TEGR (teleparallel equivalent, g1 = 0, Ups = 1/2)", [g1 = 0, c1 = 1/2, c2 = 1, c3 = -2]],
        ["CCGG g1 = 7/3, g3 = 5/7", [g1 = 7/3, c1 = 5/14, c2 = 0, c3 = 0]],
        ["CCGG g1 = 1, g3 = 3", [g1 = 1, c1 = 3/2, c2 = 0, c3 = 0]],
        ["modified example point g1 = 1, c = (3/2, 0, -2)", [g1 = 1, c1 = 3/2, c2 = 0, c3 = -2]],
        ["T3: CCGG + Ups T, g1 = 1, g3 = 3, Ups = 1/2", [g1 = 1, c1 = 2, c2 = 1, c3 = -2]],
        ["T57: CCGG + Ups T, g1 = 1, g3 = 5/7, Ups = 9/20", [g1 = 1, c1 = 5/14 + 9/20, c2 = 9/10, c3 = -9/5]]]:
printf("\nmasses and residue signs at the coupling points (Mp = 1; residue > 0 healthy, < 0 ghost):\n");
for pt in PTS[3..-1] do
  printf("  %s:\n", pt[1]);
  for jp in JP do
    if assigned(MASSES[jp[1]]) then
      for mr in MASSES[jp[1]] do
        m2 := eval(mr[1], [op(pt[2]), Mp = 1]);
        if m2 > 0 then res := evalf(eval(mr[2], [op(pt[2]), Mp = 1])) else res := "tachyon" end if;
        printf("     %s: m^2 = %a = %.5f, residue %a\n", jp[1], m2, evalf(m2), res);
      end do;
    end if;
  end do;
end do:
# ---------------------------------------------------------------- (5) residue signs for all couplings
# g_t = 2c1 + c2, g_s = 2c1 - c2, g_v = g_t + 3c3 as in eq. XYWZ of the paper; each residue written through its own mass
gt := 2*c1 + c2: gs := 2*c1 - c2: gv := gt + 3*c3:
MR := jp -> MASSES[jp][1]:                                   # [m^2, residue] of the single massive pole of block jp
Q1a := Matrix([[2, 2, -3], [2, 4, -4], [-3, -4, 5]]): X1a := Vector([Mp^2, c1, c2]):
printf("\nresidue signs for all couplings (g1 <> 0):\n");
printf("  2-: residue - 1/(4 g1) = %a;   0-: residue - 1/(6 g1) = %a\n", simplify(MR("2-")[2] - 1/(4*g1)), simplify(MR("0-")[2] - 1/(6*g1)));
printf("  1-: residue - [(g_t + c3)^2 + (2 c3 + 4 Mp^2)^2]/(4 g1 (g_t + c3)^2) = %a\n",
       simplify(MR("1-")[2] - ((gt + c3)^2 + (2*c3 + 4*Mp^2)^2)/(4*g1*(gt + c3)^2)));
printf("  1+: residue + X^T Q X/(2 g1 g_s^2), X = (Mp^2, c1, c2): %a; Q = %a, eigenvalues %a, null vector %a\n",
       simplify(MR("1+")[2] + (X1a^%T . Q1a . X1a)/(2*g1*gs^2)), convert(Q1a, listlist), evalf[5](convert(Eigenvalues(Q1a), list)),
       convert(op(NullSpace(Q1a)), list));
printf("  2+: residue + (Mp^2 + 4 g1^2 m^2/Mp^2)/(4 g1 Mp^2) = %a\n", simplify(MR("2+")[2] + (Mp^2 + 4*g1^2*MR("2+")[1]/Mp^2)/(4*g1*Mp^2)));
printf("  0+: residue + (g1 m^2/Mp^4 + 1/g1)/6 = %a\n", simplify(MR("0+")[2] + (g1*MR("0+")[1]/Mp^4 + 1/g1)/6));
printf("  spin 2: m^2(2+) - 2 Mp^2 m^2(2-)/g_t = %a\n", simplify(MR("2+")[1] - 2*Mp^2*MR("2-")[1]/gt));
printf("  => g1 > 0: 2-, 1-, 0- healthy; 1+ a ghost unless a tachyon (Q >= 0, residue 0 only on the ray c1 = Mp^2/2, c2 = Mp^2);\n");
printf("     2+ and 0+ ghosts whenever they are not tachyons. Spin 2 for every g1 <> 0 and g_t <> 2 Mp^2: g1 > 0: 2- tachyon\n");
printf("     (g_t < 2 Mp^2) or 2+ a ghost with m^2 > 0 (g_t > 2 Mp^2); g1 < 0: 2- a ghost or a tachyon.\n");
# ---------------------------------------------------------------- (4) massless sector, helicity blocks
printf("\n=== massless sector, k = (k0, 0, 0, k3), k0 = E + p, k3 = E - p, k^2 = 4 E p ===\n");
Okz := subs(k4 = -kz, k1 = k0, k2 = 0, k3 = 0, Ok):     # covariant k_mu = (k0, 0, 0, -kz) for k^mu = (k0, 0, 0, kz)
ev := [Vector([1, 0, 0, 0]), Vector([0, 0, 0, 1]), Vector([0, 1, I, 0])/sqrt(2), Vector([0, 1, -I, 0])/sqrt(2)]:
hel := [0, 0, 1, -1]:                                    # helicities of e_t, e_z, e_+, e_-
hbasis := table():
for h from -2 to 2 do hbasis[h] := [] end do:
for al to 4 do for be to 4 do                            # vierbein f^i_mu = e_al^i e_be_mu
  v := Vector(40); for i to 4 do for m to 4 do v[qf(i, m)] := ev[al][i]*ev[be][m] end do end do;
  hh := hel[al] + hel[be]; if abs(hh) <= 2 then hbasis[hh] := [op(hbasis[hh]), v] end if;
end do end do:
for al to 4 do for be from al + 1 to 4 do for ga to 4 do  # connection A_ijmu = (e_al ^ e_be)_ij e_ga_mu
  v := Vector(40);
  for pr in pairs do for m to 4 do
    v[qa(pr[1], pr[2], m)] := (ev[al][pr[1]]*ev[be][pr[2]] - ev[be][pr[1]]*ev[al][pr[2]])*ev[ga][m];
  end do end do;
  hh := hel[al] + hel[be] + hel[ga]; if abs(hh) <= 2 then hbasis[hh] := [op(hbasis[hh]), v] end if;
end do end do end do:
printf("helicity block sizes: %a\n", [seq(nops(hbasis[h]), h = -2..2)]);
Uh := table(): for h from -2 to 2 do Uh[h] := Matrix(hbasis[h]) end do:
offok := true:
for h from -2 to 2 do for h2 from h + 1 to 2 do
  offok := offok and Equal(map(x -> expand(evalc(x)), Transpose(cnj(Uh[h])) . Okz . Uh[h2]), ZeroMatrix(nops(hbasis[h]), nops(hbasis[h2])));
end do end do:
printf("O(k) block diagonal in helicity: %a\n", offok);
Ohel := table():
for h from 0 to 2 do Ohel[h] := map(x -> expand(evalc(x)), Transpose(cnj(Uh[h])) . Okz . Uh[h]) end do:
# gauge fixing on the light cone k0 = E + p, kz = E - p: det N_S must not vanish at p = 0
lcfix := proc(h, pt, Ev) local Oh, gf;
  Oh := map(x -> expand(subs(op(pt), Mp = 1, k0 = Ev + p, kz = Ev - p, x)), Ohel[h]);
  gf := gfix(RowDimension(Oh), NullSpace(Oh), d -> evalb(eval(numer(normal(d)), p = 0) <> 0 and eval(denom(normal(d)), p = 0) <> 0));
  [map(x -> expand(evalc(x)), Oh[gf[1], gf[1]]), gf];
end proc:
# masses m^2 = 4 E p of helicity block h: zeros of det M away from p = 0. Zeros of det N_S (here k0 = 0 or kz = 0,
# i.e. m^2 = -+4E^2) are removed: there the gauge fixing fails, and a genuine pole at the same place is lost with them.
# Two values of E move these points, so the union of the two lists (common values counted once) is complete.
lcmass := proc(h, pt, Ev) local r, dt, nz, art;
  r := lcfix(h, pt, Ev);
  dt := expand(Determinant(r[1]));
  nz := expand(normal(dt/p^ldegree(dt, p)));
  art := expand(numer(normal(r[2][3])));
  while degree(art, p) > 0 and degree(gcd(nz, art), p) > 0 do nz := quo(nz, gcd(nz, art), p) end do;
  `if`(degree(nz, p) > 0, map(x -> 4*Ev*x, [fsolve(nz, p, complex)]), []);
end proc:
mergem := proc(L1, L2) local used, out, x, j, found;
  used := Array(1..max(1, nops(L1)), fill = false); out := L1;
  for x in L2 do
    found := false;
    for j to nops(L1) do
      if not used[j] and abs(x - L1[j]) < 1e-6*(1 + abs(x)) then used[j] := true; found := true; break end if;
    end do;
    if not found then out := [op(out), x] end if;
  end do;
  sort(map(x -> evalf[6](x), out), (x, y) -> Re(x) < Re(y));
end proc:
# per helicity block and coupling point; Laurent expansion at E = 1: k0 = 1 + p, kz = 1 - p, k^2 = 4 p
masslessA := proc(h, pt, verbose) local r, gf, M, dt, adj, Ws, ord, q, i, j, ev2, Rm, R1;
  r := lcfix(h, pt, 1); M := r[1]; gf := r[2];
  dt := factor(Determinant(M));
  if dt = 0 then return "singular" end if;
  if verbose then
    printf("     helicity %d: gauge vectors %d, components %a set to zero (det N_S = %a), det M ~ p^%d,\n", h,
           RowDimension(Ohel[h]) - nops(gf[1]), gf[2], factor(gf[3]), ldegree(expand(dt), p));
    printf("        masses m^2 of this block (E = 1 and 3/2): %a\n", mergem(lcmass(h, pt, 1), lcmass(h, pt, 3/2)));
  end if;
  adj := Adjoint(M);
  Ws := map(x -> convert(series(x/dt, p = 0, 3), polynom), adj);
  ord := min(seq(seq(`if`(Ws[i, j] = 0, 3, ldegree(Ws[i, j], p)), j = 1..RowDimension(Ws)), i = 1..RowDimension(Ws)));
  q := min(ord, -1);
  Rm := map(x -> coeff(expand(x*p^(-q)), p, 0), Ws);       # coefficient of p^q of M^-1
  ev2 := Eigenvalues(evalf(Rm));
  ev2 := map(x -> `if`(abs(x) < 1e-8, 0, Re(x)), convert(ev2, list));
  if ord >= -1 then return [ord, Rank(Rm), sort(ev2)] end if;
  # pole of higher order (a dipole or worse: not a particle); add rank and eigenvalues of the p^-1 coefficient
  R1 := map(x -> coeff(expand(x*p), p, 0), Ws);
  [ord, Rank(Rm), sort(ev2), "p^-1:", Rank(R1), sort(map(x -> `if`(abs(x) < 1e-8, 0, Re(x)), convert(Eigenvalues(evalf(R1)), list)))];
end proc:
for pt in PTS do
  printf("\n  %s:\n", pt[1]);
  for h from 0 to 2 do
    printf("     helicity %d: [lowest power of p, rank, eigenvalues of that coefficient at E = 1] = %a\n", h, masslessA(h, pt[2], true));
  end do;
end do:
# ---------------------------------------------------------------- (6) the line g_t = 2 Mp^2
# There the masses of 2a, 2b, 1a, 1b vanish (all contain g_t - 2 Mp^2), their poles move to k^2 = 0, and the massless
# sector decides. Rest frame: determinants of the blocks at the point; light cone: as in (4).
LPTS := [["L1: CCGG at g3 = 2 Mp^2, g1 = 1", [g1 = 1, c1 = 1, c2 = 0, c3 = 0]],
         ["L2: g1 = 1, c = (3/4, 1/2, 0)", [g1 = 1, c1 = 3/4, c2 = 1/2, c3 = 0]],
         ["L3: g1 = 1, c = (1, 0, -2/3), g_v = 0", [g1 = 1, c1 = 1, c2 = 0, c3 = -2/3]],
         ["L4: TEGR plus R^2, g1 = 1, c = (1/2, 1, -2)", [g1 = 1, c1 = 1/2, c2 = 1, c3 = -2]],
         ["L5: g1 = -1, c = (1, 0, 0)", [g1 = -1, c1 = 1, c2 = 0, c3 = 0]],
         ["L6: g1 = 1, c = (2, -2, 1)", [g1 = 1, c1 = 2, c2 = -2, c3 = 1]]]:
printf("\n=== the line g_t = 2 Mp^2 (Mp = 1) ===\n");
for pt in LPTS do
  printf("\n  %s:  g_t = %a, g_s = %a, g_a = %a, g_v = %a\n", pt[1], eval(gt, pt[2]), eval(gs, pt[2]),
         eval(2*(c1 - c2), pt[2]), eval(gv, pt[2]));
  for jp in JP do
    dsp := factor(subs(w = sqrt(s), Determinant(map(x -> eval(x, [op(pt[2]), Mp = 1]), Mred[jp[1]]))));
    rr := remove(x -> x = 0, [op({solve(dsp, s)})]);
    res := [seq(`if`(eval(diff(dsp, s), s = x) = 0, "multiple",
                  Trace(Adjoint(map(y -> eval(y, [op(pt[2]), Mp = 1, w = sqrt(x)]), Mred[jp[1]])))/eval(diff(dsp, s), s = x)), x in rr)];
    printf("     %s: det M = %a, massive poles m^2 = %a, residues %a\n", jp[1], dsp, rr, map(evalf[5], res));
  end do;
  for h from 0 to 2 do
    printf("     helicity %d: [lowest power of p, rank, eigenvalues of that coefficient at E = 1] = %a\n", h, masslessA(h, pt[2], true));
  end do;
end do:
# ---------------------------------------------------------------- (7) helicity 2 for all couplings
# The 3 x 3 helicity-2 block has no gauge vectors, so M = O_2 and its Laurent expansion at k^2 = 0 can be done with
# g1, c1, c2, c3 symbolic (Mp = 1, E = 1): off the line g_t = 2 and on it.
O2 := map(x -> expand(subs(Mp = 1, k0 = 1 + p, kz = 1 - p, x)), Ohel[2]):
printf("\n=== helicity 2 for all couplings (Mp = 1, E = 1, k^2 = 4p) ===\n  gauge vectors %d, det M = %a\n",
       nops(NullSpace(O2)), factor(Determinant(O2)));
hel2res := proc(O) local Wi, ord, R, cp, i, j;
  Wi := map(x -> convert(series(normal(x), p = 0, 2), polynom), MatrixInverse(O));
  ord := min(seq(seq(`if`(Wi[i, j] = 0, 3, ldegree(Wi[i, j], p)), j = 1..3), i = 1..3));
  R := map(x -> factor(coeff(expand(x*p^(-min(ord, -1))), p, 0)), Wi);
  cp := factor(CharacteristicPolynomial(R, z));
  [ord, Rank(R), cp];
end proc:
r2 := hel2res(O2):
printf("  general couplings: lowest power of p %d, rank of its coefficient %d, characteristic polynomial %a\n", r2[1], r2[2], r2[3]);
r2l := hel2res(map(x -> expand(subs(c2 = 2 - 2*c1, x)), O2)):
printf("  on the line g_t = 2 (c2 = 2 - 2 c1): lowest power of p %d, rank %d, characteristic polynomial %a\n", r2l[1], r2l[2], r2l[3]);
printf("\ntotal time %.0f s\n", time() - st);
quit;
