# === CCGG semiclassical vacua, draft V12 ===
# code/mod/flat_spectrum_general.mpl
# Masses of flat spacetime for the general parity-even torsion term c1 S.S + c2 S.S' + c3 v.v, in closed form
# Paper:  Sec. 7.2 (eq. spectrummod, tachyon-free region, teleparallel term, CCGG plus the teleparallel term)
# Task:   V11-T7 (notes/V11_tasks.md): the term S_{lmn}S^{nml} was contracted with a wrong sign pattern in the
#         SymPy scripts soliton/spectrumG.py, spectrumS.py (and mod/, bhm/, tdep/, where c2 = 0 was used); the
#         spin-1 masses for c2 <> 0 are re-derived here with the contraction checked against a direct numerical one
# Method: Homogeneous perturbations of Minkowski spacetime, frame components as in ../cosmo/ds_aniso_masses.mpl
#         (spin 0+: volume and boost trace; spin 0-: rotation trace; spin 1: u = w_{0[12]}, v = Pi_[12] and the
#         multipliers w_{030}, w_{120}; spin 2: h_12, w_{0(12)}, Pi_(12)). Torsion in frame components
#         Sf[i,k,l] = S^i_{kl}; S_{ikl}S^{lki} = sum_ikl eta_kk Sf[i,k,l] Sf[l,k,i] (only eta_kk, since the first index
#         of Sf is up); v_k = sum_i Sf[i,k,i]. Quadratic Lagrangian, Euler-Lagrange equations, det M(sigma) = 0,
#         m^2 = -sigma^2 per block.
# Run:    cd code/mod && maple -q flat_spectrum_general.mpl > flat_spectrum_general.out
interface(quiet = true): with(LinearAlgebra):
ETA := Matrix(4, 4, [[1, 0, 0, 0], [0, -1, 0, 0], [0, 0, -1, 0], [0, 0, 0, -1]]):
X := [t, x1, x2, x3]: eps3 := (i, j, k) -> (i - j)*(j - k)*(k - i)/2:
LagGen := proc(e, om)
  local S, R, ei, eps, Sf, Rf, RR, Rs, SS, SX, vk, VV, i, j, k, l, m, n;
  S := Array(1..4, 1..4, 1..4, (i, m, n) -> (diff(e[i, m], X[n]) - diff(e[i, n], X[m])
          + add(om[i, j, n]*e[j, m] - om[i, j, m]*e[j, n], j = 1..4))/2);
  R := Array(1..4, 1..4, 1..4, 1..4, (i, j, m, n) -> diff(om[i, j, n], X[m]) - diff(om[i, j, m], X[n])
          + add(om[i, k, m]*om[k, j, n] - om[i, k, n]*om[k, j, m], k = 1..4));
  ei := MatrixInverse(e); eps := Determinant(e);
  Sf := Array(1..4, 1..4, 1..4, (i, k, l) -> add(add(S[i, m, n]*ei[m, k]*ei[n, l], m = 1..4), n = 1..4));
  Rf := Array(1..4, 1..4, 1..4, 1..4, (i, j, k, l) -> add(add(R[i, j, m, n]*ei[m, k]*ei[n, l], m = 1..4), n = 1..4));
  RR := add(add(add(add(ETA[i, i]*ETA[j, j]*ETA[k, k]*ETA[l, l]*Rf[i, j, k, l]^2, l = 1..4), k = 1..4), j = 1..4), i = 1..4);
  Rs := add(add(ETA[j, j]*Rf[i, j, i, j], j = 1..4), i = 1..4);
  SS := add(add(add(ETA[i, i]*ETA[k, k]*ETA[l, l]*Sf[i, k, l]^2, l = 1..4), k = 1..4), i = 1..4);
  SX := add(add(add(ETA[k, k]*Sf[i, k, l]*Sf[l, k, i], l = 1..4), k = 1..4), i = 1..4);
  vk := [seq(add(Sf[i, k, i], i = 1..4), k = 1..4)];
  VV := add(ETA[k, k]*vk[k]^2, k = 1..4);
  return eps*(-g1/4*RR - Mp^2/2*Rs + c1*SS + c2*SX + c3*VV);
end proc:
Pert := proc(hm, wf)
  local e, om;
  e := Matrix(4, 4, shape = identity) + ep*hm;
  om := Array(1..4, 1..4, 1..4, (i, j, mu) -> ETA[i, i]*ep*wf[i, j, mu]);
  return e, om;
end proc:
Block := proc(hm, wf, fs, name)
  local e, om, L, L2, EL, sub, eqs, Mm, P, q, i, j, sin, sout;
  e, om := Pert(hm, wf);
  L := LagGen(e, om);
  L2 := expand(coeff(series(L, ep, 3), ep, 2));
  sin := [seq(diff(q(t), t) = cat(q, `_d`), q = fs), seq(q(t) = cat(q, `_0`), q = fs)];
  sout := [seq(cat(q, `_d`) = diff(q(t), t), q = fs), seq(cat(q, `_0`) = q(t), q = fs)];
  EL := [seq(subs(sout, diff(subs(sin, L2), cat(q, `_0`))) - diff(subs(sout, diff(subs(sin, L2), cat(q, `_d`))), t), q = fs)];
  sub := {seq(fs[i] = unapply(cc[i]*exp(sigma*t), t), i = 1..nops(fs))};
  eqs := [seq(simplify(eval(EL[i], sub)/exp(sigma*t)), i = 1..nops(fs))];
  Mm := Matrix(nops(fs), nops(fs), (i, j) -> coeff(expand(eqs[i]), cc[j]));
  P := factor(Determinant(Mm));
  printf("%s: det M(sigma) = %a\n", name, P);
  return P;
end proc:
# spin 1 (z components)
hm := Matrix(4, 4, fill = 0): wf := Array(1..4, 1..4, 1..4, fill = 0):
wf[1, 2, 3] := u(t): wf[1, 3, 2] := -u(t): wf[2, 1, 3] := -u(t): wf[3, 1, 2] := u(t):
for b from 2 to 4 do for c from 2 to 4 do for aa from 2 to 4 do
  Wda := proc(d, a2) if [d, a2] = [1, 2] then v(t) elif [d, a2] = [2, 1] then -v(t) else 0 end if end proc;
  val := add(eps3(b - 1, c - 1, d)*Wda(d, aa - 1), d = 1..3);
  if val <> 0 then wf[b, c, aa] := wf[b, c, aa] + val end if;
end do end do end do:
wf[1, 4, 1] := m1(t): wf[4, 1, 1] := -m1(t): wf[2, 3, 1] := m2(t): wf[3, 2, 1] := -m2(t):
P1 := Block(hm, wf, [u, v, m1, m2], "spin 1"):
printf("spin-1 masses m^2 = -sigma^2: %a\n", map(x -> factor(-x), [solve(subs(sigma = sqrt(s2), P1), s2)]));
# numerical check against the JAX code (ghost/hom.py, correct contraction), g1 = Mp = 1
for pt in [[3/2, 1/2, -2, [9/10, 3/8]], [3/2, -1/2, -2, [5/14, 1/8]], [2, 1, -2, [3/2, 3/4]], [1, 1/2, -1, [1/3, 7/24]]] do
  printf("  c = (%a, %a, %a): %a   (JAX: %a)\n", pt[1], pt[2], pt[3],
         map(x -> eval(-x, {g1 = 1, Mp = 1, c1 = pt[1], c2 = pt[2], c3 = pt[3]}), [solve(subs(sigma = sqrt(s2), P1), s2)]), pt[4]);
end do:
quit;
