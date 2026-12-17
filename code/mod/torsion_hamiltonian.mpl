# === CCGG semiclassical vacua, draft V12 ===
# code/mod/torsion_hamiltonian.mpl
# De Donder-Weyl Hamiltonian of the general parity-even torsion term (inverse Legendre transformation)
# Paper:  Sec. 2.1 (eq. H, momenta), Sec. 7 (modified theory, CCGG plus the teleparallel term)
# Task:   V11-T10 (notes/V11_tasks.md): which quadratic form of the vierbein momenta gives the Lagrangian
#         c1 S.S + c2 S.S' + c3 v.v, and when is it regular
# Method: Torsion in frame components S^i_{kl} (first index up, antisymmetric in k, l), 24 independent components.
#         Lagrangian Q(S) = c1 S_ikl S^ikl + c2 S_ikl S^lki + c3 v_k v^k with v_k = S^i_{ki} (contractions as in
#         ../tdep/tdep_derive_general.mpl). DW momentum k_i^{kl} = dQ/dS^i_{kl} (antisymmetric in k, l; for the
#         independent component s = S^i_{kl}, k < l, dQ/ds = 2 k_i^{kl}), so that k.S = sum_ikl k_i^{kl} S^i_{kl}.
#         The free part of the Hamiltonian is H = k.S - Q at k = k(S); it is written as
#         b1 k_ikl k^ikl + b2 k_ikl k^lki + b3 u_k u^k, u^k = k_i^{ki}, and (b1, b2, b3) are solved for.
#         Irreducible parts: Q restricted to tensor, vector and axial torsion gives A_t |t|^2, A_v |v|^2, A_a |a|^2;
#         the Legendre map is invertible (Hamiltonian regular) iff A_t A_v A_a <> 0, and then each part of H is
#         |k_part|^2/(4 A_part). Checks: CCGG c = (g3/2, 0, 0) gives H = k.k/(2 g3) (eq. H of the paper); the
#         transformation back from H to Q reproduces c (involution test).
# Run:    cd code/mod && maple -q torsion_hamiltonian.mpl > torsion_hamiltonian.out
interface(quiet = true): with(LinearAlgebra):
ETA := [1, -1, -1, -1]:
# 24 independent torsion components s[i,k,l], k < l
S := Array(1..4, 1..4, 1..4, fill = 0):
vars := []:
for i to 4 do for k to 4 do for l from k + 1 to 4 do
  S[i, k, l] := s[i, k, l]; S[i, l, k] := -s[i, k, l]; vars := [op(vars), s[i, k, l]];
end do end do end do:
inv := proc(T) local SS, SX, VV, i, k, l, vk;   # T[i,k,l] = T^i_{kl}
  SS := add(add(add(ETA[i]*ETA[k]*ETA[l]*T[i, k, l]^2, l = 1..4), k = 1..4), i = 1..4);
  SX := add(add(add(ETA[k]*T[i, k, l]*T[l, k, i], l = 1..4), k = 1..4), i = 1..4);
  VV := add(ETA[k]*add(T[i, k, i], i = 1..4)^2, k = 1..4);
  [SS, SX, VV];
end proc:
I3 := inv(S):
Q := c1*I3[1] + c2*I3[2] + c3*I3[3]:
# momenta k_i^{kl}: first index down, last two up; from dQ/ds = 2 k
K := Array(1..4, 1..4, 1..4, fill = 0):
for i to 4 do for k to 4 do for l from k + 1 to 4 do
  K[i, k, l] := expand(diff(Q, s[i, k, l])/2); K[i, l, k] := -K[i, k, l];
end do end do end do:
kS := expand(add(add(add(K[i, k, l]*S[i, k, l], l = 1..4), k = 1..4), i = 1..4)):
printf("Euler check k.S = 2 Q: %a\n", evalb(simplify(kS - 2*Q) = 0));
H := expand(kS - Q):
# invariants of k (index positions: k_i^{kl}); raising/lowering each index with eta
invk := proc(T) local KK, KX, UU, i, k, l;
  KK := add(add(add(ETA[i]*ETA[k]*ETA[l]*T[i, k, l]^2, l = 1..4), k = 1..4), i = 1..4);
  KX := add(add(add(ETA[k]*T[i, k, l]*T[l, k, i], l = 1..4), k = 1..4), i = 1..4);
  UU := add(ETA[k]*add(T[i, k, i], i = 1..4)^2, k = 1..4);
  [KK, KX, UU];
end proc:
J3 := invk(K):
eqs := {coeffs(expand(H - (b1*J3[1] + b2*J3[2] + b3*J3[3])), vars)}:
solb := solve(eqs, {b1, b2, b3}):
printf("\nHamiltonian H = b1 k_ikl k^ikl + b2 k_ikl k^lki + b3 u_k u^k with\n");
for x in [b1, b2, b3] do printf("  %a = %a\n", x, factor(eval(x, solb))) end do;
# irreducible parts: tensor (traceless, no totally antisymmetric part), vector, axial
Tv := Array(1..4, 1..4, 1..4, (i, k, l) -> (`if`(i = k, 1, 0)*w[l] - `if`(i = l, 1, 0)*w[k])/3):  # S^i_{kl} = (d^i_k w_l - d^i_l w_k)/3, v_k = -w_k
subsS := proc(T) local L, i, k, l; L := [];
  for i to 4 do for k to 4 do for l from k + 1 to 4 do L := [op(L), s[i, k, l] = T[i, k, l]] end do end do end do; L end proc:
Lc := proc(a, b, c, d) local p; p := [a, b, c, d]; `if`(nops({op(p)}) < 4, 0, GroupTheory:-PermParity(Perm(p))) end proc:
Ta := Array(1..4, 1..4, 1..4, (i, k, l) -> ETA[i]*add(Lc(i, k, l, mm)*ETA[mm]*z[mm], mm = 1..4)):   # S^i_{kl} = eps^i_{klm} a^m
Aofv := factor(eval(Q, subsS(Tv)) / inv(Tv)[1]):
Aofa := factor(eval(Q, subsS(Ta)) / inv(Ta)[1]):
# a tensor sample: S^i_{kl} with only (i,k,l) = (1,2,3) -> (2,3,1)-cyclic structure removed: take t^1_{23} = 1, t^2_{13} = 1 (no trace, no axial part)
Tt := Array(1..4, 1..4, 1..4, fill = 0): Tt[2, 3, 4] := 1: Tt[2, 4, 3] := -1: Tt[3, 2, 4] := 1: Tt[3, 4, 2] := -1:   # t^2_{34} = t^3_{24} = 1
printf("\ntensor sample: trace %a, axial part %a\n", [seq(add(Tt[i, k, i], i = 1..4), k = 1..4)],
       [seq(add(add(add(Lc(mm, i, k, l)*Tt[i, k, l]*ETA[i], l = 1..4), k = 1..4), i = 1..4), mm = 1..4)]);
Aoft := factor(eval(Q, subsS(Tt)) / inv(Tt)[1]):
printf("\nirreducible coefficients Q(part) = A_part * (part).(part):\n  A_t = %a\n  A_v = %a\n  A_a = %a\n", Aoft, Aofv, Aofa);
# Hessian determinant (all 24 components) as a cross-check of the regularity condition
Hs := Matrix(24, 24, (m, n) -> diff(Q, vars[m], vars[n])):
printf("det Hessian = %a\n", factor(Determinant(Hs)));
printf("H in irreducible parts: |k_t|^2/(4 A_t) + |k_v|^2/(4 A_v) + |k_a|^2/(4 A_a), check on samples:\n");
for T in [Tt, Tv, Ta] do
  printf("  H/Q on sample = %a (should be 1)\n", simplify(eval(H, subsS(T))/eval(Q, subsS(T))));
end do;
# involution test: Legendre transform back from H(k) to Q
kv := []: Kk := Array(1..4, 1..4, 1..4, fill = 0):
for i to 4 do for k to 4 do for l from k + 1 to 4 do Kk[i, k, l] := q[i, k, l]; Kk[i, l, k] := -q[i, k, l]; kv := [op(kv), q[i, k, l]] end do end do end do:
Hq := eval(b1*invk(Kk)[1] + b2*invk(Kk)[2] + b3*invk(Kk)[3], solb):
Sback := Array(1..4, 1..4, 1..4, fill = 0):
for i to 4 do for k to 4 do for l from k + 1 to 4 do Sback[i, k, l] := diff(Hq, q[i, k, l])/2; Sback[i, l, k] := -Sback[i, k, l] end do end do end do:
Qback := add(add(add(Kk[i, k, l]*Sback[i, k, l], l = 1..4), k = 1..4), i = 1..4) - Hq:
solk := solve({seq(seq(seq(Sback[i, k, l] = S[i, k, l], l = k + 1..4), k = 1..4), i = 1..4)}, {op(kv)}):
printf("involution test Q(back) - Q = %a\n", simplify(eval(Qback, solk) - Q));
# special cases
cases := [["CCGG", [c1 = g3/2, c2 = 0, c3 = 0]], ["teleparallel", [c1 = U, c2 = 2*U, c3 = -4*U]],
          ["CCGG + teleparallel", [c1 = g3/2 + U, c2 = 2*U, c3 = -4*U]], ["modified example point", [c1 = 3/2, c2 = 0, c3 = -2]]]:
for cs in cases do
  printf("\n%s: A_t = %a, A_v = %a, A_a = %a\n", cs[1], factor(eval(Aoft, cs[2])), factor(eval(Aofv, cs[2])), factor(eval(Aofa, cs[2])));
  if eval(Aoft*Aofv*Aofa, cs[2]) <> 0 then
    printf("   b1 = %a, b2 = %a, b3 = %a\n", factor(eval(eval(b1, solb), cs[2])), factor(eval(eval(b2, solb), cs[2])), factor(eval(eval(b3, solb), cs[2])));
  else printf("   singular Legendre map: primary constraint(s)\n") end if;
end do:
quit;
