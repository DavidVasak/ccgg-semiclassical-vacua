# === CCGG semiclassical vacua, draft V12 ===
# code/tdep/tdep_derive_general.mpl
# Linearised time-dependent spherically symmetric field equations for the general torsion term
# Paper:  Sec. 7 (modified theory and CCGG plus the teleparallel term), Sec. 5.5; basis of the focused paper P4
# Task:   V11-T4 (notes/V11_tasks.md)
# Method: As tdep_derive.mpl (same ansatz, ingoing gauge, linearisation and output format), with the torsion term
#         c1 S_ikl S^ikl + c2 S_ikl S^lki + c3 v_i v^i and symbolic g1, c1, c2, c3. Frame components Sf[i,k,l] = S^i_kl
#         (first index up), hence S_ikl S^lki = sum eta_kk Sf[i,k,l] Sf[l,k,i] and v_k = sum_i Sf[i,k,i] (checked
#         against a direct numerical contraction, V11-T7). CCGG is c1 = g3/2, c2 = c3 = 0; the modified theory of
#         Sec. 7 c1 = 3/2, c2 = 0, c3 = -2; CCGG plus the teleparallel term c1 = g3/2 + U, c2 = 2U, c3 = -4U.
#         Output: tdep_derive_general.txt (BG and LIN as in tdep_derive_maple.txt), read by tdep_from_maple.py.
# Run:    cd code/tdep && maple -q tdep_derive_general.mpl > tdep_derive_general.out
interface(quiet = true):
st := time():
X := [v, r, theta, phi]:
ETA := Matrix(4, 4, [[1, 0, 0, 0], [0, -1, 0, 0], [0, 0, -1, 0], [0, 0, 0, -1]]):
FN := [E00, E01, E10, E11, rho, a1, a2, P, Q]:
e := Matrix(4, 4, [[E00(v, r), E01(v, r), 0, 0], [E10(v, r), E11(v, r), 0, 0],
                   [0, 0, rho(v, r), 0], [0, 0, 0, rho(v, r)*sin(theta)]]):
ei := simplify(LinearAlgebra:-MatrixInverse(e)):       # ei[mu, k] = e_k^mu
dete := simplify(LinearAlgebra:-Determinant(e)):
ol := Array(1..4, 1..4, 1..4, fill = 0):                # omega_{ij mu}, lower Lorentz indices
setp := proc(A, i, j, vec) local m; for m from 1 to 4 do A[i, j, m] := vec[m]; A[j, i, m] := -vec[m] end do end proc:
setp(ol, 1, 2, [a1(v, r), a2(v, r), 0, 0]):
setp(ol, 1, 3, [0, 0, P(v, r), 0]): setp(ol, 1, 4, [0, 0, 0, P(v, r)*sin(theta)]):
setp(ol, 2, 3, [0, 0, Q(v, r), 0]): setp(ol, 2, 4, [0, 0, 0, Q(v, r)*sin(theta)]):
setp(ol, 3, 4, [0, 0, 0, cos(theta)]):
om := Array(1..4, 1..4, 1..4, (i, j, m) -> ETA[i, i]*ol[i, j, m]):
# field strengths (2.1), (2.2) and their frame components
R := Array(1..4, 1..4, 1..4, 1..4, (i, j, m, n) -> diff(om[i, j, n], X[m]) - diff(om[i, j, m], X[n])
        + add(om[i, q, m]*om[q, j, n] - om[i, q, n]*om[q, j, m], q = 1..4)):
S := Array(1..4, 1..4, 1..4, (i, m, n) -> (diff(e[i, m], X[n]) - diff(e[i, n], X[m])
        + add(om[i, j, n]*e[j, m] - om[i, j, m]*e[j, n], j = 1..4))/2):
Rf := Array(1..4, 1..4, 1..4, 1..4, (i, j, k, l) -> normal(add(add(R[i, j, m, n]*ei[m, k]*ei[n, l], m = 1..4), n = 1..4))):
Sf := Array(1..4, 1..4, 1..4, (i, k, l) -> normal(add(add(S[i, m, n]*ei[m, k]*ei[n, l], m = 1..4), n = 1..4))):
# invariants with all indices in the frame: raising each index with eta gives a factor eta_ii
RR := add(add(add(add(ETA[i, i]*ETA[j, j]*ETA[k, k]*ETA[l, l]*Rf[i, j, k, l]^2, l = 1..4), k = 1..4), j = 1..4), i = 1..4):
SS := add(add(add(ETA[i, i]*ETA[k, k]*ETA[l, l]*Sf[i, k, l]^2, l = 1..4), k = 1..4), i = 1..4):
Rs := add(add(ETA[j, j]*Rf[i, j, i, j], j = 1..4), i = 1..4):
SX := add(add(add(ETA[k, k]*Sf[i, k, l]*Sf[l, k, i], l = 1..4), k = 1..4), i = 1..4):
VV := add(ETA[k, k]*add(Sf[i, k, i], i = 1..4)^2, k = 1..4):
Lag := -g1/4*RR - (Rs + 2*lam)/2 + c1*SS + c2*SX + c3*VV:
Ld := expand(simplify(dete*Lag/sin(theta))):
printf("Lagrangian density / sin(theta) free of theta: %a  (%.0f s)\n", not has(Ld, theta), time() - st);

# Euler-Lagrange equations for functions of (v, r)
subsin := []: subsout := []:
for k from 1 to nops(FN) do
  f := FN[k](v, r);
  subsin := [op(subsin), diff(f, v) = Fv[k], diff(f, r) = Fr[k], f = F0[k]];
  subsout := [op(subsout), F0[k] = f, Fv[k] = diff(f, v), Fr[k] = diff(f, r)];
end do:
Ls := subs(op(subsin), Ld):
EL := table():
for k from 1 to nops(FN) do
  EL[k] := subs(op(subsout), diff(Ls, F0[k])) - diff(subs(op(subsout), diff(Ls, Fv[k])), v)
           - diff(subs(op(subsout), diff(Ls, Fr[k])), r);
end do:
printf("Euler-Lagrange equations done (%.0f s)\n", time() - st);

# linearisation in the ingoing gauge
KEYS := [h, s, a1, a2, P, Q]:
full := k -> k||0(r) + ep*d||k(r)*exp(Om*v):
gauge := {E00 = unapply((1 + full(h))/2, v, r), E01 = unapply(-full(s), v, r),
          E10 = unapply((full(h) - 1)/2, v, r), E11 = unapply(-full(s), v, r), rho = unapply(r, v, r),
          a1 = unapply(full(a1), v, r), a2 = unapply(full(a2), v, r), P = unapply(full(P), v, r), Q = unapply(full(Q), v, r)}:
# derivatives -> symbols b_<k>_<n>, p_<k>_<n>
tosym := proc(ex) local x, k, n;
  x := ex;
  for k in KEYS do
    for n from 3 by -1 to 1 do
      x := subs(diff(k||0(r), r$n) = cat(`b_`, k, `_`, n), diff(d||k(r), r$n) = cat(`p_`, k, `_`, n), x);
    end do;
    x := subs(k||0(r) = cat(`b_`, k, `_0`), d||k(r) = cat(`p_`, k, `_0`), x);
  end do;
  return x;
end proc:
fd := fopen("tdep_derive_general.txt", WRITE):
NAMES := ["E00", "E01", "E10", "E11", "rho", "a1", "a2", "P", "Q"]:
for k from 1 to nops(FN) do
  ex := eval(EL[k], gauge);
  bg := normal(eval(ex, ep = 0));
  lnr := normal(eval(diff(ex, ep), ep = 0)/exp(Om*v));
  if has(lnr, v) or has(bg, v) then printf("WARNING: v left in equation %s\n", NAMES[k]) end if;
  fprintf(fd, "BG %s %s\n", NAMES[k], convert(tosym(bg), string));
  fprintf(fd, "LIN %s %s\n", NAMES[k], convert(tosym(lnr), string));
  printf("linearised %s (%.0f s)\n", NAMES[k], time() - st);
end do:
fclose(fd):
printf("written tdep_derive_general.txt (%.0f s)\n", time() - st);
quit;
