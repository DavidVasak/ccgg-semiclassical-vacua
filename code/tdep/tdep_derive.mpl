# === CCGG semiclassical vacua, draft V12 ===
# code/tdep/tdep_derive.mpl
# Linearised time-dependent spherically symmetric field equations with symbolic couplings g1, g3
# Paper:  Sec. 5.5 (radial stability of Schwarzschild-de Sitter), App. F; needed for the scan in g3 of the small
#         black holes (programme step 3, notes/STATUS.md)
# Task:   programme step 3 (g3 scan); replaces for this purpose code/tdep/tdep_derive.py, which fixed g1 and g3
#         to numbers (tdep_ccgg.pkl: g3 = 5/7, tdep_ccgg3.pkl: g3 = 3)
# Method: Same ansatz as tdep_derive.py. Fields of (v, r): a two-dimensional vierbein E00, E01, E10, E11 in the
#         (v, r) plane, the areal function rho, and the parity-even connection a1, a2 (boost part omega_{01}),
#         P (omega_{02} = P dtheta, omega_{03} = P sin(theta) dphi), Q (omega_{12}, omega_{13} likewise) and the
#         sphere part omega_{23} = cos(theta) dphi. Field strengths from the definitions (2.1), (2.2), contracted
#         in the orthonormal frame with eta; Lagrangian (2.13) with Mp = 1; division by sin(theta), which must
#         leave no theta. Euler-Lagrange equations of the nine functions of two variables. Linearisation around a
#         static background in the ingoing gauge E00 = (1+h)/2, E01 = -s, E10 = (h-1)/2, E11 = -s, rho = r, with
#         every function equal to background(r) + eps * perturbation(r) * exp(Omega v).
#         Output: tdep_derive_maple.txt with the background equations BG and the linearised equations LIN as
#         strings in which the derivatives are replaced by symbols b_<k>_<n> (background, n-th r-derivative) and
#         p_<k>_<n> (perturbation), the names used by tdep_num.build. tdep_from_maple.py turns them into a pickle
#         for given g1, g3 and checks it against tdep_ccgg.pkl.
# Run:    cd code/tdep && maple -q tdep_derive.mpl > tdep_derive_mpl.out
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
Lag := -g1/4*RR - (Rs + 2*lam)/2 + g3/2*SS:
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
fd := fopen("tdep_derive_maple.txt", WRITE):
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
printf("written tdep_derive_maple.txt (%.0f s)\n", time() - st);
quit;
