# === CCGG semiclassical vacua, draft V12 ===
# code/tdep/nonlin_radial_derive.mpl
# Nonlinear time-dependent spherically symmetric field equations in the ingoing gauge (for a nonlinear evolution)
# Paper:  not in the text of V11 (end state of the radial instability of small black holes, preliminary)
# Task:   V11-T11 (notes/V11_tasks.md)
# Method: Lagrangian and Euler-Lagrange equations exactly as in tdep_derive_general.mpl (general torsion term
#         c1 S.S + c2 S.S' + c3 v.v), but the gauge is inserted WITHOUT linearisation: vierbein
#         e^0 = (1+h)/2 dv - s dr, e^1 = (h-1)/2 dv - s dr (metric h dv^2 - 2 s dv dr - r^2 dOmega^2, ingoing null
#         coordinate v, areal radius r, boost of the frame fixed by e^0 - e^1 = dv), connection a1, a2, P, Q, all
#         functions of (v, r). Output: the nine equations (E00, E01, E10, E11, rho, a1, a2, P, Q) with derivatives
#         written as symbols X_m_n = d^(m+n) X / dv^m dr^n, and for each equation the highest derivatives of each
#         field (principal structure). File nonlin_radial_derive.txt, read by nonlin_radial.py.
# Run:    cd code/tdep && maple -q nonlin_radial_derive.mpl > nonlin_radial_derive.out
interface(quiet = true):
st := time():
X := [v, r, theta, phi]:
ETA := Matrix(4, 4, [[1, 0, 0, 0], [0, -1, 0, 0], [0, 0, -1, 0], [0, 0, 0, -1]]):
FN := [E00, E01, E10, E11, rho, a1, a2, P, Q]:
e := Matrix(4, 4, [[E00(v, r), E01(v, r), 0, 0], [E10(v, r), E11(v, r), 0, 0],
                   [0, 0, rho(v, r), 0], [0, 0, 0, rho(v, r)*sin(theta)]]):
ei := simplify(LinearAlgebra:-MatrixInverse(e)):
dete := simplify(LinearAlgebra:-Determinant(e)):
ol := Array(1..4, 1..4, 1..4, fill = 0):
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
SX := add(add(add(ETA[k, k]*Sf[i, k, l]*Sf[l, k, i], l = 1..4), k = 1..4), i = 1..4):
VV := add(ETA[k, k]*add(Sf[i, k, i], i = 1..4)^2, k = 1..4):
Lag := -g1/4*RR - (Rs + 2*lam)/2 + c1*SS + c2*SX + c3*VV:
Ld := expand(simplify(dete*Lag/sin(theta))):
printf("Lagrangian density / sin(theta) free of theta: %a  (%.0f s)\n", not has(Ld, theta), time() - st);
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
# nonlinear gauge
KEYS := [h, s, a1, a2, P, Q]:
gauge := {E00 = ((v, r) -> (1 + h(v, r))/2), E01 = ((v, r) -> -s(v, r)), E10 = ((v, r) -> (h(v, r) - 1)/2),
          E11 = ((v, r) -> -s(v, r)), rho = ((v, r) -> r), a1 = ((v, r) -> a1(v, r)), a2 = ((v, r) -> a2(v, r)),
          P = ((v, r) -> P(v, r)), Q = ((v, r) -> Q(v, r))}:
tosym := proc(ex) local x, k, m, n, d;
  x := ex;
  for k in KEYS do
    for d from 4 by -1 to 1 do
      for m from 0 to d do
        n := d - m;
        x := subs(diff(k(v, r), v$m, r$n) = cat(k, `_`, m, `_`, n), x);
      end do;
    end do;
    x := subs(k(v, r) = cat(k, `_0_0`), x);
  end do;
  return x;
end proc:
fd := fopen("nonlin_radial_derive.txt", WRITE):
NAMES := ["E00", "E01", "E10", "E11", "rho", "a1", "a2", "P", "Q"]:
for k from 1 to nops(FN) do
  ex := tosym(normal(eval(EL[k], gauge)));
  ex := numer(normal(ex)) / denom(normal(ex));
  if has(ex, v) or has(ex, theta) then printf("WARNING: v or theta left in equation %s\n", NAMES[k]) end if;
  fprintf(fd, "EQ %s %s\n", NAMES[k], convert(ex, string));
  # principal structure: highest derivatives of each field
  ind := indets(ex, name) minus {r, g1, lam, c1, c2, c3};
  str := "";
  for f in KEYS do
    ds := select(x -> StringTools:-RegMatch(cat("^", f, "_[0-9]_[0-9]$"), convert(x, string)), ind);
    ds := select(x -> parse(StringTools:-Split(convert(x, string), "_")[-2]) + parse(StringTools:-Split(convert(x, string), "_")[-1]) > 0, ds);
    str := cat(str, sprintf(" %s:%a", f, sort([op(map(x -> convert(x, string)[length(convert(f, string)) + 2 .. -1], ds))])));
  end do;
  printf("%-4s denominator %a\n      %s\n", NAMES[k], factor(denom(normal(ex))), str);
end do:
fclose(fd):
printf("written nonlin_radial_derive.txt (%.0f s)\n", time() - st);
quit;
