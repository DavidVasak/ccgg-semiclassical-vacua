# === CCGG semiclassical vacua, draft V12 ===
# code/cosmo/planewave_hel2.mpl
# Plane-wave perturbations of torsion-free de Sitter space and of vacuum B: the helicity-2 sector
# Paper:  Sec. 4.5 (perturbations that vary in space), programme step A3 (notes/STATUS.md)
# Task:   programme step A3 (dispersion relation sigma(k) at short wavelength)
# Method: Perturbations in the frame of the background as in ds_aniso_masses.mpl, now depending on t and on the
#         comoving coordinate z through cos(k z) and sin(k z). Helicity +-2 with respect to the z axis: the
#         components h_11 - h_22 = 2 s1, h_12 = s2 (metric), the symmetric boost parts w_{0(11)} - w_{0(22)},
#         w_{0(12)} and the symmetric rotation parts Pi_(11) - Pi_(22), Pi_(12), each as u(t) cos(kz) + v(t) sin(kz).
#         Helicity 2 contains no Lagrange multiplier and no lapse or shift, so no constraint and no gauge fixing
#         is needed. The Lagrangian density is expanded to second order and averaged over z. The physical
#         wavenumber is p = k/a. In the WKB approximation (p >> H) p is held fixed over one oscillation; the
#         Euler-Lagrange equations then have the form M(sigma, p) X = 0, and the roots sigma(p) give the local
#         growth or decay. Checks: at p = 0 the masses of ds_aniso_masses.mpl; at large p, sigma = -3H/2 +- i p
#         (light cone).
# Run:    cd code/cosmo && maple -q planewave_hel2.mpl > planewave_hel2.out
read "../_maple/ccgg_core.mpl":
eps3 := (i, j, k) -> (i - j)*(j - k)*(k - i)/2:
X := [t, x1, x2, x3]:
cz := cos(kk*x3): sz := sin(kk*x3):

Pert := proc(hm, wf, Wb)
  local e, om, ebar, i, j, k, mu, ol;
  ebar := Matrix(4, 4, [[1, 0, 0, 0], [0, a(t), 0, 0], [0, 0, a(t), 0], [0, 0, 0, a(t)]]);
  e := (Matrix(4, 4, shape = identity) + ep*hm) . ebar;
  ol := Array(1..4, 1..4, 1..4, fill = 0);
  for i from 1 to 4 do for j from 1 to 4 do for k from 1 to 4 do ol[i, j, k] := ep*wf[i, j, k] end do end do end do;
  for k from 2 to 4 do ol[1, k, k] := ol[1, k, k] + Wb; ol[k, 1, k] := ol[k, 1, k] - Wb end do;
  om := Array(1..4, 1..4, 1..4, (i, j, mu) -> ETA[i, i]*add(ol[i, j, k]*ebar[k, mu], k = 1..4));
  return e, om;
end proc:

# field components: f(t) = fc(t) cos(kz) + fs(t) sin(kz)
F := f -> f||c(t)*cz + f||s(t)*sz:
# metric shear, helicity 2: h_11 = -h_22 = s1, h_12 = h_21 = s2
hm := Matrix(4, 4, fill = 0):
hm[2, 2] := F(s1): hm[3, 3] := -F(s1): hm[2, 3] := F(s2): hm[3, 2] := F(s2):
wf := Array(1..4, 1..4, 1..4, fill = 0):
# boost part w_{0ab} symmetric traceless, helicity 2: p1 (11 - 22), p2 (12)
setb := proc(A, a1, a2, val) A[1, a1, a2] := A[1, a1, a2] + val; A[a1, 1, a2] := A[a1, 1, a2] - val end proc:
setb(wf, 2, 2, F(p1)): setb(wf, 3, 3, -F(p1)): setb(wf, 2, 3, F(p2)): setb(wf, 3, 2, F(p2)):
# rotation part w_{bca} = eps_bcd Pi_da with Pi symmetric traceless helicity 2: q1 (11 - 22), q2 (12)
PiM := Matrix(3, 3, fill = 0): PiM[1, 1] := F(q1): PiM[2, 2] := -F(q1): PiM[1, 2] := F(q2): PiM[2, 1] := F(q2):
for b from 2 to 4 do for c2 from 2 to 4 do for aa from 2 to 4 do
  val := add(eps3(b - 1, c2 - 1, d)*PiM[d, aa - 1], d = 1..3);
  if val <> 0 then wf[b, c2, aa] := wf[b, c2, aa] + val end if;
end do end do end do:
fns := [s1c, s1s, s2c, s2s, p1c, p1s, p2c, p2s, q1c, q1s, q2c, q2s]:

MSAVE := table(): ELSAVE := table():
Analyse := proc(Wb, bg, label)
  local e2, om2, L, L2, Lav, EL, sub, eqs, M, P, n, i, j;
  global MSAVE, ELSAVE;
  e2, om2 := Pert(hm, wf, Wb);
  L := LagrangianDensity(e2, om2, X);
  L := eval(eval(L, a = (t -> exp(H*t))), bg);
  L2 := coeff(series(L, ep, 3), ep, 2);
  # average over z: replace cos^2, sin^2 -> 1/2, cos sin -> 0 (one period)
  Lav := simplify(int(L2, x3 = 0..2*Pi/kk)*kk/(2*Pi));
  printf("%s: linear term vanishes: %a\n", label, evalb(simplify(int(coeff(series(L, ep, 3), ep, 1), x3 = 0..2*Pi/kk)) = 0));
  EL := EulerLagrange(Lav, t, map(f -> f(t), fns));
  ELSAVE[label] := EL;                   # exact equations, for planewave_exact.mpl
  # frozen physical wavenumber: kk = p a(t) = p exp(H t); modes exp(sigma t) in the frame variables
  n := nops(fns);
  sub := {seq(fns[i] = unapply(cc[i]*exp(sigma*t), t), i = 1..n)};
  eqs := [seq(simplify(eval(eval(EL[i], sub)/exp(sigma*t)*exp(-3*H*t), kk = p*exp(H*t))), i = 1..n)];
  M := Matrix(n, n, (i, j) -> coeff(expand(eqs[i]), cc[j]));
  MSAVE[label] := M;                     # kept for planewave_wkb_check.mpl
  P := factor(simplify(LinearAlgebra:-Determinant(M)));
  return P;
end proc:

PdS := Analyse(H, {lambda = 3*H^2}, "torsion-free de Sitter"):
printf("det M(sigma, p), torsion-free de Sitter:\n%a\n", PdS);

Q := op(1, PdS):     # the base of the fourth power
if type(PdS, `^`) then Q := op(1, PdS) else Q := PdS end if:
Q := numer(Q):
printf("\nfactors of the base polynomial: %a\n", map(z -> degree(z, sigma), [op(factor(Q))]));
printf("p = 0: %a\n", factor(eval(Q, p = 0)));
# numerical roots: largest real part over a grid in p (frozen physical wavenumber)
smp := {g1 = 7/3, g3 = 5/7, Mp = 1}:
MaxRe := proc(Qx, cpl, pgrid) local pv, rts, mx, worst;
  worst := -infinity;
  for pv in pgrid do
    rts := [fsolve(eval(Qx, cpl union {p = pv}), sigma, complex)];
    mx := max(seq(Re(z), z in rts)); if pv > 0 then worst := max(worst, mx) end if;
  end do; return worst end proc:
pgrid := [seq(0.02*1.15^j, j = 0..50)]:
for lv in [0.40, 0.45, 0.50] do
  Hv := sqrt(lv/3);
  printf("torsion-free de Sitter, lambda = %.2f: largest Re sigma for 0.02 <= p <= %.0f: %.5f   (H = %.4f)\n",
         lv, pgrid[-1], MaxRe(eval(Q, H = Hv), smp, pgrid), Hv);
  rts := [fsolve(eval(Q, smp union {H = Hv, p = 100.0}), sigma, complex)]:
  printf("   damping rates at p = 100 in units of H: %s\n", convert({seq(evalf[3](Re(z)/Hv), z in rts)}, string));
end do:
# vacuum B: background rates H and Hw (W), lambda from H^2 = kappa, g1 from Eq. (Hc)
kap := (3*(4*Mp^2 + g3)^2 - 64*Mp^2*g1*lambda)/(48*g1*g3):
PB := Analyse(W, {lambda = solve(H^2 - kap, lambda)}, "vacuum B"):
QB := numer(simplify(eval(`if`(type(PB, `^`), op(1, PB), PB), g1 = (4*Mp^2 + g3)/(8*W*(W + H))))):
printf("vacuum B, p = 0: %a\n", factor(eval(QB, p = 0)));
for lv in [0, 0.2, 0.35] do
  Hv := evalf(sqrt(eval(kap, smp union {lambda = lv})));
  Wv := max(fsolve(eval(8*g1*w^2 + 8*g1*Hv*w - (4*Mp^2 + g3), smp), w));
  printf("vacuum B, lambda = %.2f (H = %.4f, Hw = %.4f): largest Re sigma for p > 0: %.5f\n", lv, Hv, Wv,
         MaxRe(eval(QB, {H = Hv, W = Wv}), {g3 = 5/7, Mp = 1}, pgrid));
  rts := [fsolve(eval(QB, {g3 = 5/7, Mp = 1, H = Hv, W = Wv, p = 100.0}), sigma, complex)]:
  printf("   damping rates at p = 100 in units of H: %s\n", convert({seq(evalf[3](Re(z)/Hv), z in rts)}, string));
end do:
save MSAVE, ELSAVE, fns, "planewave_hel2_M.m":   # coefficient matrices M(sigma, p)
quit;