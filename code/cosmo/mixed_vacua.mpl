# === CCGG semiclassical vacua, draft V12 ===
# code/cosmo/mixed_vacua.mpl
# Homogeneous vacua with vector AND axial torsion: the branch, its end points, its isotropic stability
# Paper:  Sec. 3.3 (paragraph "Axial torsion", which in V10 reported that a numerical search found no such
#         vacuum), Fig. 8 (bifurcation diagram), Sec. 4.3 (isotropic stability)
# Task:   V101 review of Sec. 3.3 (claim of V10 not derived); found by code/cosmo/flrw_vacua.mpl, section 6
# Method: Constant rates H = h, Hw = w, y = s. The axial equation (3.14) with s <> 0 gives
#         s^2 = 3w^2 - h^2 - (Mp^2 + g3)/(2 g1); inserted into the vector equation (3.13) this leaves one
#         polynomial curve P(h, w) = 0, and the constraint (3.8) gives lambda along it. Points with s^2 > 0 are
#         vacua. Each is verified by inserting (h, w, s, lambda) into all four field equations (3.8)-(3.11).
#         End points: s -> 0 with w = h is torsion-free de Sitter space at lambda_ax; s -> 0 with w <> h lies on
#         the vector branch (A or B). Isotropic stability: the equations (3.9)-(3.11) are written as a first-order
#         system for (H, Hw, Hw', y, y'), linearised at the vacuum; the eigenvalue -3H that belongs to the
#         constraint (3.8) (dE_n/dt = -3H E_n on solutions of the other equations) is discarded.
# Run:    cd code/cosmo && maple -q mixed_vacua.mpl > mixed_vacua.out
interface(quiet = true):
with(LinearAlgebra):

brk := (Hwd + h*w)^2 - (sd + h*s)^2 - w^4 + 6*w^2*s^2 - s^4:
En := g1*brk + Mp^2*(w^2 - s^2 - lambda/3) - g3/4*(h^2 - w^2 + 4*s^2):
Ea := -g1*brk + Mp^2*(2*Hwd + 2*h*w + w^2 - s^2 - lambda) - g3/4*(2*hd + 3*h^2 - 2*Hwd - 2*h*w - w^2 + 4*s^2):
EU := g1*(Hwdd + 3*h*Hwd + (hd + 2*h^2)*w - 2*w^3 + 6*w*s^2) + (Mp^2 + g3/4)*(w - h):
EW := g1*(sdd + 3*h*sd + (hd + 2*h^2)*s - 6*w^2*s + 2*s^3) + (Mp^2 + g3)*s:
static := {Hwd = 0, Hwdd = 0, sd = 0, sdd = 0, hd = 0}:

s2 := 3*w^2 - h^2 - (Mp^2 + g3)/(2*g1):
Pm := 64*g1*w^3 - 16*g1*h^2*w - (8*Mp^2 + 11*g3)*w - (4*Mp^2 + g3)*h:     # from flrw_vacua.mpl, section 6
lam_of := solve(eval(eval(En, static), s = sqrt(s2)), lambda):
printf("Mixed curve: %a = 0\nlambda along it: %a\n", Pm, simplify(lam_of));

# isotropic linearisation: state z = (h, w, Hwd, s, sd); solve Ea for hd, EU for Hwdd, EW for sdd
sol := solve({Ea = 0, EU = 0, EW = 0}, {hd, Hwdd, sdd}):
F := [eval(hd, sol), Hwd, eval(Hwdd, sol), sd, eval(sdd, sol)]:
Z := [h, w, Hwd, s, sd]:
J := Matrix(5, 5, (i, j) -> diff(F[i], Z[j])):
Exps := proc(pt, cpl)   # exponents at a vacuum pt = {h=.., w=.., s=.., lambda=..}
  local Jn, ev;
  Jn := evalf(eval(J, pt union cpl union {Hwd = 0, sd = 0}));
  ev := Eigenvalues(Jn);
  return [seq(ev[i], i = 1..5)];
end proc:

for G in [[7/3, 5/7], [7/3, 3]] do
  cpl := {g1 = G[1], g3 = G[2], Mp = 1}:
  lc := evalf(eval(3*(4*Mp^2 + g3)/(16*g1), cpl)):
  lk := evalf(eval(3*(4*Mp^2 + g3)^2/(64*Mp^2*g1), cpl)):
  lax := evalf(eval(3*(Mp^2 + g3)/(4*g1), cpl)):
  printf("\n=== g1 = %a, g3 = %a:  lambda_c = %.4f, lambda_kappa = %.4f, lambda_ax = %.4f\n", G[1], G[2], lc, lk, lax);
  printf("%9s %9s %9s %9s %9s | %s\n", "Hw", "H", "y", "lambda", "resid", "isotropic exponents (constraint mode -3H removed)");
  for wv from -2 by 0.02 to 2 do
    for hv in [fsolve(eval(Pm, cpl union {w = wv}), h)] do
      sq := evalf(eval(s2, cpl union {w = wv, h = hv}));
      if sq > 1e-10 and hv > 0 then
        sv := sqrt(sq); lv := evalf(eval(lam_of, cpl union {w = wv, h = hv}));
        pt := {h = hv, w = wv, s = sv, lambda = lv};
        res := max(seq(abs(evalf(eval(eval(E, static), pt union cpl))), E in [En, Ea, EU, EW]));
        ev := Exps(pt, cpl);
        # discard the constraint mode -3H
        k := 0; best := infinity;
        for i from 1 to 5 do if abs(ev[i] + 3*hv) < best then best := abs(ev[i] + 3*hv); k := i end if end do;
        ev := [seq(`if`(i = k, NULL, ev[i]), i = 1..5)];
        if irem(round(wv*100), 10) = 0 or sq < 0.002 then
          printf("%9.4f %9.4f %9.4f %9.4f %9.1e | %s  max Re = %.4f\n", wv, hv, sv, lv, res,
                 convert(map(z -> evalf[4](z), ev), string), max(seq(Re(z), z in ev)));
        end if;
      end if;
    end do;
  end do;
  # end points: (i) torsion-free de Sitter at lambda_ax: w = h, s = 0, Qc/s = 0
  hax := evalf(eval(sqrt((Mp^2 + g3)/(4*g1)), cpl));
  printf("   end point (i): torsion-free de Sitter, H = Hw = %.4f, lambda = 3H^2 = %.4f (= lambda_ax)\n", hax, 3*hax^2);
  # (ii) on the vector branch: s = 0, w <> h, Qc/s = 0 and the quadratic (3.15)
  ep := [fsolve(eval({Mp^2 + g3 + 2*g1*(h^2 - 3*w^2), 8*g1*w^2 + 8*g1*h*w - (4*Mp^2 + g3)}, cpl), {h = 0..5, w = -5..5})];
  for p in ep do
    printf("   end point (ii): vector branch, H = %.4f, Hw = %.4f (%s), lambda = %.4f\n", eval(h, p), eval(w, p),
           `if`(eval(w, p) > 0, "vacuum B", "vacuum A"), evalf(eval(lam_of, cpl union p)));
  end do;
end do;

# reference exponents on B and torsion-free de Sitter (isotropic), to compare with Sec. 4.3
cpl := {g1 = 7/3, g3 = 5/7, Mp = 1}:
kap := (3*(4*Mp^2 + g3)^2 - 64*Mp^2*g1*lambda)/(48*g1*g3):
for lv in [0, 0.2, 0.35] do
  hv := evalf(sqrt(eval(kap, cpl union {lambda = lv})));
  wB := max(fsolve(eval(8*g1*w^2 + 8*g1*hv*w - (4*Mp^2 + g3), cpl), w));
  printf("\nB at lambda = %.2f: H = %.4f, Hw = %.4f, exponents %s\n", lv, hv, wB,
         convert(map(z -> evalf[4](z), Exps({h = hv, w = wB, s = 0, lambda = lv}, cpl)), string));
end do;
for lv in [0.40, 0.50, 0.60] do
  hv := evalf(sqrt(lv/3));
  printf("torsion-free dS at lambda = %.2f: H = %.4f, exponents %s\n", lv, hv,
         convert(map(z -> evalf[4](z), Exps({h = hv, w = hv, s = 0, lambda = lv}, cpl)), string));
end do;
quit;
