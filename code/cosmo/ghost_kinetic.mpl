# === CCGG semiclassical vacua, draft V12 ===
# code/cosmo/ghost_kinetic.mpl
# Signature of the reduced kinetic matrix of the homogeneous perturbations, per spin sector, on vacuum B,
# vacuum A and torsion-free de Sitter space, in closed form
# Paper:  Sec. 4.4 (paragraph "Ghosts that do not oscillate", Eqs. kindS, kinB), App. D (paragraph "Reduced
#         kinetic matrix")
# Task:   V12-R-M2 (referee report on V11, major comment 2: ghost claim through the overdamped region)
# Method: A ghost is a degree of freedom whose kinetic term has the wrong sign. For the homogeneous
#         perturbations the quadratic Lagrangian is a^3 (1/2 X'AX' + X'BX + 1/2 XCX + multiplier terms).
#         Multipliers mu (components without time derivatives) enter algebraically,
#         l = ... + mu.(E X' + F X) + 1/2 mu.D mu, and are eliminated by their own equations. Inserting
#         mu = -D^{-1}(E X' + F X) gives the reduced kinetic matrix A_r = A - E^T D^{-1} E (Schur complement of
#         the Hessian in velocities and multipliers). The number of negative eigenvalues of A_r is the number of
#         ghost directions; it is unchanged by constant or time-dependent linear redefinitions of X (Sylvester)
#         and can change only where A_r or its inverse is singular (zeros of det A_r, zeros of det D). Unlike the
#         energy sign (Krein signature, Table ghosts), it is
#         defined also where a multiplet decays without oscillating (0 < m^2 < 9H^2/4).
#         Spin 2 and spin 1: one component of each multiplet, perturbations of vierbein and connection exactly as
#         in ds_aniso_masses.mpl (spin 2: s = h_12, p = w_0(12), q = W_(12); spin 1: u = w_0[12],
#         v = W_[12], multipliers m1 = w_030, m2 = w_120), Lagrangian density of ../_maple/ccgg_core.mpl.
#         Spin 0: reduced FLRW action int n a^3 L dt of Eq. (Lred), perturbed by n = 1 + nu, Hw = W + w,
#         y = z, and a = background (time gauge: a time shift changes da/a by H xi, so da = 0 fixes it; the
#         a-equation follows from the others by the Noether identity for H != 0). nu is the multiplier.
#         Backgrounds: torsion-free de Sitter (Hw = H, lambda = 3H^2, g1 free) and the torsionful vacua A, B
#         (rates H, W = Hw, lambda from H^2 = kappa, g1 = (4Mp^2 + g3)/(8 W (W + H)), Eq. (Pc) with y = 0); on B,
#         r = W/H runs over (0, 1) from lambda -> -infinity to lambda_c, on A W < -H/2.
#         Check: at the points of Table ghosts the sign count must agree with the negative-energy multiplets.
# Run:    cd code/cosmo && maple -q ghost_kinetic.mpl > ghost_kinetic.out
read "../_maple/ccgg_core.mpl":
eps3 := (i, j, k) -> (i - j)*(j - k)*(k - i)/2:
X := [t, x1, x2, x3]:

Pert := proc(hm, wf, Wb)
  local e, om, ebar, i, j, k, ol;
  ebar := Matrix(4, 4, [[1, 0, 0, 0], [0, a(t), 0, 0], [0, 0, a(t), 0], [0, 0, 0, a(t)]]);
  e := (Matrix(4, 4, shape = identity) + ep*hm) . ebar;
  ol := Array(1..4, 1..4, 1..4, fill = 0);
  for i from 1 to 4 do for j from 1 to 4 do for k from 1 to 4 do
    ol[i, j, k] := ep*wf[i, j, k];
  end do end do end do;
  for k from 2 to 4 do ol[1, k, k] := ol[1, k, k] + Wb; ol[k, 1, k] := ol[k, 1, k] - Wb end do;
  om := Array(1..4, 1..4, 1..4, (i, j, mu) -> ETA[i, i]*add(ol[i, j, k]*ebar[k, mu], k = 1..4));
  return e, om;
end proc:

Quadratic := proc(e, om, bg)
  local L;
  L := LagrangianDensity(e, om, X);
  L := simplify(eval(eval(L, a = (t -> exp(H*t))), bg));
  return simplify(coeff(series(L, ep, 3), ep, 2));
end proc:

# reduced kinetic matrix: l = L2/a^3 with fields fs (dynamical) and ms (multipliers)
Kinetic := proc(L2, fs::list, ms::list)
  local l, sub, V, M, A, E, D, Ar, k;
  l := simplify(L2*exp(-3*H*t));
  sub := [seq(diff(fs[k](t), t) = V[k], k = 1..nops(fs)), seq(diff(ms[k](t), t) = Vm[k], k = 1..nops(ms)),
          seq(fs[k](t) = Q[k], k = 1..nops(fs)), seq(ms[k](t) = M[k], k = 1..nops(ms))];
  l := subs(op(sub), l);
  if has(l, t) then printf("   WARNING: coefficients depend on t\n") end if;
  if nops(ms) > 0 and has(l, [seq(Vm[k], k = 1..nops(ms))]) then printf("   WARNING: multiplier velocities\n") end if;
  A := Matrix(nops(fs), nops(fs), (i, j) -> diff(l, V[i], V[j]));
  if nops(ms) = 0 then return simplify(A) end if;
  E := Matrix(nops(ms), nops(fs), (i, j) -> diff(l, M[i], V[j]));
  D := Matrix(nops(ms), nops(ms), (i, j) -> diff(l, M[i], M[j]));
  printf("   multiplier block D = %a, det D = %a\n", simplify(D), factor(Determinant(D)));
  Ar := simplify(A - Transpose(E) . MatrixInverse(D) . E);
  return Ar;
end proc:

# ---------------------------------------------------------------- perturbations of one component per spin
# spin 2
hm2 := Matrix(4, 4, fill = 0): hm2[2, 3] := s(t): hm2[3, 2] := s(t):
wf2 := Array(1..4, 1..4, 1..4, fill = 0):
wf2[1, 2, 3] := p(t): wf2[1, 3, 2] := p(t): wf2[2, 1, 3] := -p(t): wf2[3, 1, 2] := -p(t):
for b from 2 to 4 do for c2 from 2 to 4 do for aa from 2 to 4 do
  Wda := proc(d, a2) if {d, a2} = {1, 2} then q(t) else 0 end if end proc;
  val := add(eps3(b - 1, c2 - 1, d)*Wda(d, aa - 1), d = 1..3);
  if val <> 0 then wf2[b, c2, aa] := wf2[b, c2, aa] + val end if;
end do end do end do:
# spin 1
hm1 := Matrix(4, 4, fill = 0):
wf1 := Array(1..4, 1..4, 1..4, fill = 0):
wf1[1, 2, 3] := u(t): wf1[1, 3, 2] := -u(t): wf1[2, 1, 3] := -u(t): wf1[3, 1, 2] := u(t):
for b from 2 to 4 do for c2 from 2 to 4 do for aa from 2 to 4 do
  Wda := proc(d, a2) if [d, a2] = [1, 2] then v(t) elif [d, a2] = [2, 1] then -v(t) else 0 end if end proc;
  val := add(eps3(b - 1, c2 - 1, d)*Wda(d, aa - 1), d = 1..3);
  if val <> 0 then wf1[b, c2, aa] := wf1[b, c2, aa] + val end if;
end do end do end do:
wf1[1, 4, 1] := m1(t): wf1[4, 1, 1] := -m1(t):
wf1[2, 3, 1] := m2(t): wf1[3, 2, 1] := -m2(t):

# ---------------------------------------------------------------- backgrounds
kap := (3*(4*Mp^2 + g3)^2 - 64*Mp^2*g1*lambda)/(48*g1*g3):
bgB := {lambda = solve(H^2 - kap, lambda)}:
g1W := (4*Mp^2 + g3)/(8*W*(W + H)):

printf("=== Torsion-free de Sitter space (Hw = H, lambda = 3 H^2) ===\n");
L2 := Quadratic(Pert(hm2, wf2, H), {lambda = 3*H^2}):
A2dS := Kinetic(L2, [s, p, q], []):
printf("spin 2: A = %a\n", A2dS);
L1 := Quadratic(Pert(hm1, wf1, H), {lambda = 3*H^2}):
A1dS := Kinetic(L1, [u, v], [m1, m2]):
printf("spin 1: A_r = %a\n   det A_r = %a\n", A1dS, factor(Determinant(A1dS)));

printf("\n=== Torsionful vacua A and B (rates H, W; g1 from Eq. (Pc) with y = 0) ===\n");
L2 := simplify(eval(Quadratic(Pert(hm2, wf2, W), bgB), g1 = g1W)):
A2B := Kinetic(L2, [s, p, q], []):
printf("spin 2: A = %a\n", A2B);
L1 := simplify(eval(Quadratic(Pert(hm1, wf1, W), bgB), g1 = g1W)):
A1B := Kinetic(L1, [u, v], [m1, m2]):
printf("spin 1: A_r = %a\n   det A_r = %a\n", A1B, factor(Determinant(A1B)));

# ---------------------------------------------------------------- spin 0 from the reduced action (Lred)
Hr := diff(aa0(t), t)/(nn(t)*aa0(t)):
Lr := 3*(-g1*((diff(Hw0(t), t)/nn(t) + Hr*Hw0(t))^2 - (diff(yy(t), t)/nn(t) + Hr*yy(t))^2
        + Hw0(t)^4 - 6*Hw0(t)^2*yy(t)^2 + yy(t)^4)
      + Mp^2*(diff(Hw0(t), t)/nn(t) + Hr*Hw0(t) + Hw0(t)^2 - yy(t)^2 - lambda/3)
      + g3/4*(Hr - Hw0(t))^2 - g3*yy(t)^2):
Act := nn(t)*aa0(t)^3*Lr:
Spin0 := proc(Wb, bg, g1sub)
  local L, L2s;
  L := eval(Act, {aa0 = (t -> exp(H*t)), nn = (t -> 1 + ep*nu(t)), Hw0 = (t -> Wb + ep*w(t)),
                  yy = (t -> ep*z(t))});
  L := eval(L, bg);
  L := eval(L, g1sub);
  printf("   linear term (must vanish up to a total derivative): %a\n",
         simplify(coeff(series(L, ep, 2), ep, 1)));
  L2s := simplify(coeff(series(L, ep, 3), ep, 2));
  return L2s;
end proc:
printf("\n=== Spin 0 (0+: w with multiplier nu; 0-: z) ===\n");
L0dS := Spin0(H, {lambda = 3*H^2}, {}):
A0dS := Kinetic(L0dS, [w, z], [nu]):
printf("de Sitter: A_r = %a\n", A0dS);
L0B := Spin0(W, bgB, {g1 = g1W}):
A0B := Kinetic(L0B, [w, z], [nu]):
printf("A/B: A_r = %a\n", A0B);

# ---------------------------------------------------------------- sign analysis
printf("\n=== Sign analysis ===\n");
# torsion-free de Sitter: g1 > 0, H > 0, g3 > 0 free
printf("de Sitter, spin 2 eigenvalue signs: %a\n", map(factor, Eigenvalues(A2dS)));
printf("de Sitter, spin 1 eigenvalues: %a\n", map(simplify, Eigenvalues(A1dS)));
# B: W = r H, 0 < r < 1
rB := proc(Mx) simplify(eval(Mx, W = r*H)) end proc:
printf("B, spin 2 (W = r H): %a\n   eigenvalues %a\n", rB(A2B), map(factor, Eigenvalues(rB(A2B))));
printf("B, spin 1 (W = r H): A_r = %a\n   det = %a\n   trace = %a\n", rB(A1B), factor(Determinant(rB(A1B))),
       factor(Trace(rB(A1B))));
printf("B, spin 0 (W = r H): A_r = %a\n", rB(A0B));
printf("de Sitter, spin 0: A_r = %a\n", A0dS);

# numerical check at the points of Table ghosts (g1 = 7/3, g3 = 5/7, Mp = 1)
smp := {g3 = 5/7, Mp = 1}:
printf("\nNumerical check (g1 = 7/3, g3 = 5/7):\n");
for lv in [0.40, 0.45, 0.50] do
  vals := smp union {g1 = 7/3, H = sqrt(lv/3)};
  printf("  dS lambda = %.2f: spin 2 eig %a, spin 1 eig %a, spin 0 diag %a\n", lv,
         evalf(Eigenvalues(eval(A2dS, vals)), 6), evalf(Eigenvalues(eval(A1dS, vals)), 6),
         evalf(eval(A0dS, vals), 6));
end do:
for lv in [0, 0.20, 0.35, 0.37] do
  Hv := evalf(sqrt(eval(kap, smp union {g1 = 7/3, lambda = lv})));
  Wv := evalf(-Hv/2 + sqrt(Hv^2/4 + (4 + 5/7)/(8*7/3)));
  vals := smp union {H = Hv, W = Wv};
  printf("  B lambda = %.2f (H = %.4f, W = %.4f): spin 2 eig %a, spin 1 eig %a, spin 0 diag %a\n", lv, Hv, Wv,
         evalf(Eigenvalues(eval(A2B, vals)), 6), evalf(Eigenvalues(eval(A1B, vals)), 6), evalf(eval(A0B, vals), 6));
end do:
quit;
