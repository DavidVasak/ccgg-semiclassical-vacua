# === CCGG semiclassical vacua, draft V12 ===
# code/cosmo/graviton_content.mpl
# Content of the massless graviton multiplet (spin 2, exponents 0 and -3H) on torsion-free de Sitter space and on B
# Paper:  Sec. 4.1 (graviton), Table spincontent
# Task:   V11 review item 4 (author, 9 Dec 2026: which spin-2 component is the graviton?)
# Method: Background e = diag(1, a, a, a), a = exp(H t), Levi-Civita connection omega_{0bk} = H delta_bk in frame
#         components, lambda = 3 H^2. Perturbations in the frame of the background,
#           e^i_mu = (delta^i_k + h^i_k) ebar^k_mu,  omega_{ij mu} = (omegabar_{ijk} + w_{ijk}) ebar^k_mu,
#         restricted to ONE component of each spin multiplet (blocks of different spin and of different
#         magnetic quantum number do not couple at quadratic order on an isotropic background):
#           spin 2 ("xy" component): h_12 = h_21 = s, w_{0(12)} = p (symmetric boost part),
#                                    W_(12) = q (symmetric part of the rotation part w_{bca} = eps_bcd W_da);
#           spin 1 ("z" component):  w_{0[12]} = u, W_[12] = v, multipliers w_{030} = m1, w_{120} = m2.
#         The Lagrangian density of ../_maple/ccgg_core.mpl is expanded to second order in the amplitude; the
#         Euler-Lagrange equations of the quadratic Lagrangian are solved by exp(sigma t). The multipliers enter
#         algebraically and are eliminated. The characteristic polynomial is factorised into factors
#         sigma^2 + 3 H sigma + m^2, which gives the effective squared masses m^2(H) in closed form.
#         Check: at H = 0 the masses must be those of Eq. (spectrum).
# Run:    cd code/cosmo && maple -q ds_aniso_masses.mpl > ds_aniso_masses.out
read "../_maple/ccgg_core.mpl":
eps3 := (i, j, k) -> (i - j)*(j - k)*(k - i)/2:
X := [t, x1, x2, x3]:

# frame components of the connection perturbation: wf[i,j,k] = w_{ijk} (lower Lorentz, frame index k)
Pert := proc(hm, wf, Wb)
  local e, om, ebar, i, j, k, mu, ol;
  ebar := Matrix(4, 4, [[1, 0, 0, 0], [0, a(t), 0, 0], [0, 0, a(t), 0], [0, 0, 0, a(t)]]);
  e := (Matrix(4, 4, shape = identity) + ep*hm) . ebar;
  # background frame connection omegabar_{0bk} = H delta_bk, antisymmetric in the first two indices
  ol := Array(1..4, 1..4, 1..4, fill = 0);
  for i from 1 to 4 do for j from 1 to 4 do for k from 1 to 4 do
    ol[i, j, k] := ep*wf[i, j, k];
  end do end do end do;
  for k from 2 to 4 do ol[1, k, k] := ol[1, k, k] + Wb; ol[k, 1, k] := ol[k, 1, k] - Wb end do;
  # omega_{ij mu} = ol_{ijk} ebar^k_mu, then raise the first index with eta
  om := Array(1..4, 1..4, 1..4, (i, j, mu) -> ETA[i, i]*add(ol[i, j, k]*ebar[k, mu], k = 1..4));
  return e, om;
end proc:

Quadratic := proc(e, om, bg)
  local L, L2;
  L := LagrangianDensity(e, om, X);
  L := simplify(eval(eval(L, a = (t -> exp(H*t))), bg));
  L2 := simplify(coeff(series(L, ep, 3), ep, 2));
  printf("   linear term (must vanish on the background): %a\n",
         simplify(coeff(series(L, ep, 3), ep, 1)));
  return L2;
end proc:

Spectrum := proc(L2, fs::list, mult::list)
  local EL, eqs, sub, M, i, j, P, fac;
  EL := EulerLagrange(L2, t, map(f -> f(t), fs));
  sub := {seq(fs[i] = unapply(c[i]*exp(sigma*t), t), i = 1..nops(fs))};
  eqs := [seq(simplify(eval(EL[i], sub)/exp(sigma*t)*exp(-3*H*t)), i = 1..nops(fs))];
  M := Matrix(nops(fs), nops(fs), (i, j) -> coeff(expand(eqs[i]), c[j]));
  P := factor(LinearAlgebra:-Determinant(M));
  return P, M;
end proc:


# spin-2 block, xy component: s = h_12 (shear), p = symmetric boost part w_{0(12)}, q = symmetric part of the
# rotation matrix Pi_(12) (w_{bca} = eps_bcd Pi_da)
hm := Matrix(4, 4, fill = 0): hm[2, 3] := s(t): hm[3, 2] := s(t):
wf := Array(1..4, 1..4, 1..4, fill = 0):
wf[1, 2, 3] := p(t): wf[1, 3, 2] := p(t): wf[2, 1, 3] := -p(t): wf[3, 1, 2] := -p(t):
for b from 2 to 4 do for c2 from 2 to 4 do for aa from 2 to 4 do
  Wda := proc(d, a2) if {d, a2} = {1, 2} then q(t) else 0 end if end proc;
  val := add(eps3(b - 1, c2 - 1, d)*Wda(d, aa - 1), d = 1..3);
  if val <> 0 then wf[b, c2, aa] := wf[b, c2, aa] + val end if;
end do end do end do:
for bgc in [[H, {lambda = 3*H^2}, "torsion-free de Sitter"]] do
  e2, om2 := Pert(hm, wf, bgc[1]):
  L2s := Quadratic(e2, om2, bgc[2]):
  P2, M2 := Spectrum(L2s, [s, p, q], []):
  printf("%s: det = %a\n", bgc[3], P2);
  for sg in [0, -3*H] do
    ns := LinearAlgebra:-NullSpace(simplify(eval(M2, sigma = sg)));
    printf("  sigma = %a: null vectors (s, p, q) = %a\n", sg, map(v -> simplify(convert(v, list)), ns));
  end do;
  printf("  the torsion of a pure metric shear s exp(sigma t) vanishes if the boost part is p = ... :\n");
end do:
# torsion-free condition directly: torsion of the perturbed configuration at first order
e2, om2 := Pert(hm, wf, H):
Sx, Rx := FieldStrengths(e2, om2, X):
S1 := map(z -> simplify(coeff(series(eval(z, a = (t -> exp(H*t))), ep, 2), ep, 1)), convert(Sx, list)):
printf("  first-order torsion components (non-zero ones): %a\n", select(z -> z <> 0, {op(S1)}));
quit;
