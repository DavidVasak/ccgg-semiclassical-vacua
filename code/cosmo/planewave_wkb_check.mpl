# === CCGG semiclassical vacua, draft V12 ===
# code/cosmo/planewave_wkb_check.mpl
# Is the frozen-wavenumber (WKB) dispersion relation of the plane-wave sectors reliable at large p?
# Paper:  Sec. 4.5 (perturbations that vary in space), method check
# Task:   programme step A3 (plane waves; check of the method after the gauge discrepancy in helicity 0)
# Method: planewave_hel{0,1,2}.mpl replace d/dt by sigma with the physical wavenumber p = k/a held fixed. The exact
#         equations are sum_n c_n(p(t)) D^n Y = 0 with p(t) = k exp(-H t). For Y_j = c_j(t) exp(int sigma dt) the
#         operator D^n gives sigma^n + n sigma^(n-1) rho_j + n(n-1)/2 sigma^(n-2) dsigma/dt + ..., where
#         rho_j = (dc_j/dt)/c_j = O(H) and dsigma/dt = -m H sigma for sigma ~ p^m. The frozen relation
#         det M(sigma, p) = 0 keeps only the first term. Its large-p roots are reliable only if the leading
#         asymptotic polynomial does not change when the neglected terms are added:
#           M_ij -> M_ij + r_j H dM_ij/dsigma - (m/2) H sigma d^2M_ij/dsigma^2
#         with arbitrary numbers r_j of order one. If it changes, the frozen roots on that scaling are not
#         determined at leading order, and the exact time dependence has to be kept.
#         Scalings: sigma = s p (m = 1) and sigma = u p^2 (m = 2). Sample couplings g1 = 7/3, g3 = 5/7, Mp = 1;
#         torsion-free de Sitter with H symbolic.
# Run:    cd code/cosmo && maple -q planewave_wkb_check.mpl > planewave_wkb_check.out
#         (after planewave_hel0.mpl, planewave_hel1.mpl, planewave_hel2.mpl, which write the *_M.m files)
with(LinearAlgebra):
smp := {g1 = 7/3, g3 = 5/7, Mp = 1}:
rr := [1/3, -2/5, 3/7, -1/2, 2/3, -3/4, 1, -1/5, 4/9, -5/6, 1/7, 2, -3/8, 5/9]:

Blocks := proc(M)
  local n, lab, i, j, changed, NZ, l;
  n := RowDimension(M);
  NZ := Matrix(n, n, (i, j) -> evalb(normal(M[i, j]) <> 0 or normal(M[j, i]) <> 0));
  lab := Array(1..n, i -> i); changed := true;
  while changed do
    changed := false;
    for i from 1 to n do for j from 1 to n do
      if NZ[i, j] and lab[i] <> lab[j] then lab[i] := min(lab[i], lab[j]); lab[j] := lab[i]; changed := true end if;
    end do end do;
  end do;
  return [seq([seq(`if`(lab[i] = l, i, NULL), i = 1..n)], l in {seq(lab[i], i = 1..n)})];
end proc:

# leading coefficient in p of Q(sigma = s p^m, p), made monic in its variable
Lead := proc(Q, m, v) local k, Qr, L;
  k := ldegree(expand(Q), p); Qr := normal(Q/p^k);
  L := lcoeff(expand(eval(Qr, sigma = v*p^m)), p);
  return factor(L/lcoeff(L, v));
end proc:

Check := proc(M, label) local n, Mf, Q0, m, Mpt, Q1, L0, L1, same, i, j;
  n := RowDimension(M);
  Mf := map(e -> normal(eval(e, smp)), M);
  Q0 := numer(normal(Determinant(Mf)));
  for m in [1, 2] do
    Mpt := Matrix(n, n, (i, j) -> Mf[i, j] + rr[j]*H*diff(Mf[i, j], sigma) - m/2*H*sigma*diff(Mf[i, j], sigma, sigma));
    Q1 := numer(normal(Determinant(Mpt)));
    L0 := Lead(Q0, m, `if`(m = 1, s, u)); L1 := Lead(Q1, m, `if`(m = 1, s, u));
    same := evalb(normal(L0 - L1) = 0);
    printf("%s, sigma = %s:\n   frozen     %a\n   corrected  %a\n   -> %s\n", label, `if`(m = 1, "s p", "u p^2"),
           L0, L1, `if`(same, "unchanged (reliable)", "CHANGED (frozen roots on this scaling not reliable)"));
  end do;
end proc:

# helicity 2
read "planewave_hel2_M.m":
for key in [indices(MSAVE, nolist)] do
  if StringTools:-Search("de Sitter", key) > 0 then
    for b in Blocks(MSAVE[key]) do Check(MSAVE[key][b, b], sprintf("helicity 2, %a", map(i -> fns[i], b))) end do;
  end if;
end do:

# helicity 1 (the four blocks have equal determinants; block 1)
read "planewave_hel1_M.m":
b := Blocks(M1)[1]:
Check(M1[b, b], sprintf("\nhelicity 1, %a", map(i -> fns[i], b))):

# helicity 0, both complete gauges, even and odd block
read "planewave_hel0.m":
for gauge in ["longitudinal", "flat"] do
  Bl := Blocks(MdS[gauge]);
  for b in [Bl[1], Bl[3]] do
    Check(MdS[gauge][b, b], sprintf("\nhelicity 0, %s gauge, %a", gauge, map(i -> FN[gauge][i], b)));
  end do;
end do:
quit;
