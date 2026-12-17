# === CCGG semiclassical vacua, draft V12 ===
# code/cosmo/planewave_exact.mpl
# Plane waves on torsion-free de Sitter space and on vacuum B with the exact time dependence: reduction of the
# Euler-Lagrange equations of each helicity block to an explicit first-order system in time
# Paper:  Sec. 4.5 (perturbations that vary in space), method in the methods appendix
# Task:   programme step A3 (stability at all wavelengths; replaces the frozen-p dispersion relation, see
#         planewave_wkb_check.mpl)
# Method: The Euler-Lagrange equations of planewave_hel{0,1,2}.mpl (saved there as ELSAVE) are
#           sum_j [A2_ij Y_j'' + A1_ij Y_j' + A0_ij Y_j] = 0,     ' = d/dt,
#         after division by a^3 with comoving k = H x a, where x = p/H = k/(aH) is the physical wavenumber in
#         Hubble units. The coefficients depend on t only through x(t), dx/dt = -H x (checked: no t remains).
#         First-order form z = (Y, Y'): E z' = F z with E = diag(1, A2), F = [[0, 1], [-A0, -A1]]. E is singular
#         (Lagrange multipliers). Shuffle algorithm: for the left null vectors w of E the combinations w F z = 0
#         are constraints; they replace the dependent rows of E and are differentiated in time,
#         (wF) z' = -(d(wF)/dt) z, until E is invertible. The constraints C z = 0 collected on the way restrict
#         the initial data; the number of free data, 2n - rank C, must equal the degree in sigma of the frozen
#         determinant det(A2 sigma^2 + A1 sigma + A0) (check printed).
#         Rational background values (exact arithmetic in x), sample couplings g1 = 7/3, g3 = 5/7, Mp = 1:
#           torsion-free de Sitter H = 3/8 (lambda = 27/64 = 0.42) and H = 2/5 (lambda = 0.48), inside the window
#           (lambda_c, lambda_ax) = (0.379, 0.551);
#           vacuum B with W (W + H) = 99/392 from g1 = (4 + g3)/(8 W (W + H)): W = 1/3, H = 499/1176 (lambda 0.35);
#           W = 1/4, H = 149/196 (lambda 0.13); W = 2/9, H = 6451/7056 (lambda 0.00).
#         Output per block: planewave_exact_<tag>.txt with E, F, C as rational functions of x (read by
#         planewave_exact.py, which integrates z' = E^-1 F z from x >> 1 to x << 1).
# Run:    cd code/cosmo && maple -q planewave_exact.mpl > planewave_exact.out
#         (after planewave_hel0.mpl, planewave_hel1.mpl, planewave_hel2.mpl)
with(LinearAlgebra):
Normalizer := normal:
cpl := {g1 = 7/3, g3 = 5/7, Mp = 1}:
dSpars := [[3/8, "dS_H0.375"], [2/5, "dS_H0.400"]]:
Bpars := [[1/3, 499/1176, "B_W0.333"], [1/4, 149/196, "B_W0.250"], [2/9, 6451/7056, "B_W0.222"]]:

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

# coefficient matrices A2, A1, A0 (functions of x) of the block equations; vals: numerical background values
Coefficients := proc(EL, fl, blk, vals) local n, A2, A1, A0, i, j, e, c, d0, d1, d2, sb, k;
  n := nops(blk);
  A2 := Matrix(n, n); A1 := Matrix(n, n); A0 := Matrix(n, n);
  sb := [seq(diff(fl[blk[j]](t), t, t) = d2[j], j = 1..n), seq(diff(fl[blk[j]](t), t) = d1[j], j = 1..n),
         seq(fl[blk[j]](t) = d0[j], j = 1..n)];
  for i from 1 to n do
    e := expand(subs(sb, convert(EL[blk[i]], diff)));
    if has(e, map(f -> f(t), fl)) then error "equation %1 couples to functions outside the block", blk[i] end if;
    for j from 1 to n do for k in [[A2, d2], [A1, d1], [A0, d0]] do
      c := simplify(eval(coeff(e, k[2][j])*exp(-3*H*t), kk = H*x*exp(H*t)));
      c := normal(eval(c, vals));
      if has(c, t) then error "coefficient (%1, %2) depends on t: %3", i, j, c end if;
      k[1][i, j] := c;
    end do end do;
  end do;
  return A2, A1, A0;
end proc:

# shuffle algorithm; Hn: numerical H (d/dt = -Hn x d/dx on coefficients)
Shuffle := proc(A2, A1, A0, Hn) local n, E, F, C, it, Wl, WF, keep, k, dWF, r;
  n := RowDimension(A2);
  E := <<IdentityMatrix(n) | ZeroMatrix(n)>, <ZeroMatrix(n) | A2>>;
  F := <<ZeroMatrix(n) | IdentityMatrix(n)>, <-A0 | -A1>>;
  C := Matrix(0, 2*n);
  for it from 1 to 12 do
    Wl := NullSpace(Transpose(E));
    if nops(Wl) = 0 then return E, F, C, it - 1 end if;
    WF := map(normal, Matrix([seq(convert(Transpose(w) . F, list), w in Wl)]));
    if Rank(WF) < nops(Wl) then error "dependent equations (residual gauge freedom?) at step %1", it end if;
    keep := []; r := 0;
    for k from 1 to RowDimension(E) do
      if Rank(E[[op(keep), k], 1..-1]) > r then keep := [op(keep), k]; r := r + 1 end if;
    end do;
    dWF := map(e -> normal(Hn*x*diff(e, x)), WF);            # -d(WF)/dt = +Hn x d(WF)/dx
    E := <E[keep, 1..-1], WF>; F := <F[keep, 1..-1], dWF>;
    C := <C, WF>;
  end do;
  error "no convergence of the shuffle algorithm";
end proc:

ToFile := proc(fname, E, F, C, n, d, Hn) local fd, i, j, wr;
  wr := e -> StringTools:-SubstituteAll(sprintf("%a", e), "^", "**");
  fd := fopen(fname, WRITE);
  fprintf(fd, "n %d\nfree %d\nH %s\nrowsC %d\n", n, d, wr(Hn), RowDimension(C));
  for i from 1 to 2*n do for j from 1 to 2*n do fprintf(fd, "E %d %d %s\n", i, j, wr(E[i, j])) end do end do;
  for i from 1 to 2*n do for j from 1 to 2*n do fprintf(fd, "F %d %d %s\n", i, j, wr(F[i, j])) end do end do;
  for i from 1 to RowDimension(C) do for j from 1 to 2*n do fprintf(fd, "C %d %d %s\n", i, j, wr(C[i, j])) end do end do;
  fclose(fd);
end proc:

Process := proc(EL, fl, blk, vals, Hn, tag) local A2, A1, A0, E, F, C, nit, n, Qf, dg, rC, dE, T1;
  T1 := time();
  n := nops(blk);
  A2, A1, A0 := Coefficients(EL, fl, blk, vals);
  Qf := numer(normal(Determinant(A2*sigma^2 + A1*sigma + A0)));
  dg := degree(Qf, sigma);
  E, F, C, nit := Shuffle(A2, A1, A0, Hn);
  rC := Rank(C);
  dE := factor(numer(normal(Determinant(E))));
  printf("%-28s %s: n = %d, shuffle steps %d, constraints %d, free data %d, frozen degree %d %s; det E = %a   (%.0f s)\n",
         tag, convert(map(i -> fl[i], blk), string), n, nit, rC, 2*n - rC, dg,
         `if`(2*n - rC = dg, "(agree)", "(DISAGREE)"), dE, time() - T1);
  ToFile(cat("planewave_exact_", tag, ".txt"), E, F, C, n, 2*n - rC, Hn);
  Asym(E, F, C, 2*n - rC, Hn, tag);
end proc:

# exact A = E^-1 F (rational in x), written as planewave_exact_<tag>_A.txt for the integration in natural variables
# z = (Y, Y'). Eigenvalues of A, or of A restricted to the constraint surface, at fixed x are NOT used: the
# constraint surface moves with x, and fixed-x eigenvalues then depend on how it is parametrised (tested on
# 9 Dec 2026: two parametrisations gave Re sigma = +1.7 H and +160 H for the same block at x = 100).
Asym := proc(E, F, C, d, Hn, tag) local A, fd, i, j, n2, wr;
  wr := e -> StringTools:-SubstituteAll(sprintf("%a", e), "^", "**");
  A := map(normal, LinearSolve(E, F));
  n2 := RowDimension(A);
  fd := fopen(cat("planewave_exact_", tag, "_A.txt"), WRITE);
  for i from 1 to n2 do for j from 1 to n2 do fprintf(fd, "A %d %d %s\n", i, j, wr(A[i, j])) end do end do;
  fclose(fd);
end proc:

Run := proc(ELt, Mt, fl, keyS, keyB, blocknos, name) local blks, b, pr, Bb;
  blks := Blocks(Mt[1]);
  for b in blocknos do
    for pr in dSpars do
      Process(ELt[keyS], fl, blks[b], cpl union {H = pr[1]}, pr[1], cat(name, "_b", b, "_", pr[2]));
    end do;
  end do;
  Bb := Blocks(Mt[2]);
  for b in blocknos do
    for pr in Bpars do
      Process(ELt[keyB], fl, Bb[b], cpl union {W = pr[1], H = pr[2]}, pr[2], cat(name, "_b", b, "_", pr[3]));
    end do;
  end do;
end proc:

read "planewave_hel2_M.m":
Run(ELSAVE, [MSAVE["torsion-free de Sitter"], MSAVE["vacuum B"]], fns, "torsion-free de Sitter", "vacuum B", [1], "hel2"):
read "planewave_hel1_M.m":
Run(ELSAVE, [M1, MB], fns, "torsion-free de Sitter", "vacuum B", [1], "hel1"):
read "planewave_hel0.m":
for gauge in ["longitudinal", "flat"] do
  Run(ELSAVE, [MdS[gauge], MBt[gauge]], FN[gauge], cat("torsion-free de Sitter, ", gauge), cat("vacuum B, ", gauge),
      `if`(gauge = "longitudinal", [1, 3], [1]), cat("hel0", gauge[1..4]));
end do:
quit;
