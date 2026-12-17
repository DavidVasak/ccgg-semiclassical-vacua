# === CCGG semiclassical vacua, draft V12 ===
# code/_maple/test_quad.mpl
# Check of the truncated quadratic Lagrangian (ccgg_quad.mpl) against the full one (ccgg_core.mpl)
# Paper:  Sec. 4.5 (plane-wave perturbations), method check
# Task:   programme step A3 (memory-lean engine for the helicity-1 and helicity-0 sectors)
# Method: The helicity-2 plane-wave ansatz of code/cosmo/planewave_hel2.mpl (12 functions) on the homogeneous
#         background with scale factor a(t) and torsion rate Wb, both symbolic (covers torsion-free de Sitter,
#         Wb = H, and vacuum B, Wb = Hw). The second-order Lagrangian is computed (i) by LagrangianDensity and a
#         series in ep, (ii) by QuadLagrangian; the difference must vanish identically, before and after the
#         average over z. Time and memory of both are printed.
# Run:    cd code/_maple && maple -q test_quad.mpl > test_quad.out   (or via tools/run_job.sh with a memory cap)
read "ccgg_core.mpl":
read "ccgg_quad.mpl":
eps3 := (i, j, k) -> (i - j)*(j - k)*(k - i)/2:
X := [t, x1, x2, x3]:
cz := cos(kk*x3): sz := sin(kk*x3):
F := f -> f||c(t)*cz + f||s(t)*sz:
ebar := Matrix(4, 4, [[1, 0, 0, 0], [0, a(t), 0, 0], [0, 0, a(t), 0], [0, 0, 0, a(t)]]):
# helicity-2 ansatz as in planewave_hel2.mpl
hm := Matrix(4, 4, fill = 0):
hm[2, 2] := F(s1): hm[3, 3] := -F(s1): hm[2, 3] := F(s2): hm[3, 2] := F(s2):
wf := Array(1..4, 1..4, 1..4, fill = 0):
setb := proc(A, a1, a2, val) A[1, a1, a2] := A[1, a1, a2] + val; A[a1, 1, a2] := A[a1, 1, a2] - val end proc:
setb(wf, 2, 2, F(p1)): setb(wf, 3, 3, -F(p1)): setb(wf, 2, 3, F(p2)): setb(wf, 3, 2, F(p2)):
PiM := Matrix(3, 3, fill = 0): PiM[1, 1] := F(q1): PiM[2, 2] := -F(q1): PiM[1, 2] := F(q2): PiM[2, 1] := F(q2):
for b from 2 to 4 do for c2 from 2 to 4 do for aa from 2 to 4 do
  val := add(eps3(b - 1, c2 - 1, d)*PiM[d, aa - 1], d = 1..3);
  if val <> 0 then wf[b, c2, aa] := wf[b, c2, aa] + val end if;
end do end do end do:
# background connection: omega_{0kk} = Wb (frame components), om^i_{j mu} = eta_ii omega_{ij k} e^k_mu
ol0 := Array(1..4, 1..4, 1..4, fill = 0):
for k from 2 to 4 do ol0[1, k, k] := Wb; ol0[k, 1, k] := -Wb end do:
om0 := Array(1..4, 1..4, 1..4, (i, j, mu) -> ETA[i, i]*add(ol0[i, j, k]*ebar[k, mu], k = 1..4)):
om1 := Array(1..4, 1..4, 1..4, (i, j, mu) -> ETA[i, i]*add(wf[i, j, k]*ebar[k, mu], k = 1..4)):
e1 := hm . ebar:

# (ii) truncated engine
T0 := time(): B0 := kernelopts(bytesalloc):
Lq := QuadLagrangian(ebar, e1, om0, om1, X):
L2new := Lq[3]:
printf("QuadLagrangian: %.1f s, %.0f MB allocated\n", time() - T0, (kernelopts(bytesalloc) - B0)/2^20);
printf("background term L0 = %a\n", simplify(eval(Lq[1], a = (t -> exp(H*t)))));

# (i) full engine
T0 := time(): B0 := kernelopts(bytesalloc):
e := ebar + ep*e1:
om := Array(1..4, 1..4, 1..4, (i, j, mu) -> om0[i, j, mu] + ep*om1[i, j, mu]):
L := LagrangianDensity(e, om, X):
L2old := coeff(series(L, ep, 3), ep, 2):
printf("LagrangianDensity + series: %.1f s, %.0f MB allocated\n", time() - T0, (kernelopts(bytesalloc) - B0)/2^20);
printf("L0 agrees: %a\n", evalb(simplify(eval(L, ep = 0) - Lq[1]) = 0));
printf("L1 agrees: %a\n", evalb(simplify(coeff(series(L, ep, 3), ep, 1) - Lq[2]) = 0));
printf("L2 agrees (before the z average): %a\n", evalb(simplify(L2old - L2new) = 0));
Lav_old := simplify(int(L2old, x3 = 0..2*Pi/kk)*kk/(2*Pi)):
Lav_new := ZAverage(L2new, kk, x3):
printf("z averages agree: %a\n", evalb(simplify(Lav_old - Lav_new) = 0));
quit;
