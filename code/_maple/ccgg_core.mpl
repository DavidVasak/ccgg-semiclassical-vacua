# === CCGG semiclassical vacua, draft V12 ===
# code/_maple/ccgg_core.mpl
# Core procedures for the Maple derivations: field strengths, Lagrangian density, Euler-Lagrange equations
# Paper:  Sec. 2.1-2.2 (definitions), used by every Maple script of the paper
# Task:   V101 general (Maple as the symbolic engine, author's instruction of 8 Dec 2026)
# Method: Direct implementation of the definitions of Sec. 2, with explicit index loops and no tensor package,
#         so that every convention can be read off:
#           eta = diag(1,-1,-1,-1); index 1..4 of an Array stands for 0..3.
#           e[i,m]      = e^i_mu (vierbein), Lorentz index first
#           om[i,j,m]   = omega^i_{j mu} (spin connection), omega_{ij mu} = eta_ii omega^i_{j mu} antisymmetric
#           S[i,m,n]    = S^i_{mu nu} = 1/2 (d_nu e^i_mu - d_mu e^i_nu + om^i_{j nu} e^j_mu - om^i_{j mu} e^j_nu)  (2.1)
#           R[i,j,m,n]  = R^i_{j mu nu} = d_mu om^i_{j nu} - d_nu om^i_{j mu} + om^i_{k mu} om^k_{j nu}
#                         - om^i_{k nu} om^k_{j mu}                                                     (2.2)
#           L           = det(e) [ -g1/4 R_{ij mu nu} R^{ij mu nu} - Mp^2/2 (R + 2 lambda)
#                                  + g3/2 S_{l mu nu} S^{l mu nu} ]                                    (2.13)
#         with R = e_i^mu e^{j nu} R^i_{j mu nu}. The vacuum energy is included through lambda (Eq. 2.17).
#         EulerLagrange(L, t, qs) returns dL/dq - d/dt dL/dq' for each function q(t) in qs (first-order L).
# Run:    read "../_maple/ccgg_core.mpl": from a script in a sibling folder of code/
interface(quiet = true):
with(LinearAlgebra):

ETA := Matrix(4, 4, [[1, 0, 0, 0], [0, -1, 0, 0], [0, 0, -1, 0], [0, 0, 0, -1]]):

# field strengths of a vierbein e (Matrix 4x4) and a connection om (Array 4x4x4) in coordinates X
FieldStrengths := proc(e, om, X)
  local S, R;
  S := Array(1..4, 1..4, 1..4, (i, m, nu) -> (diff(e[i, m], X[nu]) - diff(e[i, nu], X[m])
          + add(om[i, j, nu]*e[j, m] - om[i, j, m]*e[j, nu], j = 1..4))/2);
  R := Array(1..4, 1..4, 1..4, 1..4, (i, j, m, nu) -> diff(om[i, j, nu], X[m]) - diff(om[i, j, m], X[nu])
          + add(om[i, k, m]*om[k, j, nu] - om[i, k, nu]*om[k, j, m], k = 1..4));
  return S, R;
end proc:

# the three invariants R_{ij mn}R^{ij mn}, R and S_{l mn}S^{l mn}, and det(e)
Invariants := proc(e, om, X)
  local S, R, g, gi, ei, eps, RR, Rs, SS;
  S, R := FieldStrengths(e, om, X);
  g := simplify(Transpose(e) . ETA . e);                      # g_{mu nu} = e^i_mu eta_ij e^j_nu
  gi := simplify(MatrixInverse(g));
  ei := simplify(MatrixInverse(e));                           # ei[mu, i] = e_i^mu
  eps := simplify(Determinant(e));
  # R_{ij mu nu} R^{ij mu nu} = sum eta_ii eta^jj R^i_{j mu nu} R^i_{j al be} g^{mu al} g^{nu be}
  RR := add(add(add(add(add(add(ETA[i, i]*ETA[j, j]*R[i, j, m, nu]*R[i, j, al, be]*gi[m, al]*gi[nu, be],
          be = 1..4), al = 1..4), nu = 1..4), m = 1..4), j = 1..4), i = 1..4);
  # R = e_i^mu e^{j nu} R^i_{j mu nu},  e^{j nu} = eta^jj e_j^nu
  Rs := add(add(add(add(ei[m, i]*ETA[j, j]*ei[nu, j]*R[i, j, m, nu], nu = 1..4), m = 1..4), j = 1..4), i = 1..4);
  # S_{l mu nu} S^{l mu nu} = sum eta_ii S^i_{mu nu} S^i_{al be} g^{mu al} g^{nu be}
  SS := add(add(add(add(add(ETA[i, i]*S[i, m, nu]*S[i, al, be]*gi[m, al]*gi[nu, be],
          be = 1..4), al = 1..4), nu = 1..4), m = 1..4), i = 1..4);
  return simplify(RR), simplify(Rs), simplify(SS), eps;
end proc:

# Lagrangian density det(e) L of Eq. (2.13), with lambda in place of lambda_0
LagrangianDensity := proc(e, om, X)
  local RR, Rs, SS, eps;
  RR, Rs, SS, eps := Invariants(e, om, X);
  return simplify(eps*(-g1/4*RR - Mp^2/2*(Rs + 2*lambda) + g3/2*SS));
end proc:

# Euler-Lagrange expressions dL/dq - d/dt dL/dq' for a Lagrangian with first derivatives only
EulerLagrange := proc(L, t, qs::list)
  local q, Q, Qd, Ls, res, k, subsin, subsout;
  subsin := []; subsout := [];
  for k from 1 to nops(qs) do
    q := op(0, qs[k]);
    subsin := [op(subsin), diff(qs[k], t) = Qd[k]];
    subsin := [op(subsin), qs[k] = Q[k]];
    subsout := [op(subsout), Q[k] = qs[k], Qd[k] = diff(qs[k], t)];
  end do;
  Ls := subs(op(subsin), L);          # sequential: derivative first, then the function
  res := [seq(subs(op(subsout), diff(Ls, Q[k])) - diff(subs(op(subsout), diff(Ls, Qd[k])), t), k = 1..nops(qs))];
  return res;
end proc:
