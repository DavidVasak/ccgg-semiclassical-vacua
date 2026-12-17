# === CCGG semiclassical vacua, draft V12 ===
# code/curved/flrw_curved.mpl
# Homogeneous and isotropic configurations with spatially curved sections: reduced Lagrangian
# Paper:  Sec. 3.5 (spatially curved sections), App. D (curved sections)
# Task:   V11 review item 1 (author, 9 Dec 2026: spatial curvature K must have the dimension mass^2) and the
#         reference of Sec. 3.5 to the reduced Lagrangian in App. D
# Method: Spatial sections of constant curvature K_s = K0/a^2, with K0 of dimension mass^2 and the coordinate chi
#         of dimension length: metric dt^2 - a^2 (dchi^2 + S(chi)^2 dOmega^2), S = sin(sqrt(K0) chi)/sqrt(K0)
#         (K0 > 0 closed; the result is a polynomial in K0 and holds for K0 < 0 by continuation, and for K0 = 0).
#         Vierbein e^0 = n dt, e^1 = a dchi, e^2 = a S dtheta, e^3 = a S sin(theta) dphi. Connection: the
#         Levi-Civita spin connection of the spatial sections plus the homogeneous isotropic parts of
#         Eq. (3.1) in frame components, omega_{0b} = (U/a) e^b and omega_{bc} = (W/a) eps_bcd e^d. The core
#         procedures of ../_maple/ccgg_core.mpl give the Lagrangian density, which divided by S^2 sin(theta) must
#         be free of chi and theta; it is compared with Eq. (3.4) and the extra terms are printed.
# Run:    cd code/curved && maple -q flrw_curved.mpl > flrw_curved.out
read "../_maple/ccgg_core.mpl":
X := [t, chi, theta, phi]:
S := sin(sqrt(K0)*chi)/sqrt(K0):
Sp := diff(S, chi):
e := Matrix(4, 4, [[n(t), 0, 0, 0], [0, a(t), 0, 0], [0, 0, a(t)*S, 0], [0, 0, 0, a(t)*S*sin(theta)]]):
ol := Array(1..4, 1..4, 1..4, fill = 0):            # omega_{ij mu}, lower Lorentz indices
setp := proc(A, i, j, vec) local m; for m from 1 to 4 do A[i, j, m] := A[i, j, m] + vec[m]; A[j, i, m] := A[j, i, m] - vec[m] end do end proc:
# boost part omega_{0b} = (U/a) e^b
setp(ol, 1, 2, [0, U(t), 0, 0]): setp(ol, 1, 3, [0, 0, U(t)*S, 0]): setp(ol, 1, 4, [0, 0, 0, U(t)*S*sin(theta)]):
# Levi-Civita spin connection of the sections: omega_{12} = S' dtheta, omega_{13} = S' sin dphi, omega_{23} = cos dphi
setp(ol, 2, 3, [0, 0, Sp, 0]): setp(ol, 2, 4, [0, 0, 0, Sp*sin(theta)]): setp(ol, 3, 4, [0, 0, 0, cos(theta)]):
# axial part omega_{bc} = (W/a) eps_bcd e^d: omega_{12} += W e^3/a, omega_{13} += -W e^2/a, omega_{23} += W e^1/a
setp(ol, 2, 3, [0, 0, 0, W(t)*S*sin(theta)]): setp(ol, 2, 4, [0, 0, -W(t)*S, 0]): setp(ol, 3, 4, [0, W(t), 0, 0]):
om := Array(1..4, 1..4, 1..4, (i, j, m) -> ETA[i, i]*ol[i, j, m]):
# check that the spatial part is torsion-free for U = a'/n, W = 0
Sfield, Rfield := FieldStrengths(e, om, X):
printf("torsion of the Levi-Civita configuration (U = a'/n, W = 0) vanishes: %a\n",
       evalb(simplify(convert(eval(Sfield, {U = (t -> diff(a(t), t)/n(t)), W = (t -> 0)}), list)) = [0$64]));
L := LagrangianDensity(e, om, X):
Lr := simplify(L/(S^2*sin(theta))):
printf("reduced density free of chi and theta: %a\n", not has(Lr, {chi, theta}));
LUW := Mp^2*(3*(U(t)^2 - W(t)^2)/a(t)^2 + 3*diff(U(t), t)/(a(t)*n(t)) - lambda)
       - 3*g1*((U(t)^4 - 6*U(t)^2*W(t)^2 + W(t)^4)/a(t)^4 + (diff(U(t), t)^2 - diff(W(t), t)^2)/(a(t)^2*n(t)^2))
       + 3*g3/(4*a(t)^2)*((U(t) - diff(a(t), t)/n(t))^2 - 4*W(t)^2):
extra := simplify(expand(Lr/(n(t)*a(t)^3) - LUW)):
printf("L(K0) - L(3.4) = %a\n", collect(extra, [K0, g1, Mp], factor));
# compact form: does U^2 -> U^2 + K0 reproduce it?
LUWK := eval(LUW, U = (t -> sqrt(U(t)^2 + K0))):
printf("guess U^2 -> U^2 + K0 in the non-derivative terms only: difference %a\n",
       simplify(expand(Lr/(n(t)*a(t)^3) - (LUW
         + Mp^2*3*K0/a(t)^2 - 3*g1*((2*K0*U(t)^2 + K0^2 - 6*K0*W(t)^2)/a(t)^4)))));
quit;
