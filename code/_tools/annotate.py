# Inline comments for the core engines. Each entry: (file, anchor, comment). The comment is inserted as its own
# line(s) directly above the first line that contains the anchor, with the same indentation. Idempotent.
import os
A = []
def a(f, anchor, text): A.append((f, anchor, text))

# ---------------------------------------------------------------- shared conventions (all symbolic reductions)
CONV = ('Conventions shared by all reductions: eta = diag(1,-1,-1,-1); ol[i][j][m] = omega_{ij m} with lower Lorentz '
        'indices, om = omega^i_{j m}; R^i_{j mn} = d_m om_n - d_n om_m + [om_m, om_n]; S^i_{mn} = (1/2)(d_n e^i_m - d_m e^i_n '
        '+ om^i_{jn} e^j_m - om^i_{jm} e^j_n); frame components via the inverse tetrad; L = det(e)[-g1/4 R_ijkl R^ijkl '
        '- Mp^2/2 (R + 2 lam) + c1 S_ikl S^ikl (+ c2 S_ikl S^lki + c3 v_i v^i)], CCGG: c1 = g3/2, c2 = c3 = 0.')
for f in ('review/ds_spectrum.py', 'bh/ef_derive_lam.py', 'tdep/tdep_derive.py', 'bhm/ef_derive_mod.py', 'evol/bianchi.py',
          'evol/bianchi6.py', 'tors/derive.py', 'cosmo/flrw.py', 'mod/static_c3.py', 'mod/flrw_c3.py', 'curved/curved.py'):
    a(f, 'eta=sp.diag(1,-1,-1,-1)', CONV)

# ---------------------------------------------------------------- review/ds_spectrum.py
F = 'review/ds_spectrum.py'
a(F, "hf=[[sp.Function('h%d%d'", 'Perturbation of the tetrad: e = (1 + eps h) e_bar with 16 functions h_{i mu}(t).')
a(F, "wf={(i,j,k):sp.Function", 'Perturbation of the connection: 24 frame components w_{ij k}(t), i < j.')
a(F, 'def wbar(i,j,k):', 'Background connection in frame components: omega_{0b k} = cc delta_{bk} (cc = H_omega).')
a(F, 'Pinv=sp.eye(4)-eps*hm+eps**2*hm*hm', 'Inverse tetrad and determinant to second order in eps (enough for the quadratic action).')
a(F, 'def trunc(x):', 'Keep orders eps^0..eps^2 only; this keeps the symbolic expressions small.')
a(F, 'L=detP*(-g1/4*RR', 'Lagrangian density divided by a^3; the factor a^3 is restored in eq. (L2) of the paper.')
a(F, 'L1=sp.simplify(L.coeff(eps,1))', 'L1 vanishes on shell (background equations); L2 is the quadratic action.')
a(F, 'A=sp.Matrix(n,n,lambda p,q: sp.diff(L2,Xd[p],Xd[q]))', 'L2 = Xd.A.Xd/2 + Xd.B.X + X.C.X/2 with X = (h, w): read off A, B, C by differentiation.')

# ---------------------------------------------------------------- review/ds_eigs.py
F = 'review/ds_eigs.py'
a(F, 'res=max(abs(sp.N(3*Hn*linv[n+p]', 'Background check: the linear terms must satisfy the Euler-Lagrange equations of the a^3-weighted action.')
a(F, 'M=sig**2*An+sig*(Bn-Bn.T+3*Hn*An)+3*Hn*Bn-Cn', 'Mode equation for X ~ exp(sigma t) from the a^3-weighted quadratic action, eq. (mode) of the paper.')
a(F, 'basis=[]', 'Gauge fixing: symmetric spatial tetrad perturbation (h_ab = h_ba) and h^i_0 removed; all connection components kept.')
a(F, 'parent={}', 'Union-find: split M(sigma) into decoupled blocks (rows and columns that share non-zero entries).')
a(F, 'for rows in itertools.combinations(range(len(rr)),r0):', 'Exponents of a block: common roots of several maximal minors (robust against spurious roots of one minor).')

# ---------------------------------------------------------------- bh/bhL.py and bhm/bhL.py
for F in ('bh/bhL.py', 'bhm/bhL.py'):
    a(F, 'gauge={E00:(1+h)/2', 'Horizon-regular gauge of Sec. 5.5: ds^2 = h dv^2 - 2 sigma dv dr - r^2 dOmega^2, eq. (EFframe).')
    a(F, "_RES=sp.lambdify([r,Y,Y1,Y2,LS]", 'Nine residuals (one per reduced field equation) as numerical functions of r, y, y\', y\'\' and lambda.')
    a(F, 'def vacB(lam):', 'Vacuum B: H^2 = kappa (eq. kappa) and H_omega from eq. (Hc); beta = H_omega - H.')
    a(F, 'DYN=[0,2,4,5,7,8]', 'h, a1, P, Q are second order; sigma and a2 enter with first derivatives only (constraint-like).')
    a(F, 'def derivs(x,X):', 'Right-hand side of the first-order radial system: the nine equations are linear in the six highest '
      'derivatives; they are solved by least squares, and the residual of this solve measures the consistency of all nine (lsqres.py).')
    a(F, 'def residual_coeffs(d,r0,rho_,M=None,K=None):', 'Taylor coefficients of the residuals of a truncated power series around r0: '
      'evaluate on K points of the circle |r - r0| = rho and take the FFT (exact for polynomials of degree < K).')
    a(F, 'class Series:', 'Power-series solution at a horizon (regular singular point): Newton with line search on the scaled '
      'coefficients d_n = c_n rho^n, some of them fixed (the free data of the horizon, Sec. 5.5 parameter count).')
    a(F, 'def conv_out_to_in(X):', 'Frame conversion of App. G: data computed in the outgoing frame (sigma < 0) near r_c are converted '
      'to the ingoing frame by a local boost with rapidity ln h; P and Q mix with cosh and sinh, a2 picks up the boost gradient.')
    a(F, 'def guess_taylor(', 'Taylor data of the initial guess (Schwarzschild-de Sitter metric plus torsion of B) at x0.')

# ---------------------------------------------------------------- bh/contL.py
for F in ('bh/contL.py', 'bhm/contL.py'):
    a(F, 'PH=[(1,1),(2,1),(3,1),(5,1)]', 'Free series data at the black-hole horizon (PH) and at the cosmological horizon (PC): '
      '(function index, order) pairs; with r_c and lambda they are the unknowns of the matching problem.')
    a(F, 'def side_h(s,ph):', 'Horizon series with the free data ph, then DOP853 from r_h + 0.2 rho to the matching radius r_m.')
    a(F, 'def side_c(s,rc,pc):', 'Same from the cosmological horizon inward, followed by the frame conversion to the ingoing frame.')
    a(F, 'def residual(s,u):', 'Matching residual F: the ten state components must agree at r_m (App. G, Fig. 23).')

# ---------------------------------------------------------------- tdep/tdep_num.py
F = 'tdep/tdep_num.py'
a(F, 'def build(which):', 'Linear operator of the radial perturbations: coefficients of the perturbation and its first two '
  'derivatives in each of the nine linearised equations, lambdified as functions of r, Omega, lambda and the background.')
a(F, "HIGH=[('h',2)", 'Highest derivatives solved for, and the ten-component state of the first-order system.')
a(F, 'def bg_sds(x,rh,lam=0.0):', 'Analytic Schwarzschild-de Sitter background in the gauge of Sec. 5.5 (complex r allowed).')
a(F, 'def horizon_basis(', 'Regular solutions at the horizon: expand each perturbation in powers of (r - r_h), evaluate the residuals '
  'on a circle around r_h, FFT to Taylor coefficients, null space of the coefficient matrix = regular solutions.')
a(F, 'def growing(', 'Growing exponents of the first-order system at large r (Yukawa modes that must be absent).')
a(F, 'def gauge_state(', 'The residual gauge mode (time reparametrisation v -> v + eps exp(Omega v)), to be projected out.')
a(F, 'def regular_pivot(', 'Smooth basis of regular solutions: fix pivot coefficients (a1_1, a2_1, Q_1) and sigma_0 = 0, solve for the rest; '
  'gives a determinant that is analytic in Omega (App. G).')

# ---------------------------------------------------------------- sds/sds_modes.py
F = 'sds/sds_modes.py'
a(F, 'def horizons(rh,lam):', 'Horizons and surface gravities of Schwarzschild-de Sitter with black-hole horizon r_h.')
a(F, 'def shifted_space(', 'Outgoing solutions at r_c: y = t^s g(t) with g analytic and s = Omega/kappa_c - 2; same FFT construction.')
a(F, 'def match(', 'Smallest normalised singular value of [regular at r_h | outgoing at r_c] at r_m = sqrt(r_h r_c): it vanishes at a mode.')

# ---------------------------------------------------------------- evol/iso.py
F = 'evol/iso.py'
a(F, 'def make(g1,g3,lam,Mp=1.0):', 'Isotropic homogeneous equations (a), (P), (Q) of Sec. 3 with c = H_omega and y the axial torsion. '
  'H is evolved by eq. (a); the Friedmann constraint (n) is not used in the evolution, only to set initial data and to monitor.')
a(F, 'def initial(', 'Initial data on the constraint surface: solve the Friedmann constraint for dc/dt.')

# ---------------------------------------------------------------- bhm/nonlin0.py
F = 'bhm/nonlin0.py'
a(F, 'def W_of(rh):', 'Left eigenvectors of the three growing Yukawa modes at R = r_h + L (Schwarzschild): their amplitudes must vanish.')
a(F, 'def ref_state(R,y):', 'Schwarzschild state with the same mass function and time normalisation as the solution at R.')
a(F, 'def F(z,A):', 'Five equations: no growing modes (3), sigma(r_h) = 1 and the prescribed amplitude along the zero mode.')
a(F, 'def correct(z,A,tol=1e-10,maxit=40):', 'Newton with finite-difference Jacobian, Broyden updates and backtracking.')

for F in ('bh/ef_derive_lam.py', 'tdep/tdep_derive.py', 'bhm/ef_derive_mod.py'):
    a(F, 'e=sp.Matrix([[E00,E01,0,0]', 'Most general static (or (v,r)-dependent) spherically symmetric tetrad: a 2D vierbein in (v, r) times the sphere of radius rho.')
    a(F, 'setp(0,1,[a1,a2,0,0])', 'Parity-even connection: boost part (a1, a2), the angular parts P, Q and the sphere part cos(theta).')
    a(F, 'Ld=sp.', 'Angular integration: the density divided by sin(theta) must be theta-free (checked below).')
F = 'tdep/tdep_derive.py'
a(F, 'full={k:B[k]+ep*Pt[k]*ex for k in B}', 'Background plus eps times perturbation F(r) exp(Omega v), in the ingoing gauge rho = r.')

def run():
    n = 0
    for f, anchor, text in A:
        if not os.path.exists(f): print('missing', f); continue
        L = open(f).read().split('\n')
        hits = [i for i, l in enumerate(L) if anchor in l]
        if not hits: print('anchor not found:', f, anchor[:40]); continue
        i = hits[0]; ind = L[i][:len(L[i]) - len(L[i].lstrip())]
        import textwrap
        block = textwrap.wrap(text, 110 - len(ind))
        lines = [ind + '# ' + b for b in block]
        if i >= len(lines) and L[i - len(lines):i] == lines: continue
        L[i:i] = lines; open(f, 'w').write('\n'.join(L)); n += 1
    print('comments inserted:', n)
if __name__ == '__main__': run()
