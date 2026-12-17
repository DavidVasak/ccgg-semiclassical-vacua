# Header texts for every script that reproduces a result of the paper (draft V12).
# Format of an entry:  'dir/file.py': (title, paper reference, purpose and method, how to run)
# Paper references use the numbering of V12: Secs. 1-10, appendices in printed order A (variation of the action),
# B (methods and checks), C (irreducible parts), D (homogeneous vacua and perturbations), E (constants and
# thresholds), F (numerical construction of the black holes), G (plane waves), H (static reduction).
# Converted from the V10 numbering by label (tools: V10 and V11 .aux/.toc files), 15 Dec 2026, and to V12
# by label (V11 and V12 .aux files, 16 Dec 2026): only Tables 5-10 became 6-11.
H = {}
def h(path, title, paper, method, run=None):
    H[path] = (title, paper, method, run or 'python3 %s' % path.split('/')[-1])

# ----------------------------------------------------------------------------- tors: static reduction, field equations
h('tors/derive.py', 'Reduced action of static, spherically symmetric CCGG with general torsion',
  'Sec. 5.1 (ansatz, Tables 6 and 7), App. H',
  'Builds tetrad (F, N, G, rho) and the eight connection functions w1..w8 of the parity-general static ansatz, '
  'computes curvature and torsion in the orthonormal frame with SymPy, and integrates the Lagrangian density over '
  'the angles. Output: red.pkl (reduced Lagrangian).')
h('tors/el.py', 'Euler-Lagrange equations of the static reduction', 'Sec. 5.1, App. H',
  'Varies the reduced Lagrangian of red.pkl with respect to the 12 radial functions (SymPy euler_equations). '
  'Output: el.pkl, used by all static analyses.')
h('tors/covcheck.py', 'Covariant field equations against the reduced equations', 'Sec. 2.3, App. B',
  'Evaluates the covariant vierbein and connection equations (derived by hand, Sec. 2.3) on the static ansatz and '
  'compares them term by term with the Euler-Lagrange equations of el.pkl (principle of symmetric criticality).')
h('tors/axial.py', 'Axial-torsion sectors of the static equations', 'Sec. 5.3 (axial torsion), Table 7',
  'Restricts el.pkl to the sectors with totally antisymmetric torsion (radial p and timelike y) and separates '
  'evolution from constraint equations. Output: axial.pkl.')
h('tors/vector.py', 'Vector-torsion sector of the static equations', 'Sec. 5.3 (vector torsion)',
  'Restricts el.pkl to vector torsion (radial u, timelike z). Output: vector.pkl.')
h('tors/ser2.py', 'Regular-centre series, axial sector', 'Sec. 5.3 (axial torsion)',
  'Truncated power series around a regular centre for the axial sector of axial.pkl, order by order.')
h('tors/series_ax.py', 'Regular-centre series of the axial sector, higher orders', 'Sec. 5.3',
  'Same as ser2.py to higher order. Output: ser_p.pkl, ser_q.pkl (radial and timelike axial torsion).')
h('tors/solve_p.py', 'Radial axial torsion at a regular centre', 'Sec. 5.3, the conditions on f1, p0 and g3',
  'Solves the series conditions of ser_p.pkl order by order; shows that only g3 = -3 Mp^2 survives the second order '
  'and that the next order fails.')
h('tors/solve_q.py', 'Timelike axial torsion at a regular centre', 'Sec. 5.3',
  'Series conditions of ser_q.pkl up to sixth order; no solution with y0 != 0 for generic couplings.')
h('tors/special.py', 'Axial sectors at the special couplings g3 = -Mp^2 and g3 = -3 Mp^2', 'Sec. 5.3',
  'Repeats solve_p/solve_q at the two special couplings where lower orders degenerate.')
h('tors/ser3.py', 'Regular-centre series, vector sector (symbolic couplings)', 'Sec. 5.3 (vector torsion, eq. staticdS)',
  'Power series of the vector sector of vector.pkl around r = 0. Output: serv_<mode>.pkl.', 'python3 ser3.py u|z|uz')
h('tors/ser3n.py', 'Regular-centre series, vector sector (sample couplings)', 'Sec. 5.3',
  'As ser3.py with numeric sample couplings, to eighth order. Output: servn_<mode>.pkl.', 'python3 ser3n.py u|z|uz')
h('tors/symu.py', 'Radial vector torsion: the de Sitter solution at a regular centre', 'Sec. 5.3, eq. (staticdS)',
  'Solves the lowest orders of serv_u.pkl and verifies F^2 = 1/G^2 = 1 - kappa r^2 with the coefficient a0.')
h('tors/gb.py', 'Groebner basis of the vector-sector series conditions', 'Sec. 5.3',
  'Groebner basis (SymPy) of the series conditions in serv_<mode>.pkl, to decide which lowest coefficients are free.',
  'python3 gb.py u|z|uz [numeric]')
h('tors/gbn.py', 'Groebner basis, numeric couplings', 'Sec. 5.3', 'As gb.py for servn_<mode>.pkl up to a given order.',
  'python3 gbn.py u|z|uz maxorder')
h('tors/gen.py', 'General static torsion with a regular centre: series analysis', 'Sec. 5.3 (tensor torsion, at most six parameters)',
  'Expands all parity-even functions around r = 0 at the sample couplings and solves the series conditions '
  'order by order. Output: gen_<n>_<m>.pkl.', 'python3 gen.py nmin nmax')
h('tors/gen2.py', 'General static torsion with a regular centre, extended orders', 'Sec. 5.3',
  'As gen.py with a choice of sectors and orders.', 'python3 gen2.py nmin nmax sector tag')
h('tors/gsolve.py', 'Lowest-order conditions of the general regular centre', 'Sec. 5.3',
  'Solves the equations that involve only the lowest coefficients, at any order (from gen_2_4.pkl). Output: gb_low.pkl.')
h('tors/jac.py', 'Rank of the linearised regular-centre conditions', 'Sec. 5.3 (count of free parameters)',
  'Jacobian rank of the series conditions with respect to the free coefficients, giving the dimension of the family.')
h('tors/jac2.py', 'Rank of the regular-centre conditions, all sectors', 'Sec. 5.3',
  'As jac.py for the combined output gen_3_6_*.pkl. Output: gen_all.pkl.')
h('tors/hair.py', 'Linear torsion perturbations on Schwarzschild', 'Sec. 5.4 (torsion outside a horizon), App. H.5',
  'Linearises el.pkl around Schwarzschild (lambda = 0) and separates the parity-odd torsion. Output: hair_odd.pkl.')
h('tors/hair2.py', 'Radial axial torsion on a torsion-free metric', 'Sec. 5.4, App. H.5',
  'Shows that the difference of the w4 and w7 equations is p (R1 - R2 - R3 + R4), an exact identity.')
h('tors/fe.py', 'Torsion-free static field equations', 'Sec. 5.2 (no torsion)',
  'Field equations for the metric A(r), B(r) with Levi-Civita connection, curvature in mixed components. Output: fe.pkl.')
h('tors/analyse.py', 'No torsion: Schwarzschild-de Sitter is the only static solution', 'Sec. 5.2',
  'Algebraic form of the torsion-free equations of fe.pkl; checks that Schwarzschild-de Sitter solves them and factorises E_t - E_r.')

# ----------------------------------------------------------------------------- generic: covariant field equations
for f in ('gencheck', 'axcheck', 'axcheck2', 'axcheck3', 'bianchi'):
    h('generic/%s.py' % f, 'Checks of the generic CCGG field equations' + ('' if f == 'gencheck' else ' (%s)' % f),
      'Sec. 2.3-2.4, App. A, App. B',
      'For random numerical tetrads and connections (no symmetry) the script checks (1) the conversion of density '
      'divergences into full covariant derivatives with torsion terms, (2) the momentum form of both field equations, '
      '(3) the Lorentz and diffeomorphism Noether identities. ' +
      {'gencheck': 'Covers the full Lagrangian.', 'axcheck': 'Variant with axial torsion only.',
       'axcheck2': 'Variant with lowered indices throughout.', 'axcheck3': 'Final version used for App. C.',
       'bianchi': 'Checks the Bianchi identities of curvature and torsion with the full covariant derivative.'}[f])

# ----------------------------------------------------------------------------- cosmo, curved: homogeneous vacua
h('cosmo/flrw.py', 'Reduced CCGG action for flat FLRW with homogeneous isotropic torsion', 'Sec. 3.1-3.2, eq. (Lred), App. D',
  'Builds e^0 = n dt, e^b = a dx^b and the connection with vector (P) and axial (Q) torsion functions, computes the '
  'reduced Lagrangian and its Euler-Lagrange equations (SymPy). Output: flrw.pkl, ds_eqs.pkl.')
h('cosmo/vac.py', 'Homogeneous vacua: vector and axial branches', 'Sec. 3.3-3.4 (vacua A and B, eqs. Hc, c2, kappa), Table 1',
  'Factorises the connection equation at q = 0 and solves for H(H_omega); shows that both roots give H^2 = kappa.')
h('cosmo/stab.py', 'Fixed points of the homogeneous equations', 'Sec. 3.4',
  'Lists the de Sitter fixed points (H, H_omega, q) at the sample couplings and evaluates the reduced Lagrangian on them.')
h('cosmo/stab2.py', 'Linear homogeneous stability, block structure', 'Sec. 4.3 (isotropic thresholds)',
  'Linearises the reduced equations around flat space and de Sitter fixed points, separating vector+metric and axial blocks.')
h('cosmo/stab3.py', 'Isotropic thresholds lambda_c and lambda_ax', 'Sec. 4.3, Table 11',
  'Determinants of the axial and vector/metric blocks on the vacua; their zeros give lambda_c and lambda_ax.')
h('cosmo/flow.py', 'Nonlinear isotropic flow between the vacua', 'Sec. 4.2 (decay of flat space towards B)',
  'Integrates the reduced homogeneous equations (n, a, P, Q) from slightly perturbed flat space (SciPy solve_ivp).')
h('curved/curved.py', 'Homogeneous configurations with spatial curvature k = +1, -1', 'Sec. 3.5, App. D',
  'Reduced Lagrangian and Euler-Lagrange equations for closed and open slicings with vector and axial torsion; k = 0 as check. '
  'Output: curved_k<k>.pkl, static_k<k>.pkl.', 'python3 curved.py 1|-1|0')

# ----------------------------------------------------------------------------- review: homogeneous perturbation spectra
h('review/ds_spectrum.py', 'Quadratic action of all homogeneous perturbations on FLRW backgrounds', 'Sec. 4.1, eqs. (pertansatz)-(L2)',
  'All 16 tetrad and 24 connection components depend on t only. The Lagrangian is expanded to second order around '
  'e^0 = dt, e^b = a dx^b, omega_0bk = cc delta_bk (a = exp(Ht)) with symbolic H, cc and couplings (c1 S^2 + c3 v^2). '
  'Output: ds_quad.pkl = matrices A, B, C of L2 = a^3 (X\'AX\'/2 + X\'BX + XCX/2) and the linear terms.')
h('review/ds_eigs.py', 'Exponents sigma of all homogeneous modes', 'Sec. 4.2-4.3, Tables 2 and 3, Fig. 9',
  'Substitutes a background into ds_quad.pkl, eliminates gauge directions and solves det M(sigma) = 0 with '
  'M = sigma^2 A + sigma (B - B^T + 3H A) + 3H B - C, using mpmath at 40 digits; groups roots into multiplets.')
h('review/ds_scan.py', 'Stability scan of the torsionful vacua', 'Sec. 4.3, Fig. 10', 'Runs ds_eigs on vacuum B over a grid of couplings and lambda.')
h('review/ds_scan2.py', 'Stability scan of torsion-free de Sitter and of B', 'Sec. 4.3, Fig. 10', 'As ds_scan.py for both families.')
h('review/ds_tors.py', 'H and H_omega of the torsionful vacua', 'Sec. 3.4, eq. (kappa)', 'Closed-form background values for given couplings (mpmath).')
h('review/ds_lamb.py', 'Spectrum of torsion-free de Sitter at given lambda', 'Sec. 4.3', 'Command-line wrapper of ds_eigs for a list of rational lambda.',
  'python3 ds_lamb.py 2/5 9/20 ...')
h('review/ds_thresh.py', 'Thresholds of the multiplet masses on de Sitter', 'Sec. 4.3, Table 11 (lambda_2, lambda_1a, lambda_1b)',
  'Effective masses m^2 = -(sigma^2 + 3 H sigma) of each multiplet as functions of lambda; zero crossings.')
h('review/ds_thresh2.py', 'Fits of the thresholds', 'Table 11', 'Tracks the masses over lambda and fits the threshold formulas. Output: ds_thresh.pkl.')
h('review/ds_mod.py', 'Homogeneous spectrum of the modified theory', 'Sec. 7.2-7.3', 'ds_eigs at the example point g1 = 1, g3 = 3, c3 = -2.')
h('review/modes_content2.py', 'Field content of each multiplet', 'Sec. 4.1, Table 2, Fig. 5',
  'Projects the null vectors of M(sigma) on metric shear, vector, axial and tensor torsion and the spin 0, 1, 2 parts.')
h('review/spin2_vec.py', 'Composition of the growing spin-2 mode of flat spacetime', 'Sec. 4.2', 'Metric shear versus tensor torsion in the unstable spin-2 mode.')
h('review/kinsign.py', 'Kinetic sign X^+AX of each mode', 'Sec. 4.4 (kinetic matrix)', 'Ghost diagnostic used before the Krein method; validated on the modified theory.')
h('review/kinsign2.py', 'Kinetic signs, extended', 'Sec. 4.4', 'As kinsign.py with all multiplets and several backgrounds.')
h('review/kinsign3.py', 'Kinetic signs in the gauge-fixed basis', 'Sec. 4.4', 'As kinsign.py using the symmetric-tetrad basis of ghost_ds.py.')
h('review/kin_eff.py', 'Effective kinetic matrix after eliminating auxiliary components', 'Sec. 4.4 (A has negative eigenvalues on every state)',
  'Eliminates velocity-free components per decoupled block and counts the signature of the remaining kinetic matrix.')
h('review/ghost_ds.py', 'Energy signs (Krein signatures) of the homogeneous modes', 'Sec. 4.4, eq. (LY), Table 4',
  'Y = a^{3/2} X makes the quadratic Lagrangian autonomous, L = Y\'AY\'/2 + Y\'B_aY + YKY/2, with conserved energy '
  'E = Y\'AY\'/2 - YKY/2. For an oscillating mode the averaged energy has the sign of w (w Y^+AY - i Y^+B_aY).',
  'python3 ghost_ds.py mod|ccgg|B|q0|all')

# ----------------------------------------------------------------------------- soliton: flat-space spectrum (earlier route)
h('soliton/spectrumG.py', 'Rest-frame mass spectrum around Minkowski, general torsion term', 'Sec. 4.2, Sec. 7.2',
  'All 16 + 24 components depending on t only; quadratic action with inverse tetrad and determinant to second order. '
  'Output: quadG_<couplings>.pkl (matrices A, B, C).', 'python3 spectrumG.py g1 c1 c2 c3')
h('soliton/spectrumS.py', 'Symbolic version of spectrumG', 'Sec. 7.2 (masses as functions of the weights)', 'Output: quadG_sym.pkl.')
h('soliton/spectrum.py', 'Mass spectrum around Minkowski (first version, CCGG)', 'Sec. 4.2', 'CCGG only; superseded by spectrumG.py but kept as an independent check.')
h('soliton/spectrum2.py', 'Mass spectrum around Minkowski, gauge-fixed', 'Sec. 4.2', 'Gauge h_[i mu] = 0, h^i_0 = 0. Output: quad_<couplings>.pkl.')
h('soliton/spectrum2S.py', 'Gauge-fixed spectrum, symbolic couplings', 'Sec. 4.2', 'As spectrum2.py with symbolic g1, g3.')
h('soliton/energies.py', 'Spectral polynomial and energy signs on Minkowski', 'Sec. 4.2, Sec. 7.2 (ghosts 0+, 1a, 2b)',
  'Reads a quad*.pkl, computes gcd of the spectral polynomials and the energy of each oscillating root.', 'python3 energies.py quadG_1_3o2_0_-2.pkl')
h('soliton/energies2.py', 'Energy signs with mode tracking', 'Sec. 7.2', 'As energies.py with explicit null vectors per multiplet.', 'python3 energies2.py quadG_...pkl')
h('soliton/masses.py', 'Leading behaviour of the static equations at large r', 'Sec. 4.2 (Yukawa masses)', 'Leading powers of el.pkl around flat space. Output: lead.pkl.')
h('soliton/masses2.py', 'Leading behaviour at large r, second variant', 'Sec. 4.2', 'Output: lead2.pkl.')

# ----------------------------------------------------------------------------- evol: nonlinear homogeneous evolution (reduced)
h('evol/iso.py', 'Isotropic homogeneous evolution (H, H_omega, axial y)', 'Sec. 4.2 (nonlinear decay of flat space into B, Fig. 7)',
  'First-order system for H, c = H_omega, dc/dt, y, dy/dt from eqs. (a), (P), (Q) of Sec. 3; the Friedmann constraint '
  'fixes dc/dt initially and is monitored.')
h('evol/bianchi.py', 'Axisymmetric Bianchi I reduction', 'Sec. 4.2-4.3 (anisotropic decays)',
  'Tetrad diag(n, a, a, b), connection U, V; reduced Lagrangian and Euler-Lagrange equations (SymPy). Output: bianchi_EL.pkl.')
h('evol/bianchi6.py', 'Axisymmetric Bianchi I with tensor torsion', 'Sec. 4.2-4.3', 'Adds the connection functions W1, W3. Output: bianchi6_EL.pkl.')
h('evol/bianchi_run.py', 'Integrator for bianchi_EL.pkl', 'Sec. 4.2', 'Solves the Euler-Lagrange equations for the accelerations and integrates (solve_ivp).')
h('evol/bianchi6_run.py', 'Integrator for bianchi6_EL.pkl', 'Sec. 4.2', 'As bianchi_run.py with tensor torsion.')
h('evol/bianchi_cases.py', 'Anisotropic decay runs', 'Sec. 4.2-4.3 (end states, vacuum C of the status report)', 'Cases of bianchi_run. Output: bianchi_res.pkl.')
h('evol/b6_cases.py', 'Anisotropic decay runs with tensor torsion', 'Sec. 4.2-4.3', 'Cases of bianchi6_run. Output: b6_res.pkl.')
h('evol/b6_check.py', 'Late-time rates of the anisotropic runs', 'Sec. 4.2', 'Evaluates the rates at the end of b6 runs.')
h('evol/fixed.py', 'Anisotropic fixed point (vacuum C)', 'Sec. 4.3 (status of anisotropic end states)', 'fsolve for constant rates (p, q, u, v, w, x). Output: fixedC.pkl.')
h('evol/figs_new.py', 'Figures of the nonlinear decays', 'Figures of earlier drafts (decays of flat space and of the q = 0 state, kinetic matrix); not used in V09', 'Matplotlib; writes into paper/.')

# ----------------------------------------------------------------------------- ghost: full homogeneous nonlinear system (V09)
h('ghost/hom.py', 'Full homogeneous nonlinear CCGG system (general tetrad and connection)', 'Sec. 4.4 (nonlinear stability), App. F',
  'Lagrangian of all homogeneous fields in temporal gauge, differentiated by JAX; autonomous form by degree-3 homogeneity; '
  'the 10 constraints are the equations of e^i_0 and w_ij0.')
h('ghost/spec.py', 'Linear spectrum of the full homogeneous system on vacuum B', 'Sec. 4.4 (reproduces the exponents of Table 3)',
  'Jacobian at the fixed point restricted to the kernel of the linearised constraints; eigenvalues grouped into multiplets.')
h('ghost/gauge_check.py', 'The zero eigenvalues are coordinate gauge', 'Sec. 4.4',
  'Shows that the nine zero modes are spanned by the constant coordinate transformations x^a -> M^a_b x^b.')
h('ghost/evolve.py', 'Driver: projection onto the constraints, integration, invariants', 'Sec. 4.4, App. F',
  'Newton (minimum-norm) projection onto the constraint surface, DOP853 integration with guards, Lorentz-invariant diagnostics.')
h('ghost/ghost_runs.py', 'Nonlinear evolution of B with the spin-1 ghost excited', 'Sec. 4.4 (basin of B)',
  'Perturbs B along the ghost multiplet, ghost plus positive-energy singlet, or randomly, with growing amplitude.',
  'python3 ghost_runs.py lam ghost|ghost+pos|random seed T eps1,eps2,...')
h('ghost/other_states.py', 'Same test for torsion-free de Sitter and the q = 0 state', 'Sec. 4.4', 'Ghost and random perturbations.', 'python3 other_states.py dS0.40|q0g3=3 seed')
h('ghost/mod_flat.py', 'Flat spacetime of the modified theory with its ghosts excited', 'Sec. 4.4, Sec. 7.2',
  'No expansion, hence no damping: long nonlinear runs with the oscillating multiplets excited.', 'python3 mod_flat.py amp1,amp2 T')
h('ghost/test_bg.py', 'Check that B and de Sitter are exact fixed points', 'App. F', 'Residual of the equations and of the constraints on the backgrounds.')
h('ghost/battery.sh', None, None, None)  # shell driver, no header

# ----------------------------------------------------------------------------- mod: modified torsion term, static and homogeneous
h('mod/static_c3.py', 'Static spherically symmetric reduction with the general torsion term', 'Sec. 5.1, Sec. 7.4, App. H',
  'Full 12-function static ansatz with c1 S^2 + c2 S.S\' + c3 v^2 (c2 = c3 = 0 is CCGG). Output: static_Ld.pkl, static_EL_c3.pkl.')
h('mod/flrw_c3.py', 'Homogeneous isotropic reduction with the general torsion term', 'Sec. 7.3', 'As cosmo/flrw.py with c1, c2, c3. Output: flrw_c3.pkl.')
h('mod/sector.py', 'Static parity-even sector of the modified theory', 'Sec. 7.4', 'Restricts static_EL_c3.pkl to {F, G, w1, w5} and checks against the CCGG equations. Output: sector_eqs.pkl.')
h('mod/centre.py', 'Regular-centre expansion of the sector', 'Sec. 7.4', 'Lowest orders of the sector equations at r = 0. Output: centre_series.pkl.')
h('mod/series2.py', 'Regular-centre series as functions', 'Sec. 7.4', 'Lambdified series of centre_series.pkl in terms of k0, q0. Output: series_fun.pkl.')
h('mod/ode.py', 'First-order radial ODE of the sector', 'Sec. 7.4', 'Builds the numerical right-hand side and checks that the equations are linear in the second derivatives. Writes only the marker file ode_ok. The stored right-hand side comes from build2.py.')
h('mod/build2.py', 'Numerical right-hand side of the radial ODE, stored with dill', 'Sec. 7.4', "Substitutes the couplings into sector_eqs.pkl, writes the equations as A(r,Y) Y'' = b(r,Y) together with the constraint, lambdifies A, b and the constraint with common-subexpression elimination and stores the three functions with dill. Output: odefun_<g1>_<g3>_<c3>.pkl, read by shoot2.py. The stored file holds Python byte code, so regenerate it when the Python version changes (about a second).", 'python3 build2.py 1 3 -2')
h('mod/shoot.py', 'Shooting from a regular centre (first version)', 'Sec. 7.4', 'Integrates from the series start for given (k0, q0).')
h('mod/shoot2.py', 'Shooting from a regular centre', 'Sec. 7.4', 'Final shooting code used for the scan.')
h('mod/scan.py', 'Scan of regular-centre data (k0, q0)', 'Sec. 7.4 (no asymptotically flat regular solution, 31 x 31 grid)',
  'Shoots on a grid, classifies the outcome by the growing amplitudes. Output: scan_<part>.pkl.', 'python3 scan.py part k0min k0max q0min q0max')
h('mod/analyse.py', 'Map of the scan outcomes', 'Sec. 7.4', 'Prints the outcome classes of scan_*.pkl as a table.')
h('mod/boundary.py', 'Boundaries between outcome classes', 'Sec. 7.4', 'Bisection in q0 at fixed k0 between the classes found by scan.py.')

# ----------------------------------------------------------------------------- bh: CCGG black holes
h('bh/ef_derive.py', 'Static reduction in Eddington-Finkelstein coordinates, lambda = 0', 'Sec. 5.5, App. F',
  'General 2D vierbein in (v, r), parity-even connection; CCGG sample couplings. Output: ef_EL.pkl.')
h('bh/ef_derive_lam.py', 'Static reduction in Eddington-Finkelstein coordinates, general lambda', 'Sec. 5.5, eq. (EFframe), App. F',
  'As ef_derive.py with symbolic lambda; nine reduced Euler-Lagrange equations. Output: ef_EL_lam.pkl.')
h('bh/ef_check.py', 'Exact solutions in the horizon-regular frame', 'Sec. 5.5, App. F',
  'Verifies that Schwarzschild-de Sitter and vacuum B solve the equations of ef_EL.pkl; shared by guess.py.')
h('bh/guess.py', 'Initial guesses for the black-hole search', 'Sec. 5.5', 'Schwarzschild-de Sitter metric with K = H^2 plus the torsion of B. Output: guess.pkl.')
h('bh/bhL.py', 'Core module: residuals, series and frame conversion', 'Sec. 5.5, App. F',
  'Lambdified residuals of ef_EL_lam.pkl; Series (Taylor coefficients on a circle by FFT); derivs (least squares for '
  'the highest derivatives); conv_out_to_in (frame conversion of App. G); vacB (vacuum B).')
h('bh/contL.py', 'Two-sided shooting', 'Sec. 5.5, App. F (Fig. shooting)',
  'Shooter: horizon series at r_h and at r_c, DOP853 integration to r_m, matching residual F(w, lambda).')
h('bh/branch.py', 'Schwarzschild-de Sitter reference and bifurcation vector', 'Sec. 5.5, App. F', 'sds(lam); SVD of the matching Jacobian. Output: bif.pkl.')
h('bh/newton_core.py', 'Newton/Broyden corrector', 'App. F', 'correct(): Newton with finite-difference Jacobian (step 1e-3 in lambda), Broyden updates.')
h('bh/cont_clean.py', 'Branch points at prescribed alpha', 'Sec. 5.5 (Fig. 18a)', 'Sequential continuation in the numerical coordinate alpha.', 'python3 cont_clean.py out.pkl a1 a2 ...')
h('bh/cont_clean2.py', 'Branch points at prescribed alpha (second pass)', 'Sec. 5.5', 'As cont_clean.py from stored starts.', 'python3 cont_clean2.py out.pkl a1 a2 ...')
h('bh/cont_rh.py', 'Branch in the horizon radius', 'Sec. 5.5 (Fig. 18b)', 'Continuation in r_h at fixed alpha = 0.03.', 'python3 cont_rh.py out.pkl rh1 rh2 ...')
h('bh/cont_rh2.py', 'Branch in the horizon radius (second pass)', 'Sec. 5.5', 'As cont_rh.py.', 'python3 cont_rh2.py out.pkl rh1 rh2 ...')
h('bh/polish.py', 'Re-convergence of branch points', 'Sec. 5.5, App. F', 'Newton to |F| <= 3e-10. Output: pol_A.pkl, pol_R2.pkl.', 'python3 polish.py out.pkl in1.pkl ...')
h('bh/polish2.py', 'Re-convergence from shifted lambda', 'App. F', 'Fresh Jacobian with resolved lambda column for stuck points.', 'python3 polish2.py in.pkl out.pkl')
h('bh/lamtest.py', 'Is lambda determined at fixed alpha?', 'App. F', 'Restarts Newton from shifted lambda.', 'python3 lamtest.py pol_A.pkl 0.3 shifts...')
h('bh/robust.py', 'Robustness of a branch point', 'App. F', 'Varies the matching radius and the series order.', 'python3 robust.py rm|N value')
h('bh/lsqres.py', 'Consistency of all nine equations', 'App. F', 'Residual of the least-squares solve for the highest derivatives along a solution.')
h('bh/farfield2.py', 'Beyond the cosmological horizon', 'Sec. 5.5 (Fig. 18c)', 'Integrates the hairy solutions past r_c. Output: farfield2.pkl.')
h('bh/prof_acc.py', 'Accurate profiles of hairy black holes', 'Sec. 5.5 (Fig. 19)', 'Dense profiles of metric and contortion. Output: prof_*.pkl.')
h('bh/testpart.py', 'Test-particle observables', 'Sec. 5.5, Table 8 and Fig. 21', 'Mass function, photon sphere, static radius, shadow, redshift, surface gravities. Output: testpart.pkl.')
h('bh/bhB.py', 'Direct search for a black hole inside vacuum B', 'Sec. 5.5, App. F (stalls)', 'Newton/Broyden with Levenberg-Marquardt fallback from SdS + torsion of B.',
  'python3 bhB.py lam rh rm [out.pkl]')
h('bh/bhB_diag.py', 'Diagnostics of the search inside B', 'App. F', 'Residual structure of the guess at small r_h.')
h('bh/figs_v04.py', 'Figures of the CCGG hairy branch (V04 layout)', 'Fig. 9 (de Sitter masses); earlier layout of Figs. 18 and 19', 'Matplotlib; writes into paper/.')
h('bh/figs_v08.py', 'Figures of the CCGG hairy branch against chi', 'Figs. 18 and 19', 'Same as figs_v04 with the hair parameter chi = Delta a2(r_h).')
h('bh/ansatz.py', 'Gradient ansatz of vector torsion in the static equations', 'Sec. 5.4 (vector torsion is a gradient)', 'Output: grad_eqs.pkl.')
h('bh/checkB.py', 'Vacuum B in static form', 'Sec. 5.4, eq. (ABstatic)', 'Checks the static form of B in grad_eqs.pkl.')
h('bh/sds_test.py', 'Can the metric be Schwarzschild-de Sitter with vector torsion?', 'Sec. 5.4 (item 1)', 'Reduces grad_eqs.pkl on F^2 = 1/G^2 = 1 - r_s/r - K r^2. Output: sds_red.pkl.')
h('bh/sds_test2.py', 'Polynomial conditions r_s beta = 0, r_s = 0', 'Sec. 5.4 (item 1)', 'Output: sds_polys.pkl.')
h('bh/sector6.py', 'Parity-even sector {F, G, w1, w2, w3, w5}', 'Sec. 5.4 (item 3)', 'Output: sector6_eqs.pkl.')
h('bh/vec_eqs.py', 'Vector-torsion equations of the static sector', 'Sec. 5.4 (item 2)', 'Output: vec_eqs.pkl.')
h('bh/nullcount.py', 'Local dimension of static solutions near B (gradient ansatz)', 'Sec. 5.4 (items 2, 3)', 'Taylor series of the linearised equations at r0, rank of the null space.', 'python3 nullcount.py sector order')
h('bh/nullcount2.py', 'Local dimension near B, vector torsion', 'Sec. 5.4 (two-parameter family)', 'As nullcount.py with mpmath at 60 digits.', 'python3 nullcount2.py sector order')
h('bh/nullcount3.py', 'Local dimension near B, full parity-even sector', 'Sec. 5.4 (eleven-parameter family)', 'As nullcount2.py.', 'python3 nullcount3.py sector order')
h('bh/ef_count.py', 'Local dimension at a regular point or a Killing horizon', 'Sec. 5.5 (parameter count 8 / 5 / 5)',
  'Unknown Taylor coefficients up to order N+2, equations up to order N, rank of the null space on orders 0..K.', 'python3 ef_count.py bg')
h('bh/ef_count2.py', 'Parameter count, general backgrounds', 'Sec. 5.5', 'As ef_count.py with background and point as arguments.', 'python3 ef_count2.py bg r0 N')
h('bh/ef_count3.py', 'Parameter count at the cosmological horizon of B', 'Sec. 5.5', 'As ef_count2.py with exact arithmetic.', 'python3 ef_count3.py bg r0 N')
h('bh/ef_Bbg.py', 'Vacuum B as background for ef_count', 'Sec. 5.5', 'Small helper loading Bout.pkl.')

# ----------------------------------------------------------------------------- bhm: modified theory black holes and RZ
h('bhm/ef_derive_mod.py', 'Static EF reduction for the modified theory', 'Sec. 7.5, App. F', 'Example point g1 = 1, c1 = 3/2, c2 = 0, c3 = -2. Output: ef_EL_mod.pkl.')
h('bhm/bhL.py', 'Core module (copy of bh/bhL.py for the modified theory)', 'Sec. 7.5', 'Reads ef_EL_mod.pkl; vacuum B uses Z = g3 + 3 c3.')
h('bhm/contL.py', 'Two-sided shooting (modified theory)', 'Sec. 7.5', 'Copy of bh/contL.py.')
h('bhm/branch.py', 'SdS reference (modified theory)', 'Sec. 7.5', 'Copy of bh/branch.py.')
h('bhm/ef_check.py', 'Exact solutions, modified theory', 'Sec. 7.5', 'Copy of bh/ef_check.py.')
h('bhm/guess.py', 'Initial guesses, modified theory', 'Sec. 7.5', 'Copy of bh/guess.py. Output: guess.pkl.')
h('bhm/check_mod.py', 'Exact solutions of the modified theory', 'Sec. 7.5', 'Residuals of Schwarzschild-de Sitter and vacuum B, 1e-14.')
h('bhm/asym_eigs.py', 'Yukawa modes at large r', 'Sec. 7.5 (m = 0.577, 0.500, 0.408)', 'Eigenvalues of the radial ODE linearised around Schwarzschild at large r.')
h('bhm/lin0.py', 'Static zero modes of Schwarzschild at lambda = 0', 'Sec. 7.5 (r_b = 0.804)', 'Determinant of growing-mode coefficients x horizon perturbations vs r_h. Output: lin0_scan.pkl.')
h('bhm/lin0_bisect.py', 'Roots of the zero-mode determinant', 'Sec. 7.5', 'Bisection; checks with L = 20, 30. Output: lin0_roots.pkl.')
h('bhm/lin0_mode.py', 'Profiles of the zero modes', 'Sec. 7.5', 'Output: lin0_modes.pkl.')
h('bhm/nonlin0.py', 'Nonlinear asymptotically flat hairy branch', 'Sec. 7.5', 'Unknowns (sigma_1, a1_1, a2_1, Q_1, r_h); no growing Yukawa modes at R = r_h + L, sigma(r_h) = 1, amplitude.')
h('bhm/nl_redo.py', 'Extended hairy branch with corrected asymptotics', 'Sec. 7.5, Fig. 28', 'Adaptive continuation from the bifurcation. Output: nlB_pos.pkl, nlB_neg.pkl.', 'python3 nl_redo.py out.pkl sign Amax')
h('bhm/obs0.py', 'Observables of the hairy branch (V06)', 'Sec. 7.5', 'Mass from fitted Yukawa tails, surface gravity, photon sphere. Output: obs0.pkl.')
h('bhm/obs1.py', 'Observables, Wald entropy and first law', 'Sec. 7.5 (Figs. 28 b and 29 b-d, Wald entropy and first law)', 'Output: obs1.pkl.')
h('bhm/ent_derive.py', 'Wald entropy density', 'Sec. 7.5, eq. (Wald)', 'Derivative of the reduced Lagrangian with respect to R^{01}_{vr}. Output: ent_D.pkl.')
h('bhm/firstlaw0.py', 'First law along the branch', 'Sec. 7.5', 'dM = T dS_W along the branch. Output: firstlaw0.pkl.')
h('bhm/thermo1.py', 'Entropy at equal mass', 'Sec. 7.5', 'Integrated first law; mass maximum chi_f. Output: thermo1.pkl.')
h('bhm/entropy_error_check.py', 'Error estimate of the entropy at equal mass and of the first-law test',
  'Sec. 7.5 (Wald entropy and first law, Fig. 29 d), App. F',
  'Re-extracts M and T_H along the stored hairy branch with four far-field fits and integrates dS = dM/T_H with three '
  'interpolations; points whose outer integration does not reproduce the stored mass to 1e-5 are dropped. Output: '
  'entropy_error_check.out.', 'python3 entropy_error_check.py > entropy_error_check.out')
h('bhm/svd_mod.py', 'Stable de Sitter window of the modified theory: SdS matching operator', 'Sec. 7.5', 'Singular values vs lambda.', 'python3 svd_mod.py rh rm lam1 lam2 ...')
h('bhm/svd_mod_rh.py', 'Same in r_h', 'Sec. 7.5', 'Singular values vs r_h.', 'python3 svd_mod_rh.py lam rm_fraction rh1 rh2 ...')
h('bhm/fig_mod.py', 'Figure of the modified-theory branch (V06 layout)', 'Fig. 28 (earlier layout)', 'Matplotlib.')
h('bhm/fig_mod7.py', 'Figure of the modified-theory branch against chi', 'Fig. 28', 'Matplotlib; writes into paper/.')
h('bhm/rz_map.py', 'Rezzolla-Zhidenko coefficients and shadow', 'Sec. 8, Fig. 31',
  'N^2 = h/sigma_inf^2, B = sigma/sigma_inf; epsilon, horizon values a1, b1, truncation errors, exact shadow. Output: rz_map.pkl.')
h('bhm/rz_fit.py', 'Global least-squares RZ coefficients', 'Sec. 8, Table 10', 'Fits with one to three terms, a2 >= -0.95. Output: rz_fit.pkl.')

# ----------------------------------------------------------------------------- tdep, sds, interior: radial stability
h('tdep/tdep_derive.py', 'Linearised time-dependent spherically symmetric equations', 'Sec. 5.5, Sec. 7.5, App. F',
  'Fields of (v, r), perturbations F(r) exp(Omega v) in the ingoing gauge around a static background. Output: tdep_<theory>.pkl.',
  'python3 tdep_derive.py mod|ccgg|ccgg3')
h('tdep/tdep_num.py', 'Numerics for radial perturbations', 'App. F', 'Coefficient functions, gauge mode, horizon series (regular_space, regular_pivot).')
h('tdep/tdep_det.py', 'Radial modes of Schwarzschild in the modified theory: det(Omega)', 'Sec. 7.5', 'Determinant of the matching problem.', 'python3 tdep_det.py rh Om1 Om2')
h('tdep/tdep_cx.py', 'Smooth determinant (complex Omega)', 'App. F', 'Analytic basis and projections; Muller root finding; pivot_c, det_c, RHO_F.')
h('tdep/tdep_check.py', 'Background residuals and the Omega = 0 limit', 'App. F', 'Residuals 1e-16 on Schwarzschild; Omega = 0 equals the static Jacobian.')
h('tdep/tdep_gauge2.py', 'The gauge mode', 'App. F', 'Residual of the residual-gauge perturbation.')
h('tdep/tdep_count2.py', 'Counts of regular solutions', 'App. F', 'Number of regular horizon solutions for N = 12, 16.')
h('tdep/hairy_det.py', 'Radial modes of the hairy black holes (determinant)', 'Sec. 7.5', 'Sign changes of the pivot-basis determinant.', 'python3 hairy_det.py A')
h('tdep/hairy_modes.py', 'Backgrounds for hairy black holes', 'Sec. 7.5', 'make_bg from the bhm series and dense output.')
h('tdep/modes_conv.py', 'Converged radial-mode scans', 'Sec. 7.5, Fig. 29', 'Pivot circle 0.1 r_h, N = 24; families 1 and 2.', 'python3 modes_conv.py schw | hairy A1 A2 ...')
h('tdep/tiny_f1.py', 'Slow modes near r_b', 'Sec. 7.5', 'Resolves Omega >= 1e-4.')
h('tdep/fam2_more.py', 'Family 2 for small and large r_h', 'Sec. 7.5 (Omega ~ 0.75 kappa)', 'Scans of family 2.')
h('tdep/sixth.py', 'Second static zero mode r_* = 3.306', 'Sec. 7.5 (M_* = 4.11 M_b)', 'Sixth singular value of the static series vanishes linearly.')
h('sds/sds_modes.py', 'Radial modes of Schwarzschild-de Sitter', 'Sec. 5.5 (radial stability), App. F',
  'Regular at the black-hole horizon, outgoing (r_c - r)^s at the cosmological horizon, matched at sqrt(r_h r_c); smallest singular value.')
h('sds/sds_test1.py', 'Exponents at the cosmological horizon', 'App. F', 'Validation.')
h('sds/sds_test2.py', 'Modified theory at lambda = 0.002 reproduces the flat families', 'App. F', 'Validation.')
h('sds/ccgg_scan.py', 'CCGG mode scan at one horizon radius', 'Sec. 5.5', '34 values of Omega, several lambda.', 'python3 ccgg_scan.py ccgg 0.3 0.36,0.40')
h('sds/ccgg_scan2.py', 'CCGG mode scans for (r_h, lambda) pairs', 'Sec. 5.5 (13 black holes, all unstable; g3 = 3)', '', 'python3 ccgg_scan2.py ccgg|ccgg3 0.3:0.40 ...')
h('sds/ccgg_robust.py', 'Robustness of the CCGG modes', 'App. F', 'Number of terms and matching radius.')
h('sds/ccgg_robust2.py', 'Robustness at r_h = 0.8', 'App. F', 'As ccgg_robust.py.')
h('sds/ccgg_fill.py', 'Refinement of selected modes', 'Sec. 5.5', 'Bounded minimisation around the scan minima.')
h('sds/small_bh.py', 'Small-black-hole limit of the fast CCGG modes', 'Sec. 5.5 (Omega/kappa_h -> 0.926, 1.930)', 'Follows the modes to r_h = 0.08, 0.04.')
h('sds/fine_g3.py', 'Fine scan in Omega/kappa_h', 'Sec. 5.5 (second coupling), App. F', '103 values between 0.05 and 2.6.', 'python3 fine_g3.py ccgg3|ccgg rh lam')
h('sds/refine_g3.py', 'Refinement of the fine-scan minima', 'App. F', 'Bounded minimisation of log(smallest singular value).', 'python3 refine_g3.py ccgg3 rh lam c1,c2,...')
h('interior/interior.py', 'Interiors of the black holes', 'Sec. 7.5 (no regular core)', 'Inward integration from the horizon towards r = 0.', 'python3 interior.py mod|ccgg')
h('interior/interior_seg.py', 'Interior segments', 'Sec. 7.5', 'Integration in segments for selected branch points.')

# ----------------------------------------------------------------------------- figures
h('figures/figs.py', 'Figures of the homogeneous vacua', 'Figs. 8 (bifurcation diagram of CCGG), 10 (stability chart), 27 (modified theory)', 'Matplotlib; writes into paper/.')
h('figures/figs2.py', 'Figures of masses, evolution and window', 'Figs. 6 (masses), 7 (nonlinear evolution), 26 (stable window)', 'Matplotlib.')
h('figures7/fig_ccggstab.py', 'Radial stability of CCGG black holes', 'Fig. 22', 'Data from ccgg_modes.pkl.')
h('figures7/modes_mod_data.py', 'Data of the modified-theory radial modes', 'Fig. 29', 'Output: modes_mod.pkl.')
h('figures7/fig_modstab.py', 'Radial stability of the modified-theory black holes', 'Fig. 29', 'Run from code/bhm.')
h('figures8/fig_rz.py', 'Rezzolla-Zhidenko figure', 'Fig. 31', 'Reads rz_map.pkl.')

h('ghost/summarise.py', 'Basin of vacuum B from the battery of runs', 'Sec. 4.4 (bounds 1.15, 3.1, near lambda_c)',
  'Reads gr_*.pkl and classifies each run by the initial |dH|/H, sigma^2/H^2 and |d(S.S)|/|S.S|; a run counts as returned if it ended '
  'normally with all deviations below 1e-3 (slow modes may still be decaying).')
h('ghost/ghost_series.py', 'Time series of ghost-excited evolutions', 'Fig. 14a', 'Five amplitudes at lambda = 0. Output: ghost_series.pkl.')
h('figures9/fig_ghost.py', 'Figure of the nonlinear ghost test', 'Fig. 14', 'Panel (a) from ghost_series.pkl, panel (b) from gr_*.pkl; writes into paper/.')

h('figures10/fig_ghost_toy.py', 'Toy model of a ghost: runaway without expansion, decay with expansion', 'Fig. 12 (Sec. 4.4)',
  'Ordinary oscillator x (frequency w) and ghost y (2w) coupled by g x^2 y; integrated with and without the friction 3H d/dt.')
h('figures10/fig_rz_profile.py', 'Hair of the strongest black hole in Rezzolla-Zhidenko form', 'Fig. 32 (Sec. 8.3)',
  'A~(x) exact, from the horizon expansion and from the fits; N^2 - (1 - 2M/r) against r/r_h.', 'python3 ../figures10/fig_rz_profile.py   (run from code/bhm)')

h('cosmo/planewave_svd.py', 'Largest amplification of all initial data of a plane-wave block (singular values of the evolution map)',
  'Sec. 4.5 (Table 5), App. G (eq. pwnorm)',
  'Integrates a basis of the constraint surface of the exact system (planewave_exact.mpl) with Radau and projection, in '
  'the physical (Douglis-Nirenberg) norm or with equal weights; prints max G, G after the first Hubble time and the final '
  'G. Output: planewave_svd_<tag>_<norm>_x<x0>.pkl.', 'python3 planewave_svd.py X0 X1 NORM TAG [TAG ...]')
h('cosmo/planewave_svd_battery.sh', None, None, None)  # shell driver of planewave_svd.py, header in the file
h('cosmo/planewave_highfreq.py', 'High-frequency structure of the exact plane-wave systems', 'Sec. 4.5, App. G',
  'Condition number of the eigenvector matrix and largest real part of the eigenvalues of the scaled system on the '
  'constraint surface for x = 1e2 ... 1e6, equal and physical weights. Output: planewave_highfreq.out.',
  'python3 planewave_highfreq.py > planewave_highfreq.out')
