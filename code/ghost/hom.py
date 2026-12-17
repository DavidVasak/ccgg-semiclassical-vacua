# === CCGG semiclassical vacua, draft V12 ===
# ghost/hom.py
# Full homogeneous nonlinear CCGG system (general tetrad and connection)
# Paper:  Sec. 4.4 (nonlinear stability), App. F
# Method: Lagrangian of all homogeneous fields in temporal gauge, differentiated by JAX; autonomous form by
#         degree-3 homogeneity; the 10 constraints are the equations of e^i_0 and w_ij0.
# Run:    python3 hom.py   (from code/ghost/)
# ============================================================
# Full homogeneous (Bianchi I) nonlinear CCGG with general tetrad and connection, temporal gauge.
# Conventions follow evol/bianchi.py:  L = det(e) [ -g1/4 R_ijkl R^ijkl - 1/2 (R + 2 lam) + c1 S_ikl S^ikl ],  Mp = 1,
# CCGG: c1 = g3/2 (c2 = c3 = 0); optional c2, c3 for the modified theory (S_ikl S^lki and v_i v^i).
# Dynamical variables q: tetrad e^i_a (i = 0..3, a = 1..3, 12) and connection w_{ij a} (i < j, 18).
# Gauge: e^i_0 = delta^i_0 (lapse 1, no shift), w_{ij 0} = 0. Their equations are the 10 constraints.
# Homogeneity of degree 3 of L under q -> s q makes the system autonomous in q~ = exp(-h t) q.
import jax, jax.numpy as jnp, numpy as np
jax.config.update('jax_enable_x64', True)
ETA = jnp.diag(jnp.array([1., -1., -1., -1.]))
PAIRS = [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
NQ = 30

def unpack(q):
    """q -> (E[i,a] for a = 1..3, Wl[i,j,a] lower antisymmetric)."""
    E = q[:12].reshape(4,3)
    w = q[12:].reshape(6,3)
    Wl = jnp.zeros((4,4,3))
    for k,(i,j) in enumerate(PAIRS):
        Wl = Wl.at[i,j,:].set(w[k]); Wl = Wl.at[j,i,:].set(-w[k])
    return E, Wl

def lagr(q, qd, E0, W0, pars):
    """Lagrangian with general e^i_0 = E0 (4) and w_{ij0} = W0 (6), for the constraints."""
    g1, c1, c2, c3, lam = pars
    E, Wl = unpack(q); Ed, Wld = unpack(qd)
    W0l = jnp.zeros((4,4))
    for k,(i,j) in enumerate(PAIRS):
        W0l = W0l.at[i,j].set(W0[k]); W0l = W0l.at[j,i].set(-W0[k])
    # full tetrad e[i,mu] and its time derivative
    e = jnp.concatenate([E0[:,None], E], axis=1)
    ed = jnp.concatenate([jnp.zeros((4,1)), Ed], axis=1)
    wl = jnp.concatenate([W0l[:,:,None], Wl], axis=2)          # w_{ij mu}
    wld = jnp.concatenate([jnp.zeros((4,4,1)), Wld], axis=2)
    om = jnp.einsum('ik,kjm->ijm', ETA, wl)                    # w^i_{j mu}
    omd = jnp.einsum('ik,kjm->ijm', ETA, wld)
    # d_mu only in time: D[...,mu,nu] = d_mu X_nu - d_nu X_mu with d_0 X = Xdot
    dW = jnp.zeros((4,4,4,4)).at[:,:,0,:].set(omd).at[:,:,:,0].add(-omd)   # d_m w_n - d_n w_m
    R = dW + jnp.einsum('ikm,kjn->ijmn', om, om) - jnp.einsum('ikn,kjm->ijmn', om, om)
    de = jnp.zeros((4,4,4)).at[:,:,0].set(ed).at[:,0,:].add(-ed)   # d_n e_m - d_m e_n  (index order i,m,n)
    S = 0.5*(de + jnp.einsum('ijn,jm->imn', om, e) - jnp.einsum('ijm,jn->imn', om, e))
    ei = jnp.linalg.inv(e)                                     # ei[mu,k]
    Rf = jnp.einsum('ijmn,mk,nl->ijkl', R, ei, ei)
    Sf = jnp.einsum('imn,mk,nl->ikl', S, ei, ei)
    d = jnp.diag(ETA)
    RR = jnp.einsum('i,j,k,l,ijkl->', d, d, d, d, Rf**2)
    SS = jnp.einsum('i,k,l,ikl->', d, d, d, Sf**2)
    Sl = jnp.einsum('i,ikl->ikl', d, Sf)                       # S_{ikl} all lower
    Su = jnp.einsum('i,k,l,ikl->ikl', d, d, d, Sl)             # all upper
    SX = jnp.einsum('ikl,lki->', Sl, Su)
    v = jnp.einsum('iki->k', Sf)                               # v_k = S^i_{k i}
    vv = jnp.einsum('k,k->', d, v**2)
    Rs = jnp.einsum('j,ijij->', d, Rf)
    return jnp.linalg.det(e)*(-g1/4*RR - 0.5*(Rs + 2*lam) + c1*SS + c2*SX + c3*vv)

E0STD = jnp.array([1., 0., 0., 0.]); W0STD = jnp.zeros(6)

def make_system(pars, h):
    L = lambda q, qd: lagr(q, qd, E0STD, W0STD, pars)
    dLdq = jax.grad(L, 0); dLdqd = jax.grad(L, 1)
    M = jax.jacfwd(dLdqd, 1); N = jax.jacfwd(dLdqd, 0)
    def acc(q, qd):
        return jnp.linalg.solve(M(q,qd), dLdq(q,qd) - N(q,qd)@qd)
    def rhs(Z):
        qt, qtp = Z[:NQ], Z[NQ:]
        q, qd = qt, qtp + h*qt                                   # scale factor drops out (degree-3 homogeneity)
        qdd = acc(q, qd)                                         # = q~'' + 2h q~' + h^2 q~
        return jnp.concatenate([qtp, qdd - 2*h*qtp - h*h*qt])
    def cons(Z):
        qt, qtp = Z[:NQ], Z[NQ:]
        q, qd = qt, qtp + h*qt
        cE = jax.grad(lambda E0: lagr(q, qd, E0, W0STD, pars))(E0STD)
        cW = jax.grad(lambda W0: lagr(q, qd, E0STD, W0, pars))(W0STD)
        return jnp.concatenate([cE, cW])
    return jax.jit(rhs), jax.jit(cons), jax.jit(jax.jacfwd(rhs)), jax.jit(jax.jacfwd(cons))

def flrw_point(Hw, sgn=1.0):
    """q~ of the FLRW state: e^b_a = delta, w_{0b a} = sgn*Hw*delta_ab; q~' = 0."""
    E = np.zeros((4,3)); E[1:,:] = np.eye(3)
    w = np.zeros((6,3))
    for k,(i,j) in enumerate(PAIRS):
        if i == 0: w[k, j-1] = sgn*Hw
    return np.concatenate([E.ravel(), w.ravel(), np.zeros(NQ)])

# ---- invariants for diagnostics ----
def invariants(Z, pars, h):
    g1, c1, c2, c3, lam = pars
    qt, qtp = Z[:NQ], Z[NQ:]
    q, qd = qt, qtp + h*qt
    E, Wl = unpack(q); Ed, Wld = unpack(qd)
    # spatial metric gamma_ab = -g_ab, g = e^T eta e (with e^i_0 = delta)
    e = jnp.concatenate([E0STD[:,None], E], axis=1); ed = jnp.concatenate([jnp.zeros((4,1)), Ed], axis=1)
    g = e.T@ETA@e; gd = ed.T@ETA@e + e.T@ETA@ed
    # homogeneous slices: lapse^2 = 1/g^00, K_ab = -(1/2N)(d_t gamma_ab) with gamma = -g_ab (shift terms vanish for Bianchi I)
    gi = jnp.linalg.inv(g); N = 1/jnp.sqrt(gi[0,0])
    gam = -g[1:,1:]; gamd = -gd[1:,1:]
    K = 0.5/N*jnp.linalg.solve(gam, gamd)                      # K^a_b (expansion-positive)
    th = jnp.trace(K); sh2 = jnp.trace(K@K) - th**2/3
    return th/3, sh2

def scalars(Z, pars, h):
    """Lorentz scalars S.S, v.v, axial s.s, R, Ric^2, Riem^2."""
    g1, c1, c2, c3, lam = pars
    qt, qtp = Z[:NQ], Z[NQ:]
    q, qd = qt, qtp + h*qt
    E, Wl = unpack(q); Ed, Wld = unpack(qd)
    e = jnp.concatenate([E0STD[:,None], E], axis=1); ed = jnp.concatenate([jnp.zeros((4,1)), Ed], axis=1)
    wl = jnp.concatenate([jnp.zeros((4,4,1)), Wl], axis=2); wld = jnp.concatenate([jnp.zeros((4,4,1)), Wld], axis=2)
    om = jnp.einsum('ik,kjm->ijm', ETA, wl); omd = jnp.einsum('ik,kjm->ijm', ETA, wld)
    dW = jnp.zeros((4,4,4,4)).at[:,:,0,:].set(omd).at[:,:,:,0].add(-omd)
    R = dW + jnp.einsum('ikm,kjn->ijmn', om, om) - jnp.einsum('ikn,kjm->ijmn', om, om)
    de = jnp.zeros((4,4,4)).at[:,:,0].set(ed).at[:,0,:].add(-ed)
    S = 0.5*(de + jnp.einsum('ijn,jm->imn', om, e) - jnp.einsum('ijm,jn->imn', om, e))
    ei = jnp.linalg.inv(e)
    Rf = jnp.einsum('ijmn,mk,nl->ijkl', R, ei, ei); Sf = jnp.einsum('imn,mk,nl->ikl', S, ei, ei)
    d = jnp.diag(ETA)
    SS = jnp.einsum('i,k,l,ikl->', d, d, d, Sf**2)
    v = jnp.einsum('iki->k', Sf); vv = jnp.einsum('k,k->', d, v**2)
    Sl = jnp.einsum('i,ikl->ikl', d, Sf)
    eps = np.zeros((4,4,4,4))
    import itertools
    for p in itertools.permutations(range(4)): eps[p] = np.linalg.det(np.eye(4)[list(p)])
    ax = jnp.einsum('mikl,ikl->m', eps, Sl)/6                  # s^m up to index position
    ss = jnp.einsum('k,k->', d, ax**2)
    Ric = jnp.einsum('ijil->jl', Rf); Rs = jnp.einsum('j,jj->', d, Ric)
    Ric2 = jnp.einsum('j,l,jl->', d, d, Ric**2)
    RR = jnp.einsum('i,j,k,l,ijkl->', d, d, d, d, Rf**2)
    return dict(SS=float(SS), vv=float(vv), ss=float(ss), R=float(Rs), Ric2=float(Ric2), RR=float(RR))
