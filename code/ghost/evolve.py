# === CCGG semiclassical vacua, draft V12 ===
# ghost/evolve.py
# Driver: projection onto the constraints, integration, invariants
# Paper:  Sec. 4.4, App. F
# Method: Newton (minimum-norm) projection onto the constraint surface, DOP853 integration with guards,
#         Lorentz-invariant diagnostics.
# Run:    python3 evolve.py   (from code/ghost/)
# ============================================================
import numpy as np, jax, jax.numpy as jnp, time, sys
from scipy.integrate import solve_ivp
from hom import *
from spec import Bstate

class Run:
    def __init__(self, g1, g3, lam, H, Hw, c2=0.0, c3=0.0, c1=None):
        self.pars=(g1, g3/2 if c1 is None else c1, c2, c3, lam); self.H=H
        self.rhs,self.cons,self.jac,self.jcons=make_system(self.pars,H)
        self.Z0=np.array(flrw_point(Hw))
        J=np.array(self.jac(jnp.array(self.Z0))); Jc=np.array(self.jcons(jnp.array(self.Z0)))
        U,S,Vt=np.linalg.svd(Jc); r=int(np.sum(S>1e-9*S[0])); self.Ker=Vt[r:].T
        Jr=np.linalg.lstsq(self.Ker,J@self.Ker,rcond=None)[0]
        w,V=np.linalg.eig(Jr); self.w=w; self.V=self.Ker@V      # eigenvectors in full space, constraint-tangent
        self.sc0=scalars(jnp.array(self.Z0),self.pars,H); self.inv0=invariants(jnp.array(self.Z0),self.pars,H)
        self._f=jax.jit(self.rhs)
    def modes(self, sigma, tol=1e-4):
        idx=[k for k in range(len(self.w)) if abs(self.w[k]-sigma)<tol]
        return self.V[:,idx]
    def project(self, Z, it=30):
        """Newton (min-norm) correction onto the constraint surface."""
        Z=np.array(Z,dtype=float)
        for _ in range(it):
            c=np.array(self.cons(jnp.array(Z)))
            if np.max(np.abs(c))<1e-13: break
            Jc=np.array(self.jcons(jnp.array(Z)))
            Z=Z-np.linalg.lstsq(Jc,c,rcond=1e-12)[0]
        return Z, float(np.max(np.abs(c)))
    def evolve(self, Z, T, npts=400, wall=120.0):
        """Integrate the autonomous system from Z to time T (DOP853). Stops at a runaway (|y| > 1e3), at a degenerate
        spatial tetrad, or when the wall-clock budget is used up; sol.why records the reason."""
        import time as _t
        t0=_t.time(); last=[0.0,np.array(Z,dtype=float)]
        class Budget(Exception): pass
        def f(t,y):
            if _t.time()-t0>wall: raise Budget()                       # wall-clock guard (not an event: events must be continuous)
            last[0],last[1]=t,y
            return np.asarray(self._f(jnp.array(y)))
        def blow(t,y): return 1e3-np.max(np.abs(y))                  # runaway of any component
        blow.terminal=True
        def degen(t,y): return abs(np.linalg.det(y[3:12].reshape(3,3)))-1e-8   # spatial tetrad e^b_a degenerate
        degen.terminal=True
        try:
            sol=solve_ivp(f,(0,T),Z,method='DOP853',rtol=1e-9,atol=1e-12,t_eval=np.linspace(0,T,npts),events=[blow,degen])
            sol.why='ok' if sol.status==0 else ('blow-up' if len(sol.t_events[0]) else 'degenerate tetrad' if len(sol.t_events[1]) else sol.message)
        except Budget:
            class S: pass
            sol=S(); sol.status=-2; sol.why='wall time'; sol.t=np.array([last[0]]); sol.y=np.array(last[1])[:,None]
        return sol
    def diag(self, Z):
        th,sh2=invariants(jnp.array(Z),self.pars,self.H); sc=scalars(jnp.array(Z),self.pars,self.H)
        c=np.max(np.abs(np.array(self.cons(jnp.array(Z)))))
        return dict(dH=float(th)-float(self.inv0[0]), sh2=float(sh2), dSS=sc['SS']-self.sc0['SS'], dR=sc['R']-self.sc0['R'],
                    dRR=sc['RR']-self.sc0['RR'], ss=sc['ss'], cons=float(c))
if __name__=='__main__':
    g1=7/3; g3=5/7; lam=float(sys.argv[1]) if len(sys.argv)>1 else 0.0
    H,Hw=Bstate(g1,g3,lam); R=Run(g1,g3,lam,H,Hw)
    t0=time.time(); R._f(jnp.array(R.Z0)); print('jit %.1fs'%(time.time()-t0))
    t0=time.time()
    for _ in range(100): R._f(jnp.array(R.Z0)).block_until_ready()
    print('per call %.2f ms'%((time.time()-t0)*10))
