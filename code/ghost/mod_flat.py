# === CCGG semiclassical vacua, draft V12 ===
# ghost/mod_flat.py
# Flat spacetime of the modified theory with its ghosts excited
# Paper:  Sec. 4.4, Sec. 7.2
# Method: No expansion, hence no damping: long nonlinear runs with the oscillating multiplets excited.
# Run:    python3 mod_flat.py amp1,amp2 T   (from code/ghost/)
# ============================================================
# Modified theory (g1 = 1, c1 = 3/2, c3 = -2, lam = 0): flat spacetime has three ghost multiplets and no Hubble friction.
# Linear spectrum on the constraint surface, then long nonlinear homogeneous evolutions with ghosts and normal modes excited.
import numpy as np, sys, time, pickle, jax.numpy as jnp
from evolve import Run
amp=[float(x) for x in sys.argv[1].split(',')] if len(sys.argv)>1 else [1e-3,3e-3,1e-2,3e-2]
T=float(sys.argv[2]) if len(sys.argv)>2 else 2000.0
R=Run(1.0,3.0,0.0,0.0,0.0,c1=1.5,c2=0.0,c3=-2.0)
print('|rhs| at flat = %.1e'%float(np.max(np.abs(np.array(R.rhs(jnp.array(R.Z0)))))))
groups=[]
for w in R.w:
    for g in groups:
        if abs(g[0]-w)<1e-6: g[1]+=1; break
    else: groups.append([w,1])
for w,m in sorted(groups,key=lambda g:(g[0].imag)): print('   sigma = %-24s x%d'%(np.round(w,5),m))
rng=np.random.default_rng(1)
def unit(v): v=np.real(v); return v/np.max(np.abs(v[:30]))
for a in amp:
    # excite only the oscillating (massive) multiplets, ghosts and normal modes alike; leave the massless sector
    # (zero eigenvalues: coordinate gauge and homogeneous Kasner-like drift) unexcited at first order
    osc=[k for k in range(len(R.w)) if abs(R.w[k].imag)>1e-6]
    v=unit(R.V[:,osc]@(rng.normal(size=len(osc))+1j*rng.normal(size=len(osc))))
    Z,cerr=R.project(R.Z0+a*v); t0=time.time()
    sol=R.evolve(Z,T,npts=2001,wall=900.0)
    nrm=np.max(np.abs(sol.y[:30]-R.Z0[:30,None]),axis=0)+np.max(np.abs(sol.y[30:]),axis=0)
    seg=[nrm[(sol.t>=t1)&(sol.t<t1+T/10)].max() for t1 in np.linspace(0,T*0.9,10) if np.any((sol.t>=t1)&(sol.t<t1+T/10))]
    print('amp=%g (oscillating modes only): max deviation per tenth of the run'%a, ' '.join('%.1e'%x for x in seg), ' end t=%.0f (%s) cons=%.0e %.0fs'%(sol.t[-1],sol.why,np.max(np.abs(np.array(R.cons(jnp.array(sol.y[:,-1]))))),time.time()-t0),flush=True)
