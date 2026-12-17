# === CCGG semiclassical vacua, draft V12 ===
# ghost/ghost_series.py
# Time series of ghost-excited evolutions
# Paper:  Fig. 14a
# Method: Five amplitudes at lambda = 0. Output: ghost_series.pkl.
# Run:    python3 ghost_series.py   (from code/ghost/)
# ============================================================
# Time series for Fig. (ghost): vacuum B at lambda = 0 with the spin-1 ghost multiplet excited, several amplitudes.
# Stores |dH|/H, sigma/H and |d(S.S)|/|S.S| along each solution. Output: ghost_series.pkl.
import numpy as np, pickle, jax.numpy as jnp
from evolve import Run
from spec import Bstate
g1=7/3; g3=5/7; lam=0.0
H,Hw=Bstate(g1,g3,lam); R=Run(g1,g3,lam,H,Hw)
osc=sorted([w for w in R.w if w.imag>1e-3 and abs(w.real+1.5*H)<1e-3],key=lambda z:z.imag)
V=R.modes(osc[0]); rng=np.random.default_rng(1); c=rng.normal(size=V.shape[1])+1j*rng.normal(size=V.shape[1])
v=np.real(V@c); v/=np.max(np.abs(v[:30]))
out={'H':H,'runs':[]}
for eps in (0.01,0.1,0.3,1.0,2.0):
    Z,_=R.project(R.Z0+eps*v); sol=R.evolve(Z,40.0,npts=401)
    rows=[]
    for k in range(sol.y.shape[1]):
        d=R.diag(sol.y[:,k]); rows.append((sol.t[k],abs(d['dH'])/H,np.sqrt(max(d['sh2'],0))/H,abs(d['dSS'])/abs(R.sc0['SS'])))
    out['runs'].append((eps,np.array(rows))); print(eps,rows[0][1:],rows[-1][1:],flush=True)
pickle.dump(out,open('ghost_series.pkl','wb'))
