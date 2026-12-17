# === CCGG semiclassical vacua, draft V12 ===
# bh/polish2.py
# Re-convergence from shifted lambda
# Paper:  App. F
# Method: Fresh Jacobian with resolved lambda column for stuck points.
# Run:    python3 polish2.py in.pkl out.pkl   (from code/bh/)
# ============================================================
# retry stuck points from a shifted lambda start (gives a fresh Jacobian with a resolved lambda column)
import sys, pickle, time; sys.path.insert(0,'../bh')
import branch, newton_core
from newton_core import *
IN=sys.argv[1]; OUT=sys.argv[2]
P=pickle.load(open(IN,'rb'))['pts']; out=[]
for p in P:
    if p['R']<=1e-8: out.append(p); continue
    branch.rh=p['rh']; newton_core.rh=p['rh']; best=None
    for dl in (0.006,-0.006):
        t=time.time(); res=correct(np.concatenate([p['w'],[10*(p['lam']+dl)]]),p['A'],p,tol=3e-10,maxit=40)
        if res is None: continue
        z,n,dd=res; print('rh=%.3f A=%+.3f start %+.3f: lam=%.6f |F|=%.1e %.0fs'%(p['rh'],p['A'],dl,z[-1]/10,n,time.time()-t),flush=True)
        if best is None or n<best[1]: best=(z,n,dd)
        if n<1e-8: break
    z,n,dd=best; out.append({'rh':p['rh'],'A':p['A'],'lam':z[-1]/10,'w':z[:-1],'dh':dd[0],'dc':dd[1],'R':n})
    pickle.dump({'pts':out},open(OUT,'wb'))
pickle.dump({'pts':out},open(OUT,'wb')); print('done')
