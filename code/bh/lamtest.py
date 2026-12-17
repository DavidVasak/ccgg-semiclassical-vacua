# === CCGG semiclassical vacua, draft V12 ===
# bh/lamtest.py
# Is lambda determined at fixed alpha?
# Paper:  App. F
# Method: Restarts Newton from shifted lambda.
# Run:    python3 lamtest.py pol_A.pkl 0.3 shifts...   (from code/bh/)
# ============================================================
# is lambda determined at fixed amplitude? restart Newton from shifted lambda
import sys, pickle, time; sys.path.insert(0,'../bh')
import branch, newton_core
from newton_core import *
f=sys.argv[1]; rr=float(sys.argv[2]); shifts=[float(x) for x in sys.argv[3:]]
pts=pickle.load(open(f,'rb'))['pts']; p=[q for q in pts if abs(q.get('rh',0.3)-rr)<1e-9][0]
branch.rh=rr; newton_core.rh=rr
for dl in shifts:
    t=time.time(); z,n,dd=correct(np.concatenate([p['w'],[10*(p['lam']+dl)]]),p['A'],p,tol=1e-10,maxit=30)
    print('rh=%.3f A=%.3f start lam %.5f -> lam=%.6f (orig %.6f) |F|=%.1e |dw|=%.2e %.0fs'%(rr,p['A'],p['lam']+dl,z[-1]/10,p['lam'],n,np.linalg.norm(z[:-1]-p['w']),time.time()-t),flush=True)
