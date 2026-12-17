# === CCGG semiclassical vacua, draft V12 ===
# bh/robust.py
# Robustness of a branch point
# Paper:  App. F
# Method: Varies the matching radius and the series order.
# Run:    python3 robust.py rm|N value   (from code/bh/)
# ============================================================
# robustness of a branch point: matching radius and series order
import sys, pickle, time; sys.path.insert(0,'../bh')
import contL, branch, newton_core
from newton_core import *
mode=sys.argv[1]
p=[q for q in pickle.load(open('pol_A.pkl','rb'))['pts'] if abs(q['A']+0.37)<1e-6][0]
pl=dict(p)
if mode=='rm':
    newton_core.rm=float(sys.argv[2])
elif mode=='N':
    Nn=int(sys.argv[2]); contL.N=Nn
    pad=lambda d:np.concatenate([d,np.zeros((6,Nn+1-d.shape[1]))],axis=1)
    pl['dh']=pad(p['dh']); pl['dc']=pad(p['dc'])
t=time.time(); z,n,dd=correct(np.concatenate([p['w'],[10*p['lam']]]),p['A'],pl,tol=3e-10,maxit=40)
print('%s=%s: lambda=%.7f (reference %.7f, diff %+.1e) |F|=%.1e %.0fs'%(mode,sys.argv[2],z[-1]/10,p['lam'],z[-1]/10-p['lam'],n,time.time()-t),flush=True)
