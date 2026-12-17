# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/cont_rh.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/cont_rh.py).
# ============================================================
# follow the hairy branch in the horizon radius at fixed hair amplitude A: lambda(r_h) ~ lambda_b(r_h)
# usage: python3 cont_rh.py out.pkl rh1 rh2 ...
import sys, pickle, time; sys.path.insert(0,'../bhm')
import branch, newton_core
from newton_core import *
OUT=sys.argv[1]; RHS=[float(x) for x in sys.argv[2:]]
seed=[p for p in pickle.load(open('acc_down.pkl','rb'))['pts'] if abs(p['A']-0.030)<1e-9][0]
pts=[dict(seed,rh=0.3)]; A=seed['A']
for r in RHS:
    branch.rh=r; newton_core.rh=r
    if len(pts)>=2:
        p0,p1=pts[-2],pts[-1]; t=(r-p1['rh'])/(p1['rh']-p0['rh']); w_p=p1['w']+t*(p1['w']-p0['w']); l_p=p1['lam']+t*(p1['lam']-p0['lam'])
    else: w_p=pts[-1]['w']; l_p=pts[-1]['lam']
    pl=pts[-1]
    T0=time.time(); res=correct(np.concatenate([w_p,[10*l_p]]),A,pl,tol=1e-9,maxit=35)
    if res is None: print('rh=%.3f failed'%r,flush=True); break
    z,n,dd=res; lam=z[-1]/10
    print('rh=%.3f A=%.3f lambda=%.6f |F|=%.1e  %.0fs'%(r,A,lam,n,time.time()-T0),flush=True)
    if n>1e-6: break
    pts.append({'rh':r,'A':A,'lam':lam,'w':z[:-1],'dh':dd[0],'dc':dd[1],'R':n}); pickle.dump({'pts':pts},open(OUT,'wb'))
