# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/cont_arc_gf.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/cont_arc_gf.py).
# ============================================================
# pseudo-arclength continuation of the torsion-hair branch (unknowns: w = u - u_SdS(lambda), lambda)
import sys, pickle, time, os; sys.path.insert(0,'../bhm')
from branch import *
from scipy.optimize import least_squares
ST='../bhm/branch_state_gf.pkl'; SL=10.0
import os
if not os.path.exists(ST):
    S0=pickle.load(open('../bhm/branch_state.pkl','rb'))
    S={'pts':S0['pts'][:2],'ds':0.02,'done':False,'log':[]}
else: S=pickle.load(open(ST,'rb'))
S['done']=False
def z_of(p): return np.concatenate([p['w'],[SL*p['lam']]])
while not S['done']:
    p1,p2=S['pts'][-2],S['pts'][-1]; z1,z2=z_of(p1),z_of(p2)
    t=(z2-z1); t/=np.linalg.norm(t)
    ds=S['ds'] or np.linalg.norm(z2-z1)
    zp=z2+ds*t; best=[1e9,None,None]
    def fun(z):
        lam=z[-1]/SL
        if lam<-0.05 or lam>0.4: return np.full(12,10.)
        try:
            u_s,_,_=sds(lam); LAM[0]=lam; sh=Shooter(rh,rm,0.4*rh,0.12,p2['dh'],p2['dc'])
            R=sh.residual(u_s+z[:-1])
        except Exception: return np.full(12,10.)
        g=sh.dh_new[1,0]-1.0
        F=np.concatenate([R,[g,t@(z-zp)]]); n=max(np.abs(R).max(),abs(g))
        if n<best[0]: best[:]=[n,z.copy(),(sh.dh.copy(),sh.dc.copy())]
        return F
    T0=time.time(); least_squares(fun,zp,method='lm',xtol=1e-15,ftol=1e-15,max_nfev=70)
    n,z,dd=best; ok=z is not None and n<1e-4
    lam=z[-1]/SL if z is not None else np.nan
    msg='arc: lambda=%.5f ds=%.4f |R|=%.1e %s |w|=%.3f  %.0fs'%(lam,ds,n,'ok' if ok else 'reject',np.linalg.norm(z[:-1]) if z is not None else -1,time.time()-T0)
    print(msg,flush=True); S['log'].append(msg)
    if ok:
        S['pts'].append({'lam':lam,'w':z[:-1],'u':sds(lam)[0]+z[:-1],'dh':dd[0],'dc':dd[1],'R':n}); S['ds']=min(ds*1.3,0.5)
        if lam<=0: S['done']=True
    else:
        S['ds']=ds/2
        if S['ds']<1e-3: S['log'].append('arc step too small'); S['done']=True
    pickle.dump(S,open(ST,'wb'))
