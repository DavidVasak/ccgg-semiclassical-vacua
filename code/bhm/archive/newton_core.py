# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/newton_core.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/newton_core.py).
# ============================================================
# amplitude continuation of the hairy branch with a proper Newton/Broyden corrector
# usage: python3 cont_newton.py <state.pkl> <sign> [lam_stop]
import sys, pickle, time, os; sys.path.insert(0,'../bhm')
from branch import *
B=pickle.load(open('../bhm/bif.pkl','rb')); vh=B['v']/np.linalg.norm(B['v'])
def Ffun(z,A,pl,fixlam=None):
    lam=z[-1]/10
    if lam<-0.3 or lam>0.8: return None
    try:
        u_s,_,_=sds(max(lam,1e-3)) if lam>1e-3 else sds(1e-3)
        LAM[0]=lam; sh=Shooter(rh,rm,0.4*rh,0.12,pl['dh'],pl['dc']); R=sh.residual(u_s+z[:-1])
    except Exception as ex:
        return None
    last=(vh@z[:-1]-A) if fixlam is None else (lam-fixlam)
    return np.concatenate([R,[sh.dh_new[1,0]-1.0,last]]),(sh.dh.copy(),sh.dc.copy())
def correct(z0,A,pl,fixlam=None,tol=1e-8,maxit=14):
    out=Ffun(z0,A,pl,fixlam)
    if out is None: return None
    F,dd=out; z=z0.copy(); J=np.zeros((12,10))
    def fdjac(z,F):
        J=np.zeros((12,10))
        for j in range(10):
            dz=np.zeros(10); dz[j]=(1e-6*max(1,abs(z[j]))) if j<9 else 1e-2; o=Ffun(z+dz,A,pl,fixlam)
            if o is None: return None
            J[:,j]=(o[0]-F)/dz[j]
        return J
    J=fdjac(z,F); fresh=True
    if J is None: return None
    for it in range(maxit):
        n=np.abs(F).max()
        if n<tol: break
        dz=np.linalg.lstsq(J,-F,rcond=None)[0]; acc=False
        for a in (1.0,0.5,0.25,0.1):
            o=Ffun(z+a*dz,A,pl,fixlam)
            if o is not None and np.abs(o[0]).max()<n:
                Fn,ddn=o; J=J+np.outer(Fn-F-J@(a*dz),a*dz)/((a*dz)@(a*dz)); z=z+a*dz; F,dd=Fn,ddn; acc=True; fresh=False; break
        if not acc:
            if fresh: break
            J=fdjac(z,F); fresh=True
            if J is None: return None
    return z,np.abs(F).max(),dd
