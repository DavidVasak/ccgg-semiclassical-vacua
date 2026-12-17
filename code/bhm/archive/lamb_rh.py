# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/lamb_rh.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/lamb_rh.py).
# ============================================================
# locate the bifurcation of torsion hair from SdS for a given horizon radius:
# zero-mode direction from the SVD at lam0, then Newton at amplitude A along it (gauge sigma(r_h)=1)
import sys, pickle, time; sys.path.insert(0,'../bhm')
from contL import *
rh=float(sys.argv[1]); rm=float(sys.argv[2]); lam0=float(sys.argv[3]); As=[float(a) for a in sys.argv[4:]]
def sds(lam):
    LAM[0]=lam; K=lam/3; M=rh*(1-K*rh**2)/2; rc=brentq(lambda x:1-2*M/x-K*x**2,rh*1.5,1/np.sqrt(K))
    dh=guess_taylor('in',rh,0.4*rh,N,np.sqrt(K),0.0,M); dc=guess_taylor('out',rc,0.12,N,np.sqrt(K),0.0,M)
    return np.concatenate([[dh[f,n] for (f,n) in PH],[rc],[dc[f,n] for (f,n) in PC]]),dh,dc
def Fx(sh,u): R=sh.residual(u); return np.concatenate([R,[sh.dh_new[1,0]-1]])
u0,dh0,dc0=sds(lam0); sh=Shooter(rh,rm,0.4*rh,0.12,dh0,dc0); J=np.zeros((11,9))
for j in range(9):
    du=np.zeros(9); du[j]=1e-5*max(1,abs(u0[j])); J[:,j]=(Fx(sh,u0+du)-Fx(sh,u0-du))/(2*du[j])
U,S,Vt=np.linalg.svd(J); vh=Vt[-1]*np.sign(Vt[-1][2]); print('rh=%.3f lam0=%.4f sv %s  zero mode %s'%(rh,lam0,S[-3:],np.round(vh,4)),flush=True)
pl={'dh':dh0,'dc':dc0}
def Ffun(z,A):
    lam=z[-1]/10
    try:
        us,_,_=sds(lam); LAM[0]=lam; s=Shooter(rh,rm,0.4*rh,0.12,pl['dh'],pl['dc']); R=s.residual(us+z[:-1])
    except Exception: return None
    return np.concatenate([R,[s.dh_new[1,0]-1.0,vh@z[:-1]-A]]),(s.dh.copy(),s.dc.copy())
def correct(z,A,tol=1e-9,maxit=20):
    o=Ffun(z,A); F,dd=o
    def fdjac(z,F):
        J=np.zeros((12,10))
        for j in range(10):
            dz=np.zeros(10); dz[j]=1e-6*max(1,abs(z[j])); J[:,j]=(Ffun(z+dz,A)[0]-F)/dz[j]
        return J
    J=fdjac(z,F); fresh=True
    for it in range(maxit):
        n=np.abs(F).max()
        if n<tol: break
        dz=np.linalg.lstsq(J,-F,rcond=None)[0]; acc=False
        for a in (1.0,0.5,0.25,0.1):
            o=Ffun(z+a*dz,A)
            if o is not None and np.abs(o[0]).max()<n:
                Fn,ddn=o; J=J+np.outer(Fn-F-J@(a*dz),a*dz)/((a*dz)@(a*dz)); z=z+a*dz; F,dd=Fn,ddn; acc=True; fresh=False; break
        if not acc:
            if fresh: break
            J=fdjac(z,F); fresh=True
    return z,np.abs(F).max(),dd
res=[]; z=np.concatenate([As[0]*vh,[10*lam0]])
for A in As:
    t=time.time(); z,n,dd=correct(np.concatenate([A*vh if not res else res[-1]['w']*A/res[-1]['A'],[z[-1]]]),A)
    print('rh=%.3f A=%+.4f lambda=%.6f |F|=%.1e %.0fs'%(rh,A,z[-1]/10,n,time.time()-t),flush=True)
    res.append({'A':A,'lam':z[-1]/10,'w':z[:-1],'dh':dd[0],'dc':dd[1],'R':n,'vh':vh}); pickle.dump(res,open('lamb_rh%.3f.pkl'%rh,'wb'))
