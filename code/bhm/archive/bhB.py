# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/bhB.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/bhB.py).
# ============================================================
# direct search for a static black hole inside vacuum B: guess = SdS metric with H_B + torsion of B,
# gauge sigma(r_h)=1, Newton/Broyden with LM fallback. usage: python3 bhB.py lam rh rm [out.pkl]
import sys, pickle, time; sys.path.insert(0,'../bhm')
from contL import *
from scipy.optimize import least_squares
lam=float(sys.argv[1]); rh=float(sys.argv[2]); rm=float(sys.argv[3]); OUT=sys.argv[4] if len(sys.argv)>4 else 'bhB_%.3f_%.3f.pkl'%(lam,rh)
LAM[0]=lam; H,Hw,beta=vacB(lam); M=rh*(1-H**2*rh**2)/2; rc=brentq(lambda x:1-2*M/x-H**2*x**2,rh*1.01,1/H)
dh=guess_taylor('in',rh,0.4*rh,N,H,beta,M); dc=guess_taylor('out',rc,0.12,N,H,beta,M)
u0=np.concatenate([[dh[f,n] for (f,n) in PH],[rc],[dc[f,n] for (f,n) in PC]])
print('lambda=%.4f  B: H=%.5f beta=%.5f  rh=%.3f  rc(guess)=%.5f (1/H=%.5f)'%(lam,H,beta,rh,rc,1/H),flush=True)
st={'dh':dh,'dc':dc}
def F(u):
    try:
        sh=Shooter(rh,rm,0.4*rh,0.12,st['dh'],st['dc']); R=sh.residual(u)
    except Exception as ex: return None
    return np.concatenate([R,[sh.dh_new[1,0]-1.0]]),(sh.dh.copy(),sh.dc.copy())
best=[1e9,None,None]
def Fls(u):
    o=F(u)
    if o is None: return np.full(11,1.0)
    n=np.abs(o[0]).max()
    if n<best[0]:
        best[:]=[n,u.copy(),o[1]]; print('   |F|=%.3e rc=%.5f'%(n,u[4]),flush=True)
        pickle.dump({'lam':lam,'rh':rh,'rm':rm,'u':u,'dh':o[1][0],'dc':o[1][1],'R':n},open(OUT,'wb'))
        st['dh'],st['dc']=o[1]
    return o[0]
t=time.time(); least_squares(Fls,u0,method='lm',x_scale='jac',xtol=1e-15,ftol=1e-15,max_nfev=int(sys.argv[5]) if len(sys.argv)>5 else 150)
print('final |F|=%.3e  %.0fs'%(best[0],time.time()-t))
