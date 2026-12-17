# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/svdscan.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/svdscan.py).
# ============================================================
# gauge-fixed linearised matching operator around SdS: singular values of [J ; d sigma(r_h)] vs lambda
import sys, pickle, time; sys.path.insert(0,'../bhm')
from contL import *
rh=float(sys.argv[1]); rm=float(sys.argv[2]); lams=[float(x) for x in sys.argv[3:]]
def sds(lam):
    LAM[0]=lam; K=lam/3; M=rh*(1-K*rh**2)/2; rc=brentq(lambda x:1-2*M/x-K*x**2,rh*1.5,1/np.sqrt(K))
    dh=guess_taylor('in',rh,0.4*rh,N,np.sqrt(K),0.0,M); dc=guess_taylor('out',rc,0.12,N,np.sqrt(K),0.0,M)
    return np.concatenate([[dh[f,n] for (f,n) in PH],[rc],[dc[f,n] for (f,n) in PC]]),dh,dc
def Fx(sh,u): R=sh.residual(u); return np.concatenate([R,[sh.dh_new[1,0]-1]])
fn='svd4_rh%.3f.pkl'%rh
try: out=pickle.load(open(fn,'rb'))
except Exception: out=[]
for lam in lams:
    u0,dh,dc=sds(lam); sh=Shooter(rh,rm,0.4*rh,0.12,dh,dc); J=np.zeros((11,9)); t=time.time()
    for j in range(9):
        du=np.zeros(9); du[j]=1e-4*max(1,abs(u0[j])); J[:,j]=(Fx(sh,u0+du)-Fx(sh,u0-du))/(2*du[j])
    U,S,Vt=np.linalg.svd(J)
    print('rh=%.3f lam=%.4f  sv: %s  %.0fs'%(rh,lam,' '.join('%.2e'%s for s in S[-3:]),time.time()-t),flush=True)
    out.append((lam,S,Vt[-1])); pickle.dump(out,open(fn,'wb'))
