# === CCGG semiclassical vacua, draft V12 ===
# bhm/svd_mod.py
# Stable de Sitter window of the modified theory: SdS matching operator
# Paper:  Sec. 7.5
# Method: Singular values vs lambda.
# Run:    python3 svd_mod.py rh rm lam1 lam2 ...   (from code/bhm/)
# ============================================================
# lambda > 0 (stable de Sitter window of the modified theory): singular values of the gauge-fixed matching operator around SdS
import sys, pickle, time; sys.path.insert(0,'../bhm')
from contL import *
rh=float(sys.argv[1]); rm=float(sys.argv[2]); lams=[float(x) for x in sys.argv[3:]]
def sds(lam):
    LAM[0]=lam; K=lam/3; M=rh*(1-K*rh**2)/2; rc=brentq(lambda x:1-2*M/x-K*x**2,rh*1.5,1/np.sqrt(K))
    dh=guess_taylor('in',rh,0.4*rh,N,np.sqrt(K),0.0,M); dc=guess_taylor('out',rc,0.12,N,np.sqrt(K),0.0,M)
    return np.concatenate([[dh[f,n] for (f,n) in PH],[rc],[dc[f,n] for (f,n) in PC]]),dh,dc,rc
def Fx(sh,u): R=sh.residual(u); return np.concatenate([R,[sh.dh_new[1,0]-1]])
out=[]; Uref=None
for lam in lams:
    u0,dh,dc,rc=sds(lam); sh=Shooter(rh,rm,0.4*rh,0.12,dh,dc); t=time.time()
    F0=np.abs(Fx(sh,u0)).max(); J=np.zeros((11,9))
    for j in range(9):
        du=np.zeros(9); du[j]=1e-4*max(1,abs(u0[j])); J[:,j]=(Fx(sh,u0+du)-Fx(sh,u0-du))/(2*du[j])
    U,S,Vt=np.linalg.svd(J)
    if Uref is None: Uref=U[:,:9]
    d=np.linalg.det(Uref.T@J)
    print('rh=%.3f lam=%.4f rc=%.3f |F0|=%.0e  sv: %s  signed det %+.3e  %.0fs'%(rh,lam,rc,F0,' '.join('%.2e'%s for s in S[-3:]),d,time.time()-t),flush=True)
    out.append((lam,S,d,Vt[-1])); pickle.dump(out,open('svdmod_rh%.3f.pkl'%rh,'wb'))
