# === CCGG semiclassical vacua, draft V12 ===
# bhm/svd_mod_rh.py
# Same in r_h
# Paper:  Sec. 7.5
# Method: Singular values vs r_h.
# Run:    python3 svd_mod_rh.py lam rm_fraction rh1 rh2 ...   (from code/bhm/)
# ============================================================
import sys, pickle, time; sys.path.insert(0,'../bhm')
import contL
from contL import *
lam=float(sys.argv[1]); rm_f=float(sys.argv[2]); rhs=[float(x) for x in sys.argv[3:]]; out=[]
for rh in rhs:
    LAM[0]=lam; K=lam/3; M=rh*(1-K*rh**2)/2; rc=brentq(lambda x:1-2*M/x-K*x**2,rh*1.5,1/np.sqrt(K)); rm=rm_f*rh+(1-rm_f)*rc
    dh=guess_taylor('in',rh,0.4*rh,N,np.sqrt(K),0.0,M); dc=guess_taylor('out',rc,0.12,N,np.sqrt(K),0.0,M)
    u0=np.concatenate([[dh[f,n] for (f,n) in PH],[rc],[dc[f,n] for (f,n) in PC]]); sh=Shooter(rh,rm,0.4*rh,0.12,dh,dc)
    Fx=lambda u: np.concatenate([sh.residual(u),[sh.dh_new[1,0]-1]]); J=np.zeros((11,9)); t=time.time()
    for j in range(9):
        du=np.zeros(9); du[j]=1e-4*max(1,abs(u0[j])); J[:,j]=(Fx(u0+du)-Fx(u0-du))/(2*du[j])
    S=np.linalg.svd(J,compute_uv=False)
    print('lam=%.3f rh=%.3f rc=%.3f rm=%.3f sv: %s  %.0fs'%(lam,rh,rc,rm,' '.join('%.2e'%s for s in S[-3:]),time.time()-t),flush=True)
    out.append((rh,S)); pickle.dump(out,open('svdrh_lam%.3f.pkl'%lam,'wb'))
