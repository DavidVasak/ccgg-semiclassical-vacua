# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/efseries.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/efseries.py).
# ============================================================
# Taylor series of regular solutions at a horizon r0 by Newton on scaled coefficients d_n = c_n rho^n.
import numpy as np, scipy.linalg as sla
from efsys import RES
def residual_coeffs(d,r0,rho,M=None,K=None):
    N=d.shape[1]-1; M=M if M is not None else N-1; K=K or 4*(N+1)
    w=np.exp(2j*np.pi*np.arange(K)/K); rr=r0+rho*w
    n=np.arange(N+1); pw=w[None,:]**n[:,None]
    y=d@pw; yp=(d[:,1:]*n[1:])@pw[:-1]/rho; ypp=(d[:,2:]*(n[2:]*(n[2:]-1)))@pw[:-2]/rho**2
    R=np.array(RES(rr,list(y),list(yp),list(ypp)),dtype=complex)
    return (np.fft.fft(R,axis=1)/K)[:,:M]
class Series:
    def __init__(s,r0,rho,N,M=None): s.r0,s.rho,s.N,s.M=r0,rho,N,(M if M is not None else N-1)
    def F(s,d): R=residual_coeffs(d,s.r0,s.rho,s.M); return np.concatenate([R.real.ravel(),R.imag.ravel()])
    def jac(s,d,free):
        R0=s.F(d); J=np.zeros((len(R0),len(free)))
        for j,(f,n) in enumerate(free):
            dd=d.copy(); eps=1e-7*max(1,abs(d[f,n])); dd[f,n]+=eps
            J[:,j]=(s.F(dd)-R0)/eps
        return J,R0
    def solve(s,d0,fixed,iters=40,tol=1e-11):
        d=np.array(d0,dtype=float)
        free=[(f,n) for f in range(6) for n in range(s.N+1) if (f,n) not in fixed]
        for it in range(iters):
            J,R=s.jac(d,free)
            if np.abs(R).max()<tol: break
            step=np.linalg.lstsq(J,-R,rcond=1e-13)[0]
            lam=1.0
            for _ in range(20):
                dn=d.copy()
                for (f,n),st in zip(free,step): dn[f,n]+=lam*st
                if np.abs(s.F(dn)).max()<np.abs(R).max(): break
                lam/=2
            d=dn
        return d,np.abs(s.F(d)).max()
def free_parameters(ser,d,fixed0,nlow=2,count=None):
    """choose coefficients of order<nlow that parametrise the null space of the linearised series equations"""
    free=[(f,n) for f in range(6) for n in range(ser.N+1) if (f,n) not in fixed0]
    J,_=ser.jac(d,free)
    U,S,Vt=np.linalg.svd(J); tol=1e-8*S[0]
    rank=(S>tol).sum(); Nul=Vt[rank:].T          # columns span null space
    low=[i for i,(f,n) in enumerate(free) if n<nlow]
    Q_,R_,piv=sla.qr(Nul[low].T,pivoting=True)
    rk=(np.abs(np.diag(R_))>1e-8*abs(R_[0,0])).sum()
    return [free[low[p]] for p in piv[:rk]], Nul.shape[1], rk
