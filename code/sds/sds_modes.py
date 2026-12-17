# === CCGG semiclassical vacua, draft V12 ===
# sds/sds_modes.py
# Radial modes of Schwarzschild-de Sitter
# Paper:  Sec. 5.5 (radial stability), App. F
# Method: Regular at the black-hole horizon, outgoing (r_c - r)^s at the cosmological horizon, matched at
#         sqrt(r_h r_c); smallest singular value.
# Run:    python3 sds_modes.py   (from code/sds/)
# ============================================================
# radial modes exp(Omega v) of Schwarzschild-de Sitter: regular at the black-hole horizon (analytic in v),
# outgoing at the cosmological horizon (non-analytic branch (r_c-r)^s, s = exponent tied to +Omega/kappa_c); matched at r_m
import sys, numpy as np
sys.path.insert(0,'../tdep')
from tdep_num import build, idx, KEYS, rhs_lin, bg_sds, regular_space, gauge_state, solve_ivp
CF={}
def getCf(which):
    if which not in CF: CF[which]=build(which)[0]
    return CF[which]
# Horizons and surface gravities of Schwarzschild-de Sitter with black-hole horizon r_h.
def horizons(rh,lam):
    M=rh*(1-lam*rh**2/3)/2; ro=np.roots([-lam/3,0,1,-2*M]); ro=np.sort(ro[np.abs(ro.imag)<1e-12].real); ro=ro[ro>0]
    rc=ro[-1]; kc=abs(2*M/rc**2-2*lam*rc/3)/2; kh=(2*M/rh**2-2*lam*rh/3)/2
    return rc,kh,kc
def Amat(Cf,x,Om,lam,bv):
    return np.array([rhs_lin(Cf,x,Om,lam,bv,e) for e in np.eye(10)]).T
def exps(Cf,r0,Om,lam,bgf,eps):
    x=r0+eps; return np.sort_complex(np.linalg.eigvals(eps*Amat(Cf,x,Om,lam,bgf(x))))
# Outgoing solutions at r_c: y = t^s g(t) with g analytic and s = Omega/kappa_c - 2; same FFT construction.
def shifted_space(Cf,r0,Om,lam,bgf,s,k,N=20,rho=0.3,start=0.2,side=-1):
    # solutions y = t^s g(t), t=(x-r0)/rho, g analytic; returns states at x0=r0+side*start*rho (common phase dropped)
    K=4*(N+3); w=np.exp(2j*np.pi*np.arange(K)/K); xs=r0+rho*w; bv=bgf(xs)
    C=np.array([np.array(Cf(x,Om,lam,*[b[j] for b in bv]),dtype=complex) for j,x in enumerate(xs)])
    keep=list(range(K-2,K))+list(range(N)); cols=[]
    for kk in KEYS:
        for n in range(N+1):
            u=w**n; up=(n+s)*w**(n-1)/rho; upp=(n+s)*(n+s-1)*w**(n-2)/rho**2
            vals=np.zeros((K,18),dtype=complex); vals[:,idx(kk,0)]=u; vals[:,idx(kk,1)]=up; vals[:,idx(kk,2)]=upp
            tc=np.fft.fft(np.einsum('kel,kl->ke',C,vals),axis=0)/K; cols.append(tc[keep,:].ravel())
    Mm=np.array(cols).T; Mr=np.vstack([Mm.real,Mm.imag]); U,S,Vt=np.linalg.svd(Mr)
    null=Vt[-k:]; t=side*start; Y=[]
    for c in null:
        cc=c.reshape(6,N+1); f0=[sum(cc[i,n]*t**n for n in range(N+1)) for i in range(6)]
        f1=[sum(cc[i,n]*(n+s)*t**(n-1) for n in range(N+1))/rho for i in range(6)]
        Y.append(np.array([f0[0],f1[0],f0[1],f0[2],f1[2],f0[3],f0[4],f1[4],f0[5],f1[5]]))
    return np.array(Y).T, S[-k-2:]/S[0], r0+side*start*rho
def integrate(Cf,Y,a,b,Om,lam,bgf):
    n=Y.shape[1]; f=lambda x,y: np.column_stack([rhs_lin(Cf,x,Om,lam,bgf(x),y.reshape(10,n)[:,i]) for i in range(n)]).ravel()
    sol=solve_ivp(f,[a,b],Y.ravel(),method='DOP853',rtol=1e-10,atol=1e-14); return sol.y[:,-1].reshape(10,n)
# Smallest normalised singular value of [regular at r_h | outgoing at r_c] at r_m = sqrt(r_h r_c): it vanishes
# at a mode.
def match(which,rh,lam,Om,s_c,kreg=4,kc=3,N=20,rm=None,info=False):
    Cf=getCf(which); bgf=lambda x: bg_sds(x,rh,lam); rc,kh,kcg=horizons(rh,lam)
    Yh,svh,x0=regular_space(Cf,rh,Om,lam,bgf,kreg,N=N,rho_f=0.1)
    Yc,svc,x1=shifted_space(Cf,rc,Om,lam,bgf,s_c,kc,N=N,rho=0.1*(rc-rh))
    rm=rm or np.sqrt(rh*rc)
    A=integrate(Cf,Yh,x0,rm,Om,lam,bgf); B=integrate(Cf,Yc,x1,rm,Om,lam,bgf)
    Mt=np.column_stack([A/np.linalg.norm(A,axis=0),B/np.linalg.norm(B,axis=0)])
    sv=np.linalg.svd(Mt,compute_uv=False)
    return (sv[-1]/sv[0],sv,svh,svc) if info else sv[-1]/sv[0]
