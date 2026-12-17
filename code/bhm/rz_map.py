# === CCGG semiclassical vacua, draft V12 ===
# bhm/rz_map.py
# Rezzolla-Zhidenko coefficients and shadow
# Paper:  Sec. 8, Fig. 31
# Method: N^2 = h/sigma_inf^2, B = sigma/sigma_inf; epsilon, horizon values a1, b1, truncation errors, exact
#         shadow. Output: rz_map.pkl.
# Run:    python3 rz_map.py   (from code/bhm/)
# ============================================================
# Rezzolla-Zhidenko coefficients of the asymptotically flat hairy black holes (modified theory, lambda = 0)
# metric h dv^2 - 2 sigma dv dr - r^2 dOmega^2  ->  N^2 = h/sigma_inf^2, B = sigma/sigma_inf  (RZ: -N^2 dt^2 + B^2/N^2 dr^2 + r^2 dOmega^2)
import pickle, numpy as np
from scipy.optimize import brentq, minimize_scalar, least_squares
from nonlin0 import solve_out, L
rates=[0.4082,0.5,0.5774]
P=sorted([p for f in ('nlB_neg.pkl','nlB_pos.pkl') for p in pickle.load(open(f,'rb'))],key=lambda p:p['A'])
def background(p):
    z=p['z']; rh=z[4]; sol,d,ser=solve_out(z,dense=True); R=sol.t[-1]
    rr=np.linspace(rh+4,R,200); X=np.array([sol.sol(x) for x in rr]); h,s=X[:,0],X[:,2]
    m=(rr/2)*(1-h/s**2)
    Am=np.vstack([np.ones_like(rr)]+[np.exp(-k*rr)/rr for k in rates]).T; cm=np.linalg.lstsq(Am,m,rcond=None)[0]
    As=np.vstack([np.ones_like(rr)]+[np.exp(-k*rr)/rr for k in rates]+[1/rr]).T; cs=np.linalg.lstsq(As,s,rcond=None)[0]
    M,sinf=cm[0],cs[0]; r_ser=rh+0.2*ser.rho
    def NB(r):
        r=np.atleast_1d(r).astype(float); N2=np.empty_like(r); B=np.empty_like(r)
        for i,x in enumerate(r):
            if x<r_ser:
                t=(x-rh)/ser.rho; hh=sum(d[0,n]*t**n for n in range(d.shape[1])); ss=sum(d[1,n]*t**n for n in range(d.shape[1]))
            elif x<=R: y=sol.sol(x); hh,ss=y[0],y[2]
            else:
                mm=cm[0]+sum(c*np.exp(-k*x)/x for c,k in zip(cm[1:],rates)); ss=cs[0]+sum(c*np.exp(-k*x)/x for c,k in zip(cs[1:4],rates))+cs[4]/x
                hh=ss**2*(1-2*mm/x)
            N2[i]=hh/sinf**2; B[i]=ss/sinf
        return N2,B
    return rh,M,NB,d,ser,sinf
def rz_funcs(rh,M,NB,x):
    r=rh/(1-x); N2,B=NB(r); A=N2/x; eps=2*M/rh-1
    At=(A-1+eps*(1-x)+eps*(1-x)**2)/(1-x)**3; Bt=(B-1)/(1-x)**2     # a0 = b0 = 0 (Yukawa tails, beta = gamma = 1)
    return eps,At,Bt
def cf(c,x):   # continued fraction c1/(1+c2 x/(1+c3 x/(1+...)))
    v=np.ones_like(x)
    for ck in c[:0:-1]: v=1+ck*x/v
    return c[0]/v
if __name__=="__main__":
    out=[]
    xs_near=np.linspace(1e-4,0.06,40); xs_all=np.concatenate([np.linspace(1e-4,0.9,300),np.linspace(0.9,0.999,60)])
    for p in P:
        rh,M,NB,d,ser,sinf=background(p)
        eps,At,Bt=rz_funcs(rh,M,NB,xs_near)
        ca=np.polyfit(xs_near,At,6)[::-1]; cb=np.polyfit(xs_near,Bt,6)[::-1]     # Taylor coefficients at x = 0
        a1=ca[0]; a2=-ca[1]/a1; a3=ca[2]/(a1*a2)-a2
        b1=cb[0]; b2=-cb[1]/b1; b3=cb[2]/(b1*b2)-b2
        # accuracy of the truncated RZ metric over the whole exterior
        eps_,At_all,Bt_all=rz_funcs(rh,M,NB,xs_all); x=xs_all; r=rh/(1-x); N2ex,Bex=NB(r)
        def recon(ac,bc):
            A=1-eps*(1-x)-eps*(1-x)**2+cf(ac,x)*(1-x)**3; B=1+cf(bc,x)*(1-x)**2; return x*A,B
        errs={}
        for n,(ac,bc) in {'n=1':([a1],[b1]),'n=2':([a1,a2],[b1,b2]),'n=3':([a1,a2,a3],[b1,b2,b3])}.items():
            N2r,Br=recon(np.array(ac),np.array(bc)); errs[n]=(np.max(np.abs(N2r-N2ex)),np.max(np.abs(Br-Bex)))
        # photon sphere and shadow (critical impact parameter b_c = min r/N), exact
        f=lambda rr: rr/np.sqrt(NB(rr)[0][0])
        res=minimize_scalar(f,bounds=(1.05*rh,4*rh),method='bounded',options={'xatol':1e-10}); rph,bc=res.x,res.fun
        def fr(rr,ac,bc_):
            xx=1-rh/rr; A=1-eps*(1-xx)-eps*(1-xx)**2+cf(np.array(ac),np.array([xx]))[0]*(1-xx)**3; return rr/np.sqrt(xx*A)
        bc2=minimize_scalar(lambda rr: fr(rr,[a1,a2],[b1,b2]),bounds=(1.05*rh,4*rh),method='bounded',options={'xatol':1e-10}).fun
        o=dict(A=p['A'],rh=rh,M=M,eps=eps,a1=a1,a2=a2,a3=a3,b1=b1,b2=b2,b3=b3,errs=errs,rph=rph,bc=bc,bc_rz2=bc2,
               delta=bc/(3*np.sqrt(3)*M)-1,sinf=sinf)
        out.append(o)
        print('A=%+.4f eps=%+.5f a1=%+.5f a2=%+.4f a3=%+.3f b1=%+.5f b2=%+.4f b3=%+.3f | max err N2,B: n1 %.0e,%.0e n2 %.0e,%.0e n3 %.0e,%.0e | shadow dev %+.4f (RZ n=2: %+.4f)'%(
            p['A'],eps,a1,a2,a3,b1,b2,b3,*errs['n=1'],*errs['n=2'],*errs['n=3'],o['delta'],bc2/(3*np.sqrt(3)*M)-1),flush=True)
    pickle.dump(out,open('rz_map.pkl','wb'))
