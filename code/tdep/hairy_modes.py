# === CCGG semiclassical vacua, draft V12 ===
# tdep/hairy_modes.py
# Backgrounds for hairy black holes
# Paper:  Sec. 7.5
# Method: make_bg from the bhm series and dense output.
# Run:    python3 hairy_modes.py   (from code/tdep/)
# ============================================================
# radial modes of the lambda=0 hairy black holes (modified theory), background from the numerical solution
import sys, pickle, numpy as np
sys.path.insert(0,'../tdep'); from tdep_num import *
import tdep_det; Cf=tdep_det.Cf
sys.path.insert(0,'../bhm'); import nonlin0
from nonlin0 import solve_out, ref_state, derivs as bg_derivs, LAM
LAM[0]=0.0
def make_bg(z):
    sol,d,ser=solve_out(z,dense=True); rh=z[4]; rho=ser.rho; Nn=d.shape[1]-1; Rb=sol.t[-1]
    yR=sol.y[:,-1]; yref=ref_state(Rb,yR); al=yR[2]; m=(Rb/2)*(1-yR[0]/al**2)
    def bg(x):
        x=np.asarray(x)
        if np.iscomplexobj(x):                       # series region (horizon circle)
            t=(x-rh)/rho; out=[]
            for k in range(6):
                c=d[k]; f0=sum(c[n]*t**n for n in range(Nn+1)); f1=sum(c[n]*n*t**(n-1) for n in range(1,Nn+1))/rho
                f2=sum(c[n]*n*(n-1)*t**(n-2) for n in range(2,Nn+1))/rho**2; out+= [f0,f1,f2]
            return out
        xv=float(x)
        if xv<=Rb:
            y=sol.sol(xv); yp=bg_derivs(xv,y)
        else:                                         # matched Schwarzschild beyond the computed range
            f=1-2*m/xv; fp=2*m/xv**2; fpp=-4*m/xv**3; h=al**2*f; hp=al**2*fp; hpp=al**2*fpp
            y=np.array([h,hp,al,-hp/(2*al),-hpp/(2*al),0.0,(h-1)/(2*al),hp/(2*al),(-h-1)/(2*al),-hp/(2*al)]); yp=np.array([hp,hpp,0,-hpp/(2*al),6*m*al/xv**4*0+(-(12*m/xv**4)*al**2)/(-2*al)*-1,0,hp/(2*al),hpp/(2*al),-hp/(2*al),-hpp/(2*al)])
        h,h1,s,a1,a11,a2,P,P1,Q,Q1=y; _,h2,s1,_,a12,a21,_,P2,_,Q2=yp
        return [h,h1,h2,s,s1,0.0,a1,a11,a12,a2,a21,0.0,P,P1,P2,Q,Q1,Q2]
    return bg,rh
def svratio(bg,rh,Om,L=20.0,N=20):
    lam=0.0; Y0,svs,r0=regular_space(Cf,rh,Om,lam,bg,4,N=N)
    g0=gauge_state(r0,Om,bg(r0)); Q_,_=np.linalg.qr(np.column_stack([g0,Y0])); Bp=Q_[:,1:4]
    R=rh+L; f=lambda x,y: np.column_stack([rhs_lin(Cf,x,Om,lam,bg(x),y.reshape(10,3)[:,i]) for i in range(3)]).ravel()
    sol=solve_ivp(f,[r0,R],Bp.ravel(),method='DOP853',rtol=1e-9,atol=1e-13); YR=sol.y[:,-1].reshape(10,3)
    ev,W,eg=growing(Cf,R,Om,lam,bg(R),ng=3); W=W/np.linalg.norm(W,axis=1)[:,None]
    sv=np.linalg.svd(W@(YR/np.linalg.norm(YR,axis=0)),compute_uv=False); return sv[-1]/sv[0]
if __name__=='__main__':
    P={round(p['A'],4):p for f in ('../bhm/nl_pos.pkl','../bhm/nl_neg.pkl') for p in pickle.load(open(f,'rb'))}
    grid1=[0.002,0.004,0.006,0.008,0.012,0.02,0.03]; grid2=[0.38,0.41,0.43,0.45,0.47,0.50]
    for A in (-0.05,0.05):
        bg,rh=make_bg(P[A]['z'])
        s1=[svratio(bg,rh,Om) for Om in grid1]; s2=[svratio(bg,rh,Om) for Om in grid2]
        print('hairy A=%+.2f r_h=%.4f\n   family 1 grid %s\n   sv  %s\n   family 2 grid %s\n   sv  %s'%(A,rh,grid1,' '.join('%.1e'%x for x in s1),grid2,' '.join('%.1e'%x for x in s2)),flush=True)
        bgS=lambda x,rh=rh: bg_sds(x,rh)
        s1S=[svratio(bgS,rh,Om) for Om in grid1]
        print('   Schwarzschild same r_h, family 1 sv %s'%(' '.join('%.1e'%x for x in s1S)),flush=True)
