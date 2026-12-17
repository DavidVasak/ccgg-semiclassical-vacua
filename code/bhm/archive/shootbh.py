# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/shootbh.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/shootbh.py).
# ============================================================
import sys; sys.path.insert(0,'../bhm')
import numpy as np, mpmath as mp, pickle, sympy as sp, time
from scipy.integrate import solve_ivp
from efsys import derivs
from efseries import Series
# vacuum B (sample couplings)
B=pickle.load(open('../bhm/Bout.pkl','rb')); Hs=float(B['H']); rsym=sp.Symbol('r')
Bf={k:sp.lambdify(rsym,v.subs({sp.Symbol('H_s',positive=True):B['H'],sp.Symbol('beta_s',positive=True):B['beta']}),'mpmath') for k,v in B['symbolic'].items()}
N=12
def taylor_B_out(rc,rho):
    fs=[lambda x:1-Hs**2*x**2,lambda x:-1+0*x,Bf['a1'],Bf['a2'],Bf['P'],Bf['Q']]
    return np.array([[float(c)*rho**k for k,c in enumerate(mp.taylor(f,rc,N))] for f in fs])
def taylor_schw(rh,rho):
    M=rh/2
    fs=[lambda x:1-2*M/x,lambda x:1+0*x,lambda x:-M/x**2,lambda x:0*x,lambda x:-M/x,lambda x:M/x-1]
    return np.array([[float(c)*rho**k for k,c in enumerate(mp.taylor(f,rh,N))] for f in fs])
PH=[(1,1),(2,1),(3,1),(5,1)]          # free data at the black-hole horizon (sigma1, a1_1, a2_1, Q1)
PC=[(0,1),(3,1),(2,1),(4,0)]          # free data at the cosmological horizon (h1, a2_1, a1_1, P0)
def series_state(ser,d,x):
    w=(x-ser.r0)/ser.rho; n=np.arange(d.shape[1])
    y=d@(w**n); yp=(d[:,1:]*n[1:])@(w**(n[1:]-1))/ser.rho
    h,s,a1,a2,P,Q=y; hp,sp_,a1p,a2p,Pp,Qp=yp
    return np.array([h,hp,s,a1,a1p,a2,P,Pp,Q,Qp])
def conv_out_to_in(X):
    h,hp,s,A1,A1p,A2,P,Pp,Q,Qp=X; S=-s
    ch,sh=(h+1/h)/2,(h-1/h)/2      # cosh(ln h), sinh(ln h)
    a1=-A1; a1p=-A1p; a2=(2*A1*S-A2*h-hp)/h
    Pi=P*ch+Q*sh; Qi=-P*sh-Q*ch
    dch,dsh=sh*hp/h,ch*hp/h
    Pip=Pp*ch+Qp*sh+P*dch+Q*dsh; Qip=-Pp*sh-Qp*ch-P*dsh-Q*dch
    return np.array([h,hp,S,a1,a1p,a2,Pi,Pip,Qi,Qip])
class Shooter:
    def __init__(s,rh,rm,rho_h,rho_c):
        s.rh,s.rm,s.rho_h,s.rho_c=rh,rm,rho_h,rho_c
        s.dh=taylor_schw(rh,rho_h); s.dc=None
    def side_h(s,ph):
        ser=Series(s.rh,s.rho_h,N); d=s.dh.copy()
        for (f,n),v in zip(PH,ph): d[f,n]=v
        d,err=ser.solve(d,[(0,0)]+PH); s.dh=d
        x0=s.rh+0.4*s.rho_h; X0=series_state(ser,d,x0).real
        sol=solve_ivp(lambda x,X: derivs(x,X).real,[x0,s.rm],X0,method='DOP853',rtol=1e-10,atol=1e-12)
        return sol.y[:,-1],err,sol.status
    def side_c(s,rc,pc):
        ser=Series(rc,s.rho_c,N)
        d=s.dc if s.dc is not None else taylor_B_out(rc,s.rho_c)
        d=d.copy(); d[0,0]=0
        for (f,n),v in zip(PC,pc): d[f,n]=v
        d,err=ser.solve(d,[(0,0)]+PC); s.dc=d
        x0=rc-0.4*s.rho_c; X0=series_state(ser,d,x0).real
        sol=solve_ivp(lambda x,X: derivs(x,X).real,[x0,s.rm],X0,method='DOP853',rtol=1e-10,atol=1e-12)
        return conv_out_to_in(sol.y[:,-1]),err,sol.status
    def residual(s,u):
        Xh,e1,st1=s.side_h(u[:4]); Xc,e2,st2=s.side_c(u[4],u[5:])
        return Xh-Xc, (e1,e2,st1,st2)
