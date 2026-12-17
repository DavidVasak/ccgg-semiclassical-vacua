# === CCGG semiclassical vacua, draft V12 ===
# bhm/obs1.py
# Observables, Wald entropy and first law
# Paper:  Sec. 7.5 (Figs. 28 b and 29 b-d, Wald entropy and first law)
# Method: Output: obs1.pkl.
# Run:    python3 obs1.py   (from code/bhm/)
# ============================================================
# observables, Wald entropy, first law and fixed-mass comparison along the lambda=0 hairy branch (corrected asymptotics, nlB)
import sys, pickle, numpy as np; sys.path.insert(0,'../bhm')
from nonlin0 import *
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq as bq
G1=1.0; rates=[0.4082,0.5,0.5774]
P=sorted([p for f in ('nlB_neg.pkl','nlB_pos.pkl') for p in pickle.load(open(f,'rb'))],key=lambda p:p['A'])
out=[]
for p in P:
    z=p['z']; rh=z[4]; sol,d,ser=solve_out(z,dense=True); R=rh+L
    rr=np.linspace(rh+4,R,200); X=np.array([sol.sol(x) for x in rr]); h,s=X[:,0],X[:,2]
    m=(rr/2)*(1-h/s**2)
    cm=np.linalg.lstsq(np.vstack([np.ones_like(rr)]+[np.exp(-k*rr)/rr for k in rates]).T,m,rcond=None)[0]; M=cm[0]
    cs=np.linalg.lstsq(np.vstack([np.ones_like(rr)]+[np.exp(-k*rr)/rr for k in rates]+[1/rr]).T,s,rcond=None)[0]; sinf=cs[0]
    kap=(d[0,1]/ser.rho)/(2*d[1,0]*sinf)
    xs=np.linspace(rh+0.2*ser.rho,R,3000); Y=np.array([sol.sol(x) for x in xs]); hs=CubicSpline(xs,Y[:,0])
    rph=bq(lambda x:hs(x,1)*x-2*hs(x),1.05*rh,3.0)
    a2=Y[:,5]; eta=np.concatenate([[0],np.cumsum(0.5*(a2[1:]+a2[:-1])*np.diff(xs))])   # boost rapidity of the contortion
    ia=np.argmax(np.abs(a2)<np.abs(d[3,0])/np.e) if d[3,0]!=0 else 0; aura=xs[ia]-rh
    a1p=d[2,1]/ser.rho; R0101=a1p/d[1,0]
    S_BH=8*np.pi**2*rh**2; S_W=S_BH*(1-2*G1*R0101)
    Mp_=8*np.pi*M; T=kap/(2*np.pi)
    Ss=8*np.pi**2*(2*M)**2-16*np.pi**2*G1           # Schwarzschild with the same mass
    out.append(dict(A=p['A'],rh=rh,M=Mp_,Mg=M,T=T,S_BH=S_BH,S_W=S_W,dS=S_W-Ss,F=Mp_-T*S_W,Fs=Mp_-(1/(8*np.pi*M))*Ss,
                    rph=rph,a2h=d[3,0],eta=eta[-1],aura=aura,R0101=R0101*rh**2,res=p['R']))
    o=out[-1]
    print('A=%+.4f r_h=%.5f M=%.5f Mp  rh/2M-1=%+.2e  T/T_S-1=%+.2e  S_W=%.4f  S_W-S_S(M)=%+.2e  r_ph/3M-1=%+.2e  a2(r_h)=%+.4f eta=%+.4f aura=%.3f'%(
        o['A'],rh,Mp_,rh/(2*M)-1,4*M*kap-1,S_W,o['dS'],rph/(3*M)-1,o['a2h'],o['eta'],aura),flush=True)
pickle.dump(out,open('obs1.pkl','wb'))
print('\nfirst law dM = T dS_W along the branch (central differences)')
for i in range(1,len(out)-1):
    dM=out[i+1]['M']-out[i-1]['M']; dSW=out[i+1]['S_W']-out[i-1]['S_W']
    print('A=%+.4f dM=%+.3e T dS_W=%+.3e ratio=%.4f'%(out[i]['A'],dM,out[i]['T']*dSW,dM/(out[i]['T']*dSW) if dSW else np.nan))
