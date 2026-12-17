# === CCGG semiclassical vacua, draft V12 ===
# bhm/lin0_mode.py
# Profiles of the zero modes
# Paper:  Sec. 7.5
# Method: Output: lin0_modes.pkl.
# Run:    python3 lin0_mode.py   (from code/bhm/)
# ============================================================
import sys, pickle, numpy as np; sys.path.insert(0,'../bhm')
import lin0
from lin0 import *
lin0.det_rh(0.3)
roots=pickle.load(open('lin0_roots.pkl','rb')); out={}
for rh in roots:
    M,YR,W,gr,Y0,B=det_rh(rh,L=20.0,ret=True)
    U,S,Vt=np.linalg.svd(M); c=Vt[-1]/np.linalg.norm(YR,axis=0); c=c/np.linalg.norm(c)
    # integrate the combined zero mode with dense output
    rho=0.4*rh; r0=rh+0.2*rho; R=rh+20; u=np.linspace(0,1,500); rr=r0+(R-r0)*u**2
    Js=np.array([Jf(x,schw(x,rh)) for x in rr]); spl=CubicSpline(rr,Js.reshape(500,100))
    sol=solve_ivp(lambda x,y: spl(x).reshape(10,10)@y,[r0,R],Y0@c,method='DOP853',rtol=1e-11,atol=1e-15,dense_output=True)
    xs=np.linspace(r0,R,400); Z=np.array([sol.sol(x) for x in xs])
    names=['dh','dh1','dsig','da1','da1p','da2','dP','dPp','dQ','dQp']
    # contortion perturbation: d(a1 - a1_LC) etc. with a1_LC = -h'/(2 sigma), P_LC=(h-1)/(2sigma), Q_LC=(-h-1)/(2sigma)
    h0=1-rh/xs; hp0=rh/xs**2
    dK_a1=Z[:,3]-(-Z[:,1]/2+hp0/2*Z[:,2]); dK_a2=Z[:,5]
    dK_P=Z[:,6]-(Z[:,0]/2-(h0-1)/2*Z[:,2]); dK_Q=Z[:,8]-(-Z[:,0]/2-(-h0-1)/2*Z[:,2])
    dm=-(xs/2)*(Z[:,0]-2*h0*Z[:,2])      # delta of m from h/sigma^2 = 1-2m/r
    nrm=max(np.abs(dK_a2).max(),1e-30)
    print('r_h=%.4f  sv %s  null vector (a1_1,a2_1,Q1) %s'%(rh,S,np.round(c,4)))
    for x in (rh+0.1,rh+0.5,rh+1,rh+2,rh+5,rh+10,rh+19):
        i=np.argmin(abs(xs-x)); print('   r=%6.2f  dK_a1=%+.3e dK_a2=%+.3e dK_P=%+.3e dK_Q=%+.3e  dm=%+.3e'%(xs[i],dK_a1[i]/nrm,dK_a2[i]/nrm,dK_P[i]/nrm,dK_Q[i]/nrm,dm[i]/nrm))
    out[rh]=dict(r=xs,a1=dK_a1/nrm,a2=dK_a2/nrm,P=dK_P/nrm,Q=dK_Q/nrm,dm=dm/nrm,c=c)
pickle.dump(out,open('lin0_modes.pkl','wb'))
