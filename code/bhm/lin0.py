# === CCGG semiclassical vacua, draft V12 ===
# bhm/lin0.py
# Static zero modes of Schwarzschild at lambda = 0
# Paper:  Sec. 7.5 (r_b = 0.804)
# Method: Determinant of growing-mode coefficients x horizon perturbations vs r_h. Output: lin0_scan.pkl.
# Run:    python3 lin0.py   (from code/bhm/)
# ============================================================
# lambda = 0: static torsion zero modes of Schwarzschild that are regular at the horizon and decay at infinity.
# det of (growing-mode coefficients at large R) x (3 gauge-fixed horizon perturbations) vs r_h
import sys, pickle, time, numpy as np; sys.path.insert(0,'../bhm')
from contL import *
from scipy.interpolate import CubicSpline
LAM[0]=0.0
def schw(r,rh):
    h=1-rh/r; hp=rh/r**2; return np.array([h,hp,1.0,-hp/2,rh/r**3,0.0,(h-1)/2,hp/2,(-h-1)/2,-hp/2])
def Jf(r,X,eps=1e-6):
    J=np.zeros((10,10))
    for j in range(10):
        d=np.zeros(10); d[j]=eps; J[:,j]=(derivs(r,X+d)-derivs(r,X-d))/(2*eps)
    return J
REF=None
def det_rh(rh,L=20.0,ngrid=500,eps=1e-5,ret=False):
    global REF
    rho=0.4*rh; ser=Series(rh,rho,N); d0=guess_taylor('in',rh,rho,N,0.0,0.0,rh/2); d0[0,0]=0
    p0=np.array([d0[f,n] for (f,n) in PH]); r0=rh+0.2*rho
    def run(p):
        d=d0.copy()
        for (f,n),v in zip(PH,p): d[f,n]=v
        d,err=ser.solve(d,[(0,0)]+PH)
        return series_state(ser,d,r0).real,d[1,0],err
    y0,s0,e0=run(p0); Dy=np.zeros((10,4)); Ds=np.zeros(4)
    for j in range(4):
        dp=np.zeros(4); dp[j]=eps; a=run(p0+dp); b=run(p0-dp); Dy[:,j]=(a[0]-b[0])/(2*eps); Ds[j]=(a[1]-b[1])/(2*eps)
    # gauge-fixed directions: vary a1_1, a2_1, Q1 and compensate with sigma_1 so that sigma(r_h) stays 1
    B=np.zeros((4,3))
    for k,j in enumerate((1,2,3)): B[j,k]=1.0; B[0,k]=-Ds[j]/Ds[0]
    Y0=Dy@B
    R=rh+L; u=np.linspace(0,1,ngrid); rr=r0+(R-r0)*u**2
    Js=np.array([Jf(x,schw(x,rh)) for x in rr]); spl=CubicSpline(rr,Js.reshape(ngrid,100))
    rhs=lambda x,Y: (spl(x).reshape(10,10)@Y.reshape(10,3)).ravel()
    sol=solve_ivp(rhs,[r0,R],Y0.ravel(),method='DOP853',rtol=1e-10,atol=1e-14)
    YR=sol.y[:,-1].reshape(10,3)
    ev,V=np.linalg.eig(Jf(R,schw(R,rh))); Wl=np.linalg.inv(V); g=np.argsort(-ev.real)[:3]
    W=np.real(Wl[g]); 
    for i in range(3):
        W[i]/=np.linalg.norm(W[i]); k=np.argmax(np.abs(W[i])) if REF is None else REF[i]
        if W[i][k]<0: W[i]*=-1
    if REF is None: REF=[int(np.argmax(np.abs(W[i]))) for i in range(3)]
    M=W@(YR/np.linalg.norm(YR,axis=0)); sv=np.linalg.svd(M,compute_uv=False)
    if ret: return M,YR,W,ev[g],Y0,B
    return np.linalg.det(M),sv[-1]/sv[0],ev[g].real,e0
if __name__=='__main__':
    out=[]
    for rh in [float(x) for x in sys.argv[1:]]:
        t=time.time(); dt,ratio,gr,e0=det_rh(rh)
        print('rh=%.3f det=%+.4e  sv_min/sv_max=%.3e  growth rates %s  series err %.0e  %.0fs'%(rh,dt,ratio,np.round(gr,3),e0,time.time()-t),flush=True)
        out.append((rh,dt,ratio)); pickle.dump(out,open('lin0_scan.pkl','wb'))
