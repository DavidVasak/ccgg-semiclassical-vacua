# === CCGG semiclassical vacua, draft V12 ===
# bhm/nonlin0.py
# Nonlinear asymptotically flat hairy branch
# Paper:  Sec. 7.5
# Method: Unknowns (sigma_1, a1_1, a2_1, Q_1, r_h); no growing Yukawa modes at R = r_h + L, sigma(r_h) = 1,
#         amplitude.
# Run:    python3 nonlin0.py   (from code/bhm/)
# ============================================================
# lambda = 0: nonlinear branch of asymptotically flat black holes with torsion hair, from the zero mode at r_h = 0.8038.
# unknowns z = (sigma_1, a1_1, a2_1, Q_1, r_h); equations: no growing Yukawa modes at R = r_h + L (3), sigma(r_h) = 1, amplitude
import sys, pickle, time, numpy as np; sys.path.insert(0,'../bhm')
from lin0 import *
L=10.0
modes=pickle.load(open('../bhm/lin0_modes.pkl','rb')); rb=min(modes); cdir=modes[rb]['c']   # direction in (a1_1, a2_1, Q_1)
def pS(rh):
    d=guess_taylor('in',rh,0.4*rh,N,0.0,0.0,rh/2); return np.array([d[f,n] for (f,n) in PH]),d
# Left eigenvectors of the three growing Yukawa modes at R = r_h + L (Schwarzschild): their amplitudes must
# vanish.
def W_of(rh):
    R=rh+L; ev,V=np.linalg.eig(Jf(R,schw(R,rh))); Wl=np.linalg.inv(V); g=np.argsort(-ev.real)[:3]; W=np.real(Wl[g])
    return W/np.linalg.norm(W,axis=1)[:,None]
def solve_out(z,dense=False):
    rh=z[4]; rho=0.4*rh; ser=Series(rh,rho,N); p0,d0=pS(rh); d=d0.copy(); d[0,0]=0
    for (f,n),v in zip(PH,z[:4]): d[f,n]=v
    d,err=ser.solve(d,[(0,0)]+PH)
    if err>1e-6: raise RuntimeError('series %g'%err)
    r0=rh+0.2*rho; sol=solve_ivp(derivs,[r0,rh+L],series_state(ser,d,r0).real,method='DOP853',rtol=1e-11,atol=1e-13,dense_output=dense)
    if sol.status!=0: raise RuntimeError('ode')
    return sol,d,ser
# Schwarzschild state with the same mass function and time normalisation as the solution at R.
def ref_state(R,y):
    # Schwarzschild with the same mass function and time normalisation as y at R
    al=y[2]; m=(R/2)*(1-y[0]/al**2); f=1-2*m/R; fp=2*m/R**2; fpp=-4*m/R**3
    h=al**2*f; hp=al**2*fp; hpp=al**2*fpp
    return np.array([h,hp,al,-hp/(2*al),-hpp/(2*al),0.0,(h-1)/(2*al),hp/(2*al),(-h-1)/(2*al),-hp/(2*al)])
def W_at(R,yr):
    ev,V=np.linalg.eig(Jf(R,yr)); Wl=np.linalg.inv(V); g=np.argsort(-ev.real)[:3]; W=np.real(Wl[g])
    return W/np.linalg.norm(W,axis=1)[:,None]
# Five equations: no growing modes (3), sigma(r_h) = 1 and the prescribed amplitude along the zero mode.
def F(z,A):
    try: sol,d,ser=solve_out(z)
    except Exception as ex: return None
    rh=z[4]; R=rh+L; p0,_=pS(rh); y=sol.y[:,-1]
    yr=ref_state(R,y); W=W_of(rh)
    return np.concatenate([W@(y-yr),[d[1,0]-1.0, cdir@(z[1:4]-p0[1:4])-A]])
# Newton with finite-difference Jacobian, Broyden updates and backtracking.
def correct(z,A,tol=1e-10,maxit=40):
    Fz=F(z,A); J=None
    if Fz is None: return z,1e9
    def fd(z,Fz):
        J=np.zeros((5,5))
        for j in range(5):
            dz=np.zeros(5); dz[j]=1e-6*max(1,abs(z[j])) if j<4 else 1e-3; Fp=F(z+dz,A)
            if Fp is None: Fp=2*Fz-F(z-dz,A)
            J[:,j]=(Fp-Fz)/dz[j]
        return J
    J=fd(z,Fz); fresh=True
    for it in range(maxit):
        n=np.abs(Fz).max()
        if n<tol: break
        dz=np.linalg.solve(J,-Fz); acc=False
        for a in (1.0,0.5,0.25,0.1):
            Fn=F(z+a*dz,A)
            if Fn is not None and np.abs(Fn).max()<n:
                J=J+np.outer(Fn-Fz-J@(a*dz),a*dz)/((a*dz)@(a*dz)); z=z+a*dz; Fz=Fn; acc=True; fresh=False; break
        if not acc:
            if fresh: break
            J=fd(z,Fz); fresh=True
    return z,np.abs(Fz).max()
def observables(z):
    sol,d,ser=solve_out(z,dense=True); rh=z[4]; R=rh+L; X=sol.y[:,-1]
    sinf=X[2]; mR=(R/2)*(1-X[0]/X[2]**2); kap=(d[0,1]/ser.rho)/(2*d[1,0]*sinf)
    return mR,kap,sinf
if __name__=='__main__':
    As=[float(a) for a in sys.argv[2:]]; OUT=sys.argv[1]; pts=[]
    p0,_=pS(rb); z0=p0.copy()
    import os
    if os.path.exists(OUT): pts=pickle.load(open(OUT,'rb'))
    if pts and pts[0]['A']!=0.0: pts=[{'A':0.0,'z':np.concatenate([p0,[rb]]),'R':0.0}]+pts
    for A in As:
        if len(pts)>=2:
            q0,q1=pts[-2],pts[-1]; t=(A-q1['A'])/(q1['A']-q0['A']); zp=q1['z']+t*(q1['z']-q0['z'])
        elif len(pts)==1: zp=pts[0]['z'].copy()
        else:
            p0,_=pS(rb); _,_,_,_,Y0,B=det_rh(rb,ret=True)   # B: gauge-fixed directions incl. sigma_1 compensation
            # cdir is the null vector in the basis of B's columns (a1_1, a2_1, Q_1 with sigma_1 compensated)
            dp=B@cdir; zp=np.concatenate([p0+A*dp,[rb]])
        t0=time.time()
        try:
            z,n=correct(zp,A); mR,kap,sinf=observables(z)
        except Exception as ex:
            print('A=%+.4f failed: %s'%(A,ex),flush=True); continue
        rh=z[4]
        print('A=%+.4f r_h=%.6f |F|=%.1e  M_inf=%.6f (r_h/2=%.6f, rel %+.2e)  kappa=%.6f (1/2r_h=%.6f, rel %+.2e) %.0fs'%(A,rh,n,mR,rh/2,mR/(rh/2)-1,kap,1/(2*rh),kap*2*rh-1,time.time()-t0),flush=True)
        if n<1e-7: pts.append({'A':A,'z':z,'R':n,'M':mR,'kappa':kap}); pickle.dump(pts,open(OUT,'wb'))
