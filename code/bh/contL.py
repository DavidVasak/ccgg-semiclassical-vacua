# === CCGG semiclassical vacua, draft V12 ===
# bh/contL.py
# Two-sided shooting
# Paper:  Sec. 5.5, App. F (Fig. shooting)
# Method: Shooter: horizon series at r_h and at r_c, DOP853 integration to r_m, matching residual F(w,
#         lambda).
# Run:    python3 contL.py   (from code/bh/)
# ============================================================
import sys, time, pickle; sys.path.insert(0,'../bh')
from bhL import *
from scipy.optimize import least_squares, brentq
N=12
# Free series data at the black-hole horizon (PH) and at the cosmological horizon (PC): (function index, order)
# pairs; with r_c and lambda they are the unknowns of the matching problem.
PH=[(1,1),(2,1),(3,1),(5,1)]; PC=[(0,1),(3,1),(2,1),(4,0)]
class Shooter:
    def __init__(s,rh,rm,rho_h,rho_c,dh,dc): s.rh,s.rm,s.rho_h,s.rho_c,s.dh,s.dc=rh,rm,rho_h,rho_c,dh,dc
    # Horizon series with the free data ph, then DOP853 from r_h + 0.2 rho to the matching radius r_m.
    def side_h(s,ph):
        ser=Series(s.rh,s.rho_h,N); d=s.dh.copy(); d[0,0]=0
        for (f,n),v in zip(PH,ph): d[f,n]=v
        d,err=ser.solve(d,[(0,0)]+PH)
        if err>1e-6: raise RuntimeError('h-series %g'%err)
        s.dh_new=d; s.dh=d.copy(); x0=s.rh+0.2*s.rho_h
        sol=solve_ivp(derivs,[x0,s.rm],series_state(ser,d,x0).real,method='DOP853',rtol=1e-12,atol=1e-14)
        if sol.status!=0: raise RuntimeError('h-ode')
        return sol.y[:,-1]
    # Same from the cosmological horizon inward, followed by the frame conversion to the ingoing frame.
    def side_c(s,rc,pc):
        ser=Series(rc,s.rho_c,N); d=s.dc.copy(); d[0,0]=0
        for (f,n),v in zip(PC,pc): d[f,n]=v
        d,err=ser.solve(d,[(0,0)]+PC)
        if err>1e-6: raise RuntimeError('c-series %g'%err)
        s.dc_new=d; s.dc=d.copy(); x0=rc-0.2*s.rho_c
        sol=solve_ivp(derivs,[x0,s.rm],series_state(ser,d,x0).real,method='DOP853',rtol=1e-12,atol=1e-14)
        if sol.status!=0: raise RuntimeError('c-ode')
        return conv_out_to_in(sol.y[:,-1])
    # Matching residual F: the ten state components must agree at r_m (App. G, Fig. 23).
    def residual(s,u):
        return s.side_h(u[:4])-s.side_c(u[4],u[5:])
def solve_at(lam,rh,rm,u0,dh,dc,nfev=60,verbose=True,save=None):
    LAM[0]=lam; sh=Shooter(rh,rm,0.4*rh,0.12,dh,dc); T0=time.time(); best=[1e9,None,None,None]
    def fun(u):
        try: R=sh.residual(u)
        except Exception as ex: return np.full(10,10.0)
        n=np.abs(R).max()
        if n<best[0]:
            best[:]=[n,u.copy(),sh.dh_new.copy(),sh.dc_new.copy()]
            if verbose: print('    |R|=%.3e rc=%.6f t=%.0fs'%(n,u[4],time.time()-T0),flush=True)
            if save: pickle.dump({'lam':lam,'rh':rh,'rm':rm,'best':list(best)},open(save,'wb'))
        return R
    least_squares(fun,u0,method='lm',xtol=1e-15,ftol=1e-15,max_nfev=nfev)
    return best
if __name__=='__main__':
    lam=float(sys.argv[1]); rh=float(sys.argv[2]); rm=float(sys.argv[3]); nfev=int(sys.argv[4])
    H,Hw,beta=vacB(lam); M=rh*(1-H**2*rh**2)/2
    rc=brentq(lambda x:1-2*M/x-H**2*x**2,rh*1.5,1/H)
    dh=guess_taylor('in',rh,0.4*rh,N,H,beta,M); dc=guess_taylor('out',rc,0.12,N,H,beta,M)
    u0=np.concatenate([[dh[f,n] for (f,n) in PH],[rc],[dc[f,n] for (f,n) in PC]])
    print('lambda=%.4f beta=%.4f rh=%.3f rc(SdS guess)=%.4f'%(lam,beta,rh,rc),flush=True)
    best=solve_at(lam,rh,rm,u0,dh,dc,nfev)
    pickle.dump({'lam':lam,'rh':rh,'rm':rm,'best':best},open('cont_%.4f_%.3f.pkl'%(lam,rh),'wb'))
    print('final |R| = %.3e'%best[0])
