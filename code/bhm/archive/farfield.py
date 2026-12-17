# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/farfield.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/farfield.py).
# ============================================================
# integrate a solution regular at the cosmological horizon outward beyond r_c (outgoing EF frame)
import sys, pickle; sys.path.insert(0,'../bhm')
from branch import *
B=pickle.load(open('bif.pkl','rb')); S=pickle.load(open('branch_state_amp.pkl','rb'))
def far(p,rmax=400.):
    lam=p['lam']; LAM[0]=lam; u_s,_,_=sds(lam); u=u_s+p['w']; rc=u[4]
    ser=Series(rc,0.12,N); d=p['dc'].copy(); d[0,0]=0
    for (f,n),vv in zip(PC,u[5:]): d[f,n]=vv
    d,err=ser.solve(d,[(0,0)]+PC); x0=rc+0.2*0.12
    sol=solve_ivp(derivs,[x0,rmax],series_state(ser,d,x0).real,method='DOP853',rtol=1e-10,atol=1e-13,dense_output=True)
    return lam,rc,sol
for i in (1,2,4):
    p=S['pts'][i]; lam,rc,sol=far(p)
    H=np.sqrt(lam/3); HB,HwB,bB=vacB(lam)
    print('A=%.4f lam=%.4f rc=%.4f status=%d  H_dS=%.4f H_B=%.4f beta_B=%.4f'%(p['A'],lam,rc,sol.status,H,HB,bB))
    for x in (rc+0.1,2*rc,5*rc,10*rc,30*rc,100*rc):
        if x>sol.t[-1]: break
        X=sol.sol(x); h_,hp,s_,a1,a1p,a2,P_,Pp,Q_,Qp=X
        a1L=-hp/(2*s_); PL=(h_-1)/(2*s_); QL=(-h_-1)/(2*s_)
        print('  r=%8.2f  -h/(s^2 r^2)=%.5f  da1/r=%+.2e  a2*r=%+.2e  dP=%+.2e  dQ=%+.2e'%(x,-h_/s_**2/x**2,(a1-a1L)/x,a2*x,P_-PL,Q_-QL))
    print('  B (outgoing): da1/r=%+.3e  a2*r -> %+.3e'%(-HB*bB,bB/HB))
