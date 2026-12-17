# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/farfield2.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/farfield2.py).
# ============================================================
import sys, pickle; sys.path.insert(0,'../bhm')
from branch import *
P=pickle.load(open('acc_up.pkl','rb'))['pts']+pickle.load(open('acc_down.pkl','rb'))['pts']
P=sorted(P,key=lambda p:p['A']); sel=[P[0],P[-1]]
out={}
for p in sel:
    lam=p['lam']; LAM[0]=lam; us,_,_=sds(lam); u=us+p['w']; rc=u[4]
    ser=Series(rc,0.12,N); d=p['dc'].copy(); d[0,0]=0
    for (f,n),vv in zip(PC,u[5:]): d[f,n]=vv
    d,err=ser.solve(d,[(0,0)]+PC); x0=rc+0.2*0.12
    sol=solve_ivp(derivs,[x0,400.],series_state(ser,d,x0).real,method='DOP853',rtol=1e-10,atol=1e-14,dense_output=True)
    H=np.sqrt(lam/3); HB,HwB,bB=vacB(lam); m2=(16*G1*H**2-4-G3)/(G1*G3); sig=(-3*H+np.sqrt(9*H**2-4*m2))/2
    print('A=%+.3f lam=%.5f rc=%.4f status=%d r_end=%.1f  H_dS=%.4f H_B=%.4f beta_B=%+.4f  vector-mode growth sigma/H=%.3f'%(p['A'],lam,rc,sol.status,sol.t[-1],H,HB,bB,sig/H))
    rs=np.geomspace(x0,sol.t[-1],60); rows=[]
    for x in rs:
        h_,hp,s_,a1,a1p,a2,P_,Pp,Q_,Qp=sol.sol(x); dP=P_-(h_-1)/(2*s_)
        rows.append((x,-h_/s_**2/x**2,2*dP/(H*x**2),a2*x*H))
    rows=np.array(rows); out[p['A']]=dict(rows=rows,lam=lam,rc=rc,H=H,HB=HB,bB=bB,sig=sig)
    for x,H2,be,a2r in rows[::6]: print('   r=%9.2f  H_eff^2=%.5f  beta_eff(P)=%+.3e  beta_eff(a2)=%+.3e'%(x,H2,be,a2r))
pickle.dump(out,open('farfield2.pkl','wb'))
