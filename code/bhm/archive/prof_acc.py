# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/prof_acc.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/prof_acc.py).
# ============================================================
import sys, pickle; sys.path.insert(0,'../bhm')
from branch import *
def profile(p,npts=400):
    lam=p['lam']; LAM[0]=lam; us,_,_=sds(lam); u=us+p['w']
    serh=Series(rh,0.4*rh,N); d=p['dh'].copy(); d[0,0]=0
    for (f,n),v in zip(PH,u[:4]): d[f,n]=v
    d,_=serh.solve(d,[(0,0)]+PH); x0=rh+0.2*serh.rho
    sh=solve_ivp(derivs,[x0,rm],series_state(serh,d,x0).real,method='DOP853',rtol=1e-11,atol=1e-13,dense_output=True)
    rc=u[4]; serc=Series(rc,0.12,N); e=p['dc'].copy(); e[0,0]=0
    for (f,n),v in zip(PC,u[5:]): e[f,n]=v
    e,_=serc.solve(e,[(0,0)]+PC); x1=rc-0.2*0.12
    sc=solve_ivp(derivs,[x1,rm],series_state(serc,e,x1).real,method='DOP853',rtol=1e-11,atol=1e-13,dense_output=True)
    xa=np.linspace(x0,rm,npts//2); xb=np.linspace(rm,x1,npts//2)
    Xa=np.array([sh.sol(x) for x in xa]); Xb=np.array([conv_out_to_in(sc.sol(x)) for x in xb])
    r_=np.concatenate([xa,xb]); X=np.concatenate([Xa,Xb]); h_,hp,s_,a1,a1p,a2,P_,Pp,Q_,Qp=X.T
    K=dict(r=r_,h=h_,s=s_,da1=a1+hp/(2*s_),da2=a2,dP=P_-(h_-1)/(2*s_),dQ=Q_-(-h_-1)/(2*s_),lam=lam,rc=rc)
    Kv=lam/3; M=rh*(1-Kv*rh**2)/2; K['hS']=1-2*M/r_-Kv*r_**2
    return K
if __name__=='__main__':
    pts=pickle.load(open('acc_up.pkl','rb'))['pts']; p=pts[-1]; K=profile(p)
    print('A=%.4f lam=%.6f  max|h/s^2-hSdS|=%.2e'%(p['A'],K['lam'],np.abs(K['h']/K['s']**2-K['hS']).max()))
    for x in (0.31,0.35,0.4,0.5,0.6,0.8,1.0,1.5,2.0,2.5,2.65):
        i=np.argmin(abs(K['r']-x)); print('r=%.3f  da1=%+.3e da2=%+.3e dP=%+.3e dQ=%+.3e'%(K['r'][i],K['da1'][i],K['da2'][i],K['dP'][i],K['dQ'][i]))
    pickle.dump(K,open('prof_A0072.pkl','wb'))
