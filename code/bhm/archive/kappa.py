# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/kappa.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/kappa.py).
# ============================================================
import sys, pickle; sys.path.insert(0,'../bhm')
from branch import *
S=pickle.load(open('hairy_sol.pkl','rb')); lam=S['lam']; u=S['u']; LAM[0]=lam
ser_h=Series(rh,0.4*rh,N); d=S['dh'].copy(); d[0,0]=0
for (f,n),vv in zip(PH,u[:4]): d[f,n]=vv
d,_=ser_h.solve(d,[(0,0)]+PH); kh=(d[0,1]/ser_h.rho)/(2*d[1,0])
rc=u[4]; ser_c=Series(rc,0.12,N); e=S['dc'].copy(); e[0,0]=0
for (f,n),vv in zip(PC,u[5:]): e[f,n]=vv
e,_=ser_c.solve(e,[(0,0)]+PC); kc=abs(e[0,1]/ser_c.rho)/(2*abs(e[1,0]))
K=lam/3; M=rh*(1-K*rh**2)/2; rcS=brentq(lambda x:1-2*M/x-K*x**2,rh*1.5,1/np.sqrt(K))
khS=(2*M/rh**2-2*K*rh)/2; kcS=abs(2*M/rcS**2-2*K*rcS)/2
print('kappa_h/kappa_c: hairy %.6f  SdS %.6f  relative difference %.2e'%(kh/kc,khS/kcS,(kh/kc)/(khS/kcS)-1))
