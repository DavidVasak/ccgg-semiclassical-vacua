# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/branch_data.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/branch_data.py).
# ============================================================
import sys, pickle; sys.path.insert(0,'../bhm')
from branch import *
S=pickle.load(open('branch_state.pkl','rb')); rows=[]
for p in S['pts']:
    lam=p['lam']; LAM[0]=lam; K=lam/3; M=rh*(1-K*rh**2)/2; rcS=brentq(lambda x:1-2*M/x-K*x**2,rh*1.5,1/np.sqrt(K))
    dh,dc=p['dh'],p['dc']; kh=(dh[0,1]/(0.4*rh))/(2*dh[1,0]); kc=abs(dc[0,1]/0.12)/(2*abs(dc[1,0]))
    khS=(2*M/rh**2-2*K*rh)/2; kcS=abs(2*M/rcS**2-2*K*rcS)/2
    u=p.get('u',None); rc=(rcS+p['w'][4])
    rows.append((lam,np.linalg.norm(p['w']),(kh/kc)/(khS/kcS)-1,rc-rcS,p['w'][1],p['w'][2]))
    print('lambda=%.5f |w|=%.4f  dk/k=%+.2e  d r_c=%+.2e  da1_1=%+.4f da2_1=%+.4f'%rows[-1])
pickle.dump(rows,open('branch_rows.pkl','wb'))
last=S['pts'][-1]; u_s,_,_=sds(last['lam'])
pickle.dump({'lam':last['lam'],'u':u_s+last['w'],'u_sds':u_s,'dh':last['dh'],'dc':last['dc'],'R':np.array([last['R']])},open('hairy_sol.pkl','wb'))
