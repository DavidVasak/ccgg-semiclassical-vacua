# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/inv_rh.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/inv_rh.py).
# ============================================================
import sys, pickle; sys.path.insert(0,'../bhm')
import branch
from branch import *
for f in sys.argv[1:]:
    for p in pickle.load(open(f,'rb'))['pts']:
        branch.rh=p['rh']; r_h=p['rh']; lam=p['lam']; us,_,_=branch.sds(lam); u=us+p['w']
        K=lam/3; M=r_h*(1-K*r_h**2)/2; rcS=brentq(lambda x:1-2*M/x-K*x**2,r_h*1.5,1/np.sqrt(K))
        print('%s rh=%.3f lam=%.6f rc=%.6f rc_SdS=%.6f  a2_h=%+.5f a2_c=%+.6f |w|=%.4f |F|=%.0e'%(f,r_h,lam,u[4],rcS,p['dh'][3,0],p['dc'][3,0],np.linalg.norm(p['w']),p['R']))
