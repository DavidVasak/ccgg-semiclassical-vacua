# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/hairy.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/hairy.py).
# ============================================================
import sys, pickle; sys.path.insert(0,'../bhm')
from probe import solve, sds, v, ls
from branch import *
lam=ls-0.004; u0,dh,dc=sds(lam)
n,u=solve(lam,u0-0.05*v,dh,dc,nfev=80)
LAM[0]=lam; sh=Shooter(rh,rm,0.4*rh,0.12,dh,dc); R=sh.residual(u)
pickle.dump({'lam':lam,'u':u,'u_sds':u0,'dh':sh.dh,'dc':sh.dc,'R':R},open('hairy_sol.pkl','wb'))
print('saved |R|=%.2e'%np.abs(R).max())
