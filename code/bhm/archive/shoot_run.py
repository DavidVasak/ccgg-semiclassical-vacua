# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/shoot_run.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/shoot_run.py).
# ============================================================
import sys; sys.path.insert(0,'../bhm')
from shootbh import *
from scipy.optimize import least_squares
T0=time.time()
rh=float(sys.argv[1]); rm=float(sys.argv[2])
sh=Shooter(rh,rm,0.4*rh,0.08)
rc0=1/Hs; dB=taylor_B_out(rc0,0.08)
u0=np.concatenate([[sh.dh[f,n] for (f,n) in PH],[rc0],[dB[f,n] for (f,n) in PC]])
best=[1e9,None]
def fun(u):
    try:
        R,info=sh.residual(u)
        if info[2]!=0 or info[3]!=0 or not np.all(np.isfinite(R)): return np.full(10,1e3)
    except Exception as ex:
        return np.full(10,1e3)
    n=np.abs(R).max()
    if n<best[0]: best[0]=n; best[1]=u.copy(); print('  |R|=%.3e  rc=%.5f  t=%.0fs'%(n,u[4],time.time()-T0),flush=True)
    return R
res=least_squares(fun,u0,method='lm',xtol=1e-14,ftol=1e-14,max_nfev=int(sys.argv[3]))
print('done: |R|=%.3e'%np.abs(res.fun).max(),' u=',res.x)
pickle.dump({'rh':rh,'rm':rm,'u':res.x,'R':res.fun,'dh':sh.dh,'dc':sh.dc},open('bh_sol_%g.pkl'%rh,'wb'))
