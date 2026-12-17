# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/fixlam_test.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/fixlam_test.py).
# ============================================================
import sys, pickle, time; sys.path.insert(0,'../bhm')
from newton_core import *
seed=pickle.load(open('acc_seed.pkl','rb'))['pts'][0]; A=seed['A']
print('bif zero mode vh =',np.round(vh,4)); print('family direction  =',np.round(seed['w']/np.linalg.norm(seed['w']),4))
for lamf in [float(x) for x in sys.argv[1:]]:
    t=time.time(); res=correct(np.concatenate([seed['w'],[10*lamf]]),A,seed,fixlam=lamf,tol=1e-9,maxit=20)
    z,n,dd=res
    # also need amplitude: replace last row (lam) - here A is free; report A and |F|
    print('fixed lambda=%.4f: |F|=%.2e  A=%.4f  %.0fs'%(lamf,n,vh@z[:-1],time.time()-t),flush=True)
