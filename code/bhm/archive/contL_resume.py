# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/contL_resume.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/contL_resume.py).
# ============================================================
import sys, pickle; sys.path.insert(0,'../bhm')
from contL import *
fn=sys.argv[1]; nfev=int(sys.argv[2]); D=pickle.load(open(fn,'rb'))
lam,rh,rm=D['lam'],D['rh'],D['rm']; n0,u,dh,dc=D['best']
print('resume from |R|=%.3e'%n0,flush=True)
best=solve_at(lam,rh,rm,u,dh,dc,nfev,verbose=True,save=fn)
print('final |R| = %.3e  rc=%.6f'%(best[0],best[1][4]))
D['best']=best; pickle.dump(D,open(fn,'wb'))
