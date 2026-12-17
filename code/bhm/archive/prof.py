# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/prof.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/prof.py).
# ============================================================
import sys, pickle, time, cProfile, pstats; sys.path.insert(0,'../bhm')
from branch import *
S=pickle.load(open('branch_state_amp.pkl','rb')); p=S['pts'][-1]
lam=p['lam']; u_s,_,_=sds(lam); LAM[0]=lam
sh=Shooter(rh,rm,0.4*rh,0.12,p['dh'],p['dc'])
cProfile.run('sh.residual(u_s+p["w"])','prof.out')
pstats.Stats('prof.out').sort_stats('cumtime').print_stats(12)
