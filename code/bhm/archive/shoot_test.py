# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/shoot_test.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/shoot_test.py).
# ============================================================
import sys; sys.path.insert(0,'../bhm')
from shootbh import *
T0=time.time()
rh=0.15; rm=0.5; sh=Shooter(rh,rm,0.06,0.08)
rc0=1/Hs
dB=taylor_B_out(rc0,0.08)
u0=np.concatenate([[sh.dh[f,n] for (f,n) in PH],[rc0],[dB[f,n] for (f,n) in PC]])
R,info=sh.residual(u0)
print('initial guess: |R| per component',np.round(R,4),' series errors',info,' %.0fs'%(time.time()-T0))
