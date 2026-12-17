# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: tdep/bgtest.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/tdep/ if at all (python3 archive/bgtest.py).
# ============================================================
import sys, numpy as np
sys.path.insert(0,'../tdep'); sys.path.insert(0,'../bhm')
import hairy_det as H
from hairy_modes import make_bg
from nonlin0 import pS
from tdep_num import bg_sds
rh=0.78; p0,_=pS(rh); z=np.r_[p0,rh]; bgf,_=make_bg(z)
for x in (rh+0.3*rh*np.exp(0.7j), rh+0.1, rh+1.0, rh+5.0, rh+9.9):
    a=np.array(bgf(x),dtype=complex); b=np.array(bg_sds(x,rh),dtype=complex)
    print('x=%s max|numerical-analytic| = %.1e  worst key-index %d'%(np.round(x,3),np.abs(a-b).max(),np.argmax(np.abs(a-b))))
d,roots=H.scan(bgf,rh,H.G1); print('numerical Schwarzschild background: fam1 roots',roots,''.join('+' if x>0 else '-' for x in d))
