# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: tdep/bgtest2.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/tdep/ if at all (python3 archive/bgtest2.py).
# ============================================================
import sys, numpy as np
sys.path.insert(0,'../tdep'); sys.path.insert(0,'../bhm')
import tdep_cx; tdep_cx.RHO_F[0]=0.1
import hairy_det as H
from hairy_modes import make_bg
from nonlin0 import pS
from tdep_num import bg_sds
rh=0.78; p0,_=pS(rh); z=np.r_[p0,rh]; bgf,_=make_bg(z)
for lab,b in (('numerical',bgf),('analytic',lambda x: bg_sds(x,rh))):
    d,roots=H.scan(b,rh,H.G1); print('%s Schwarzschild bg, pivot circle 0.1 r_h: fam1 roots %s'%(lab,roots),flush=True)
    d,roots=H.scan(b,rh,H.G2); print('%s Schwarzschild bg, pivot circle 0.1 r_h: fam2 roots %s'%(lab,roots),flush=True)
