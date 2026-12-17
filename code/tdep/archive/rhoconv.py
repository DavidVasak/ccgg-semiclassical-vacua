# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: tdep/rhoconv.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/tdep/ if at all (python3 archive/rhoconv.py).
# ============================================================
import sys, numpy as np
sys.path.insert(0,'../tdep'); sys.path.insert(0,'../bhm')
import tdep_cx
import hairy_det as H
from tdep_num import bg_sds
rh=0.78; bg=lambda x: bg_sds(x,rh)
def root(a,b):
    _,REF=H.det_bg(bg,rh,a); fa=H.det_bg(bg,rh,a,REF=REF)[0]; fb=H.det_bg(bg,rh,b,REF=REF)[0]
    if np.sign(fa)==np.sign(fb): return None
    for it in range(16):
        m=(a+b)/2; fm=H.det_bg(bg,rh,m,REF=REF)[0]
        if np.sign(fm)==np.sign(fa): a,fa=m,fm
        else: b=m
    return (a+b)/2
import functools
for N in (20,28):
    tdep_cx.pivot_c.__defaults__=((('a1',1),('a2',1),('Q',1)),(('s',0),),N,0.2)
    for rf in (0.1,0.2,0.3,0.4):
        tdep_cx.RHO_F[0]=rf; print('N=%d circle %.1f r_h: family-1 root %s'%(N,rf,root(0.004,0.013)),flush=True)
