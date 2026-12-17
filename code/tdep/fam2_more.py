# === CCGG semiclassical vacua, draft V12 ===
# tdep/fam2_more.py
# Family 2 for small and large r_h
# Paper:  Sec. 7.5 (Omega ~ 0.75 kappa)
# Method: Scans of family 2.
# Run:    python3 fam2_more.py   (from code/tdep/)
# ============================================================
import sys, numpy as np
sys.path.insert(0,'../tdep'); sys.path.insert(0,'../bhm')
import tdep_cx; tdep_cx.RHO_F[0]=0.1
tdep_cx.pivot_c.__defaults__=((('a1',1),('a2',1),('Q',1)),(('s',0),),24,0.2)
import hairy_det as H
from tdep_num import bg_sds
for rh,G in ((0.3,[0.6,0.8,1.0,1.2,1.4,1.6,1.9]),(0.4,[0.6,0.75,0.9,1.05,1.2,1.4]),(0.5,[0.55,0.65,0.75,0.85,0.95,1.1]),(0.9,[0.3,0.35,0.4,0.45]),(1.5,[0.15,0.2,0.25,0.3]),(2.5,[0.03,0.05,0.07,0.09]),(2.8,[0.02,0.03,0.04,0.05,0.06])):
    d,roots=H.scan(lambda x,rh=rh: bg_sds(x,rh),rh,G)
    print('S r_h=%.2f fam2 roots %s  (Omega/kappa = %s)'%(rh,[round(r,5) for r,q in roots if q<1e-2],[round(r*2*rh,4) for r,q in roots if q<1e-2]),flush=True)
