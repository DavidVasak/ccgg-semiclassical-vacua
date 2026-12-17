# === CCGG semiclassical vacua, draft V12 ===
# tdep/tiny_f1.py
# Slow modes near r_b
# Paper:  Sec. 7.5
# Method: Resolves Omega >= 1e-4.
# Run:    python3 tiny_f1.py   (from code/tdep/)
# ============================================================
import sys, pickle, time, numpy as np
sys.path.insert(0,'../tdep'); sys.path.insert(0,'../bhm')
import tdep_cx; tdep_cx.RHO_F[0]=0.1
tdep_cx.pivot_c.__defaults__=((('a1',1),('a2',1),('Q',1)),(('s',0),),28,0.2)
import hairy_det as H
from hairy_modes import make_bg
from tdep_num import bg_sds
G=[1.5e-5,3e-5,6e-5,1e-4,1.5e-4,2.2e-4,3e-4,4e-4,5.5e-4,8e-4]
P={round(p['A'],4):p for f in ('nlB_pos.pkl','nlB_neg.pkl') for p in pickle.load(open('../bhm/'+f,'rb'))}
cases=[('S',0.803),('S',0.8035),('H',-0.0173),('H',-0.0299),('H',-0.0464),('H',-0.0571),('H',-0.0891),('H',0.03)]
for kind,par in cases:
    t=time.time()
    if kind=='S': rh=par; bgf=lambda x,rh=rh: bg_sds(x,rh)
    else: bgf,rh=make_bg(P[par]['z'])
    d,roots=H.scan(bgf,rh,G)
    print('%s %s r_h=%.5f signs %s roots %s (%.0fs)'%(kind,par,rh,''.join('+' if x>0 else '-' for x in d),[(float('%.3g'%r),'%.0e'%q) for r,q in roots],time.time()-t),flush=True)
