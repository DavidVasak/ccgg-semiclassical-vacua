# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: tdep/hairy_f1.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/tdep/ if at all (python3 archive/hairy_f1.py).
# ============================================================
import sys, pickle, time, numpy as np
sys.path.insert(0,'../tdep'); sys.path.insert(0,'../bhm')
import hairy_det as H
from hairy_modes import make_bg
from tdep_num import bg_sds
G=[0.001,0.002,0.004,0.007,0.011,0.016,0.023,0.032,0.045,0.06,0.08,0.1,0.12]
P={round(p['A'],4):p for f in ('nlB_pos.pkl','nlB_neg.pkl') for p in pickle.load(open('../bhm/'+f,'rb'))}
L=float(sys.argv[1])
for A in map(float,sys.argv[2:]):
    t=time.time(); bgf,rh=make_bg(P[A]['z'])
    H.det_bg.__defaults__=(L,None)
    d,roots=H.scan(bgf,rh,G)
    print('A=%+.4f r_h=%.5f L=%g fam1 signs %s roots %s (%.0fs)'%(A,rh,L,''.join('+' if x>0 else '-' for x in d),[(round(r,5),'%.0e'%q) for r,q in roots],time.time()-t),flush=True)
