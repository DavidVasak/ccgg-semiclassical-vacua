# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: tdep/static2.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/tdep/ if at all (python3 archive/static2.py).
# ============================================================
import sys, numpy as np; sys.path.insert(0,'../tdep')
from tdep_cx import *
vals=[]
for rh in (3.0,3.2,3.3,3.4,3.6,4.0,4.5,4.6,5.0):
    d=det_c(rh,1e-9,key='st'); vals.append(d); print('r_h=%.2f  static det (Omega=0+) = %+.4e'%(rh,d.real),flush=True)
g=lambda r: det_c(r,1e-9,key='st').real
a,b=3.2,3.4; fa=g(a)
for it in range(25):
    m=(a+b)/2; fm=g(m)
    if np.sign(fm)==np.sign(fa): a,fa=m,fm
    else: b=m
print('static zero mode at r_h = %.4f'%((a+b)/2))
