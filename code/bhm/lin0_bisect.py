# === CCGG semiclassical vacua, draft V12 ===
# bhm/lin0_bisect.py
# Roots of the zero-mode determinant
# Paper:  Sec. 7.5
# Method: Bisection; checks with L = 20, 30. Output: lin0_roots.pkl.
# Run:    python3 lin0_bisect.py   (from code/bhm/)
# ============================================================
import sys, numpy as np; sys.path.insert(0,'../bhm')
import lin0
from lin0 import det_rh
lin0.det_rh(0.3)   # fixes the eigenvector orientation as in the scan
for L in (20.0,30.0):
    print('L=%.0f:'%L,' '.join('rh=%.1f %+.2e'%(x,det_rh(x,L=L)[0]) for x in (0.7,1.0,4.0,5.0)),flush=True)
res=[]
for a,b in ((0.7,1.0),(4.0,5.0)):
    fa=det_rh(a)[0]
    for it in range(12):
        m=(a+b)/2; fm=det_rh(m)[0]
        if np.sign(fm)==np.sign(fa): a,fa=m,fm
        else: b=m
    print('zero mode at r_h = %.4f'%((a+b)/2),flush=True); res.append((a+b)/2)
import pickle; pickle.dump(res,open('lin0_roots.pkl','wb'))
