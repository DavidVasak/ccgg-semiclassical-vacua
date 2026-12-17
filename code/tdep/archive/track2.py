# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: tdep/track2.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/tdep/ if at all (python3 archive/track2.py).
# ============================================================
import sys, pickle, numpy as np; sys.path.insert(0,'../tdep')
from tdep_cx import *
rhs_=[2.5,3.0,3.2,3.4,3.6,3.8,4.0,4.5,5.0,6.0,8.0]
prev=[(1.2,0.26820+0j),(2.0,0.11324+0j)]; out=[]
for rh in rhs_:
    g=lambda Om: det_c(rh,Om,key='f2')
    if len(prev)>=2:
        (r1,o1),(r2,o2)=prev[-2],prev[-1]; guess=o2+(o2-o1)*(rh-r2)/(r2-r1)
    else: guess=prev[-1][1]
    try:
        root,res=muller(g,guess*0.95,guess*1.05,guess+0.003j)
    except Exception as ex:
        print('r_h=%.1f failed %s'%(rh,ex),flush=True); continue
    print('r_h=%.2f  Omega = %+.5f %+.5fi  |det|=%.1e   Re(Omega)*r_h=%.3f'%(rh,root.real,root.imag,res,root.real*rh),flush=True)
    prev.append((rh,root)); out.append((rh,root,res)); pickle.dump(out,open('track2.pkl','wb'))
