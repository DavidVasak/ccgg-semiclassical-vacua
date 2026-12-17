# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/polish.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/polish.py).
# ============================================================
# re-converge stored branch points to |F| <= 3e-10 (lambda is weakly determined: dF/dlambda ~ 1e-4 * A)
import sys, pickle, time; sys.path.insert(0,'../bhm')
import branch, newton_core
from newton_core import *
OUT=sys.argv[1]; srcs=sys.argv[2:]
pts=[]
for s in srcs:
    f,sel=s.split(':'); P=pickle.load(open(f,'rb'))['pts']
    for p in P:
        key=p['A'] if sel=='A' else p.get('rh',0.3)
        pts.append(dict(p,rh=p.get('rh',0.3)))
# unique by (rh,A)
U={}
for p in pts: U[(round(p['rh'],4),round(p['A'],4))]=p
order=sorted(U.values(),key=lambda p:(p['rh'],p['A']))
try: done=pickle.load(open(OUT,'rb'))['pts']
except Exception: done=[]
have={(round(p['rh'],4),round(p['A'],4)) for p in done}
for p in order:
    k=(round(p['rh'],4),round(p['A'],4))
    if k in have: continue
    branch.rh=p['rh']; newton_core.rh=p['rh']; t=time.time()
    res=correct(np.concatenate([p['w'],[10*p['lam']]]),p['A'],p,tol=3e-10,maxit=40)
    if res is None: print('rh=%.3f A=%+.3f failed'%k,flush=True); continue
    z,n,dd=res
    print('rh=%.3f A=%+.4f lam %.6f -> %.6f  |F| %.0e -> %.1e  %.0fs'%(p['rh'],p['A'],p['lam'],z[-1]/10,p['R'],n,time.time()-t),flush=True)
    done.append({'rh':p['rh'],'A':p['A'],'lam':z[-1]/10,'w':z[:-1],'dh':dd[0],'dc':dd[1],'R':n}); pickle.dump({'pts':done},open(OUT,'wb'))
