# === CCGG semiclassical vacua, draft V12 ===
# sds/ccgg_scan2.py
# CCGG mode scans for (r_h, lambda) pairs
# Paper:  Sec. 5.5 (13 black holes, all unstable; g3 = 3)

# Run:    python3 ccgg_scan2.py ccgg|ccgg3 0.3:0.40 ...   (from code/sds/)
# ============================================================
import sys, time, pickle, numpy as np; sys.path.insert(0,'../sds')
from sds_modes import *
from scipy.optimize import minimize_scalar
which=sys.argv[1]; pairs=[tuple(map(float,p.split(':'))) for p in sys.argv[2:]]
def f(Om,rh,lam):
    rc,kh,kc=horizons(rh,lam); q=Om/kc
    if abs(q-round(q))<2e-3: Om=Om*(1+3e-3/q); q=Om/kc
    try: return match(which,rh,lam,Om,q-2)
    except Exception as e: return np.nan
res={}
for rh,lam in pairs:
    t=time.time(); rc,kh,kc=horizons(rh,lam); G=np.geomspace(0.01,3*kh,30); v=np.array([f(Om,rh,lam) for Om in G]); found=[]
    for i in range(1,len(G)-1):
        if v[i]<v[i-1] and v[i]<v[i+1]:
            r=minimize_scalar(lambda lo: np.log(f(np.exp(lo),rh,lam)),bounds=(np.log(G[i-1]),np.log(G[i+1])),method='bounded',options={'xatol':1e-5})
            q=np.exp(r.fun)/min(v[i-1],v[i+1])
            if q<0.02: found.append((round(np.exp(r.x),5),'%.0e'%np.exp(r.fun),'%.0e'%q))
    res[(rh,lam)]=(G,v,found)
    print('%s r_h=%.3f lam=%.4f r_c=%.3f kappa_h=%.3f: modes (Omega, sv, dip) %s (%.0fs)'%(which,rh,lam,rc,kh,found,time.time()-t),flush=True)
    pickle.dump(res,open('scan2_%s_%s.pkl'%(which,sys.argv[2].replace(':','_')),'wb'))
