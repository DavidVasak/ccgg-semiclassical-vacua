# === CCGG semiclassical vacua, draft V12 ===
# sds/ccgg_scan.py
# CCGG mode scan at one horizon radius
# Paper:  Sec. 5.5
# Method: 34 values of Omega, several lambda.
# Run:    python3 ccgg_scan.py ccgg 0.3 0.36,0.40   (from code/sds/)
# ============================================================
import sys, time, pickle, numpy as np; sys.path.insert(0,'../sds')
from sds_modes import *
from scipy.optimize import minimize_scalar
which=sys.argv[1]; rh=float(sys.argv[2]); lams=[float(a) for a in sys.argv[3].split(',')]
G=np.geomspace(0.002,4.0,34)
def f(Om,lam):
    rc,kh,kc=horizons(rh,lam); q=Om/kc
    if abs(q-round(q))<2e-3: Om=Om*(1+3e-3/q); q=Om/kc
    try: return match(which,rh,lam,Om,q-2)
    except Exception as e: return np.nan
out={}
for lam in lams:
    t=time.time(); v=np.array([f(Om,lam) for Om in G]); found=[]
    for i in range(1,len(G)-1):
        if v[i]<v[i-1] and v[i]<v[i+1]:
            r=minimize_scalar(lambda lo: np.log(f(np.exp(lo),lam)),bounds=(np.log(G[i-1]),np.log(G[i+1])),method='bounded',options={'xatol':1e-5})
            Om=np.exp(r.x); found.append((round(Om,5),'%.1e'%np.exp(r.fun),'%.1e'%min(v[i-1],v[i+1])))
    out[lam]=(v,found); rc,kh,kc=horizons(rh,lam)
    print('%s r_h=%.3f lam=%.4f r_c=%.3f: sv minima (Omega, refined sv, neighbour sv) %s (%.0fs)'%(which,rh,lam,rc,found,time.time()-t),flush=True)
pickle.dump((G,out),open('scan_%s_%.3f_%s.pkl'%(which,rh,sys.argv[3][:30]),'wb'))
