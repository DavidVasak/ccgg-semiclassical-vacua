# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/nl_ext.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/nl_ext.py).
# ============================================================
# extend the lambda=0 hairy branch (modified theory) with adaptive steps and a quadratic predictor
import sys, pickle, time, numpy as np; sys.path.insert(0,'../bhm')
from nonlin0 import *
OUT=sys.argv[1]; SGN=float(sys.argv[2]); AMAX=float(sys.argv[3])
pts=[p for p in pickle.load(open(OUT,'rb')) if p['R']<1e-7]
p0,_=pS(rb)
P=[{'A':0.0,'z':np.concatenate([p0,[rb]])}]+sorted(pts,key=lambda p:abs(p['A']))
dA=0.01
while abs(P[-1]['A'])<AMAX and dA>1e-3:
    A=P[-1]['A']+SGN*dA; k=min(3,len(P)); As=np.array([q['A'] for q in P[-k:]])
    zp=sum(P[-k+i]['z']*np.prod([(A-As[j])/(As[i]-As[j]) for j in range(k) if j!=i]) for i in range(k))
    t0=time.time()
    try:
        z,n=correct(zp,A)
        ok=n<1e-7
        if ok: mR,kap,sinf=observables(z)
    except Exception as ex: ok=False; n=np.nan
    if ok:
        P.append({'A':A,'z':z,'R':n,'M':mR,'kappa':kap}); dA=min(dA*1.3,0.03)
        pickle.dump([q for q in P if q['A']!=0.0],open(OUT,'wb'))
        print('A=%+.4f r_h=%.6f |F|=%.1e M=%.6f kappa=%.6f %.0fs'%(A,z[4],n,mR,kap,time.time()-t0),flush=True)
    else:
        print('A=%+.4f failed (|F|=%.1e), halving step'%(A,n),flush=True); dA/=2
print('done',flush=True)
