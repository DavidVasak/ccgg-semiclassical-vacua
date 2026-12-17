# === CCGG semiclassical vacua, draft V12 ===
# bhm/nl_redo.py
# Extended hairy branch with corrected asymptotics
# Paper:  Sec. 7.5, Fig. 28
# Method: Adaptive continuation from the bifurcation. Output: nlB_pos.pkl, nlB_neg.pkl.
# Run:    python3 nl_redo.py out.pkl sign Amax   (from code/bhm/)
# ============================================================
# lambda=0 branch with the corrected asymptotic condition, from the bifurcation outward, adaptive steps
import sys, pickle, time, numpy as np; sys.path.insert(0,'../bhm')
from nonlin0 import *
OUT=sys.argv[1]; SGN=float(sys.argv[2]); AMAX=float(sys.argv[3])
old={round(p['A'],4):p for f in ('nl_pos.pkl','nl_neg.pkl') for p in pickle.load(open(f,'rb'))}
p0,_=pS(rb); P=[{'A':0.0,'z':np.concatenate([p0,[rb]])}]
try: P+=pickle.load(open(OUT,'rb'))
except Exception: pass
dA=0.03
while abs(P[-1]['A'])<AMAX and dA>5e-4:
    A=round(P[-1]['A']+SGN*dA,5)
    if round(A,4) in old: zp=old[round(A,4)]["z"]
    else:
        k=min(3,len(P)); As=np.array([q['A'] for q in P[-k:]])
        zp=sum(P[-k+i]['z']*np.prod([(A-As[j])/(As[i]-As[j]) for j in range(k) if j!=i]) for i in range(k))
    t0=time.time()
    try:
        z,n=correct(zp,A); ok=n<1e-7
        if ok: mR,kap,sinf=observables(z)
    except Exception as ex: ok=False; n=np.nan
    if ok:
        P.append({'A':A,'z':z,'R':n,'M':mR,'kappa':kap}); dA=min(dA*1.3,0.04)
        pickle.dump(P[1:],open(OUT,'wb'))
        print('A=%+.4f r_h=%.6f |F|=%.1e M(R)=%.6f kappa=%.6f %.0fs'%(A,z[4],n,mR,kap,time.time()-t0),flush=True)
    else:
        print('A=%+.4f failed (|F|=%.1e), halving step'%(A,n),flush=True); dA/=2
print('done',flush=True)
