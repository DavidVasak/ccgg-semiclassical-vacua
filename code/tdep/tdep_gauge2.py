# === CCGG semiclassical vacua, draft V12 ===
# tdep/tdep_gauge2.py
# The gauge mode
# Paper:  App. F
# Method: Residual of the residual-gauge perturbation.
# Run:    python3 tdep_gauge2.py   (from code/tdep/)
# ============================================================
import sys, numpy as np, itertools; sys.path.insert(0,'../tdep')
from tdep_num import *
Cf,Bf,order=build('mod'); rh=0.8
def resid(Om,pert,xs=(1.0,2.0,5.0)):
    return max(np.abs(np.array(Cf(x,Om,0.0,*bg_sds(x,rh)),dtype=float)@pert(x)).max() for x in xs)
# v -> v + xi(v), xi' = exp(Om v): dh=-2h0, ds=-s0, da1=-a10 + s1*Om, boost eta = s2*1 rotates (P,Q)
for s1,s2,s3 in itertools.product((1,-1),(1,-1),(1,-1)):
    def gp(x,Om=0.2):
        b=np.array(bg_sds(x,rh),dtype=float).reshape(6,3); p=np.zeros((6,3))
        p[0]=-2*b[0]; p[1]=-b[1]; p[2]=-b[2]; p[2,0]+=s1*Om
        p[4]=s2*b[5]; p[5]=s3*b[4]
        return p.ravel()
    print('signs (%+d,%+d,%+d): residual %.2e'%(s1,s2,s3,resid(0.2,gp)))
