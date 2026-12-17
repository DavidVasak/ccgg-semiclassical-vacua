# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: tdep/tdep_gauge.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/tdep/ if at all (python3 archive/tdep_gauge.py).
# ============================================================
import sys, numpy as np; sys.path.insert(0,'../tdep')
from tdep_num import *
Cf,Bf,order=build('mod'); rh=0.8
def resid_profile(Om,pert,xs):
    out=[]
    for x in xs:
        b=bg_sds(x,rh); p=pert(x)
        C=np.array(Cf(x,Om,0.0,*b),dtype=float); out.append(np.abs(C@p).max())
    return max(out)
# mass perturbation (Om=0): derivative of the Schwarzschild background with respect to r_h
def mass_pert(x,e=1e-6):
    bp=np.array(bg_sds(x,rh+e),dtype=float); bm=np.array(bg_sds(x,rh-e),dtype=float); return (bp-bm)/(2*e)
xs=[1.0,2.0,5.0]
print('mass perturbation, Omega=0: max residual',resid_profile(0.0,mass_pert,xs))
# gauge perturbation v -> v + xi exp(Om v): delta h = 2 Om h0, delta sigma = Om sigma0, delta a1 = Om a10 + Om^2, others 0 (xi = 1), try both signs
for Om in (0.0,0.2):
    for sg in (1,-1):
        def gp(x,Om=Om,sg=sg):
            b=np.array(bg_sds(x,rh),dtype=float).reshape(6,3); p=np.zeros((6,3))
            p[0]=sg*2*Om*b[0]; p[1]=sg*Om*b[1]; p[2]=sg*Om*b[2]; p[2,0]+=Om**2
            return p.ravel()
        print('gauge candidate Om=%.1f sign %+d: max residual %.2e'%(Om,sg,resid_profile(Om,gp,xs)))
