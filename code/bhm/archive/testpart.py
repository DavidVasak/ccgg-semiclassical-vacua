# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/testpart.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/testpart.py).
# ============================================================
# observables for test particles: mass function, photon sphere, static radius, shadow, redshift, surface gravities
import sys, pickle, numpy as np; sys.path.insert(0,'../bhm')
from prof_acc import profile
from branch import *
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq as bq
P=pickle.load(open('pol_A.pkl','rb'))['pts']; sel=[p for p in P if abs(p['A']+0.37)<1e-6 or abs(p['A']-0.072)<1e-6]
out={}
for p in sel:
    K=profile(p,npts=4000); r=K['r']; o=np.argsort(r); r=r[o]; h=K['h'][o]; s=K['s'][o]; lam=K['lam']
    keep=np.concatenate([[True],np.diff(r)>1e-9]); r,h,s=r[keep],h[keep],s[keep]
    hs=CubicSpline(r,h); ms=CubicSpline(r,(r/2)*(1-h/s**2-lam*r**2/3))
    M=rh*(1-lam*rh**2/3)/2; hS=lambda x:1-2*M/x-lam*x**2/3
    f=lambda x:(hs(x,1)*x-2*hs(x))            # d/dr (h/r^2) * r^3
    rph=bq(f,0.35,0.7); rphS=3*M
    rs=bq(lambda x:hs(x,1),0.6,2.3); rsS=(3*M/lam)**(1/3)
    sh=np.sqrt(hs(rs)/hs(rph))*rph/rs; shS=np.sqrt(hS(rsS)/hS(rphS))*rphS/rsS      # sin(alpha) for observer at static radius
    z=np.sqrt(hs(rs)/hs(rph)); zS=np.sqrt(hS(rsS)/hS(rphS))
    grid=np.linspace(r[0],r[-1],2000); mm=ms(grid)
    print('A=%+.3f lam=%.6f M_SdS=%.5f'%(p['A'],lam,M))
    print('  mass function m(r): at r=%.3f %.6f | min %.6f at r=%.3f | max %.6f at r=%.3f | at r=%.3f %.6f'%(grid[0],mm[0],mm.min(),grid[mm.argmin()],mm.max(),grid[mm.argmax()],grid[-1],mm[-1]))
    print('  photon sphere r_ph=%.5f vs 3M=%.5f (rel %+.1e)'%(rph,rphS,rph/rphS-1))
    print('  static radius r_s=%.5f vs %.5f (rel %+.1e)'%(rs,rsS,rs/rsS-1))
    print('  shadow sin(alpha) at r_s: %.6f vs %.6f (rel %+.1e)'%(sh,shS,sh/shS-1))
    print('  redshift factor photon sphere -> r_s: %.6f vs %.6f (rel %+.1e)'%(z,zS,z/zS-1))
    out[p['A']]=dict(r=grid,m=mm,M=M,rph=rph,rphS=rphS,rs=rs,rsS=rsS,sh=sh,shS=shS,z=z,zS=zS,lam=lam)
pickle.dump(out,open('testpart.pkl','wb'))
