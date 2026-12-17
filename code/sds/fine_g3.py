# === CCGG semiclassical vacua, draft V12 ===
# sds/fine_g3.py
# Fine scan in Omega/kappa_h
# Paper:  Sec. 5.5 (second coupling), App. F
# Method: 103 values between 0.05 and 2.6.
# Run:    python3 fine_g3.py ccgg3|ccgg rh lam   (from code/sds/)
# ============================================================
import sys, numpy as np; sys.path.insert(0,'.')
from sds_modes import *
which=sys.argv[1]; rh=float(sys.argv[2]); lam=float(sys.argv[3])
rc,kh,kc=horizons(rh,lam)
q=np.linspace(0.05,2.6,103); out=[]
for x in q:
    Om=x*kh; s=Om/kc
    if abs(s-round(s))<2e-3: Om*=1.003
    try: v=match(which,rh,lam,Om,Om/kc-2)
    except Exception: v=np.nan
    out.append(v)
out=np.array(out); lo=[i for i in range(1,len(q)-1) if out[i]<out[i-1] and out[i]<out[i+1]]
print('%s r_h=%.2f lam=%.2f kappa_h=%.3f: local minima at Omega/kappa_h = %s with sv %s (median sv %.1e)'%(which,rh,lam,kh,[round(q[i],3) for i in lo],['%.0e'%out[i] for i in lo],np.nanmedian(out)),flush=True)
