# === CCGG semiclassical vacua, draft V12 ===
# review/ds_thresh2.py
# Fits of the thresholds
# Paper:  Table 11
# Method: Tracks the masses over lambda and fits the threshold formulas. Output: ds_thresh.pkl.
# Run:    python3 ds_thresh2.py   (from code/review/)
# ============================================================
import sys, io, contextlib; exec(open('ds_thresh.py').read().split("for L in (")[0])
import numpy as np
lams=np.array([0.001,0.1,0.2,0.25,0.3,0.35,0.3788,0.45,0.55,0.6]); rows=[]
for L in lams: rows.append(spectrum(L)[1])
# track: flat masses and slopes, then verify linearity in H^2
g1,g3=7/3,5/7
flat={'0+':-(4+g3)/(g1*g3),'1b':(g3+4)*(g3-2)/(4*g1*g3),'1a':(g3-2)*(g3+1)/(2*g1*g3),'2b':(g3-2)/(2*g1*g3),'2a':(g3-2)/(4*g1),'0-':(1+g3)/g1}
fit={}
for k,m0 in flat.items():
    # pick at each lambda the value closest to the linear prediction, iterate slope
    s=0.0
    for it in range(6):
        ys=[]; 
        for L,ms in zip(lams,rows):
            pred=m0+s*L/3; ys.append(min(ms,key=lambda m:abs(m-pred)) if ms else np.nan)
        ys=np.array(ys); A=np.vstack([lams/3]).T; s=float(np.linalg.lstsq(A,ys-m0,rcond=None)[0][0])
    fit[k]=(m0,s,np.abs(ys-(m0+s*lams/3)).max())
for k,(m0,s,err) in fit.items(): print('%s  m2_flat=%+.5f slope dm2/dH2=%+.4f  max dev %.1e  zero at lambda=%.5f'%(k,m0,s,err,-3*m0/s))
import pickle; pickle.dump({'lams':lams,'rows':rows,'fit':fit},open('ds_thresh.pkl','wb'))
