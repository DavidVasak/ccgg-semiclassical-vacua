# === CCGG semiclassical vacua, draft V12 ===
# ghost/summarise.py
# Basin of vacuum B from the battery of runs
# Paper:  Sec. 4.4 (bounds 1.15, 3.1, near lambda_c)
# Method: Reads gr_*.pkl and classifies each run by the initial |dH|/H, sigma^2/H^2 and |d(S.S)|/|S.S|; a
#         run counts as returned if it ended normally with all deviations below 1e-3 (slow modes may still
#         be decaying).
# Run:    python3 summarise.py   (from code/ghost/)
# ============================================================
import numpy as np, pickle, glob, jax.numpy as jnp, sys
from evolve import Run
from spec import Bstate
g1=7/3; g3=5/7
for lam in (0.0,0.2,0.35):
    fs=sorted(glob.glob('gr_*_%g_s*.pkl'%lam))
    if not fs: continue
    H,Hw=Bstate(g1,g3,lam); R=Run(g1,g3,lam,H,Hw); SS=R.sc0['SS']
    back=[];leave=[]
    for f in fs:
        kind=f.split('_')[1]
        for rec in pickle.load(open(f,'rb')):
            eps,d0,dE,ok,tend=rec[:5]; why=rec[5] if len(rec)>5 else ''
            if why=='wall time': continue                # undecided within the time budget
            if why=='invalid' or not np.isfinite(d0['dH']): continue      # slices not spacelike: invalid data
            m=(abs(d0['dH'])/H, d0['sh2']/H**2, abs(d0['dSS'])/abs(SS), kind, eps, tend)
            # a run counts as returned if it ended normally with all deviations small (slow modes may still be decaying)
            okk = ok or (np.isfinite(dE['dH']) and tend>=59.9 and max(abs(dE['dH']),abs(dE['sh2']),abs(dE['dSS']))<1e-3)
            (back if okk else leave).append(m)
    print('lam=%g  H=%.4f  S.S(B)=%.4f  runs: %d returned, %d left'%(lam,H,SS,len(back),len(leave)))
    if back: print('   returned: max |dH|/H=%.2f  max shear^2/H^2=%.2f  max |dSS|/|SS|=%.2f'%tuple(max(b[i] for b in back) for i in range(3)))
    for l in sorted(leave): print('   left: |dH|/H=%.2f shear^2/H^2=%.2f |dSS|/|SS|=%.2f  (%s eps=%g, left at t=%.2f)'%l)
    # smallest perturbation that left, by a combined norm
    if leave:
        nrm=lambda m: max(m[0],np.sqrt(max(m[1],0)),m[2])
        print('   smallest leaving size (max of the three): %.2f ; largest returning size: %.2f'%(min(nrm(l) for l in leave),max(nrm(b) for b in back)))
