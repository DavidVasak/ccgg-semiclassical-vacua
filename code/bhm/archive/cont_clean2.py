# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/cont_clean2.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/cont_clean2.py).
# ============================================================
# accurate branch points at a prescribed list of amplitudes, sequential, Newton/Broyden corrector
# usage: python3 cont_clean.py <out.pkl> A1 A2 A3 ...
import sys, pickle, time, os; sys.path.insert(0,'../bhm')

from newton_core import *
OUT=sys.argv[1]; As=[float(a) for a in sys.argv[2:]]
seed=pickle.load(open('../bhm/acc_all.pkl','rb'))['pts']
pts=list(seed); res_pts=[]
for A in As:
    near=sorted(pts,key=lambda p:abs(p['A']-A))[:2]
    if len(near)==1: w_p=near[0]['w']*(A/near[0]['A']); l_p=near[0]['lam']
    else:
        p0,p1=near; t=(A-p0['A'])/(p1['A']-p0['A']); w_p=p0['w']+t*(p1['w']-p0['w']); l_p=p0['lam']+t*(p1['lam']-p0['lam'])
    T0=time.time(); res=correct(np.concatenate([w_p,[10*l_p]]),A,near[0],tol=1e-9,maxit=20)
    if res is None: print('A=%.4f failed'%A,flush=True); continue
    z,n,dd=res; lam=z[-1]/10
    print('clean: A=%+.4f lambda=%.6f |F|=%.1e  %.0fs'%(A,lam,n,time.time()-T0),flush=True)
    if n<1e-7:
        p={'A':A,'lam':lam,'w':z[:-1],'dh':dd[0],'dc':dd[1],'R':n}; pts.append(p); res_pts.append(p)
        pickle.dump({'pts':res_pts},open(OUT,'wb'))
