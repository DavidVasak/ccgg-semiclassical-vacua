# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/inv.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/inv.py).
# ============================================================
import sys, pickle; sys.path.insert(0,'../bhm')
from branch import *
B=pickle.load(open('bif.pkl','rb')); vh=B['v']/np.linalg.norm(B['v'])
pts=[]
for f in sys.argv[1:]:
    try: pts+=pickle.load(open(f,'rb'))['pts']
    except Exception as e: print(f,e)
for p in sorted(pts,key=lambda p:p['A']):
    lam=p['lam']; u_s,_,_=sds(lam); u=u_s+p['w']
    serh=Series(rh,0.4*rh,N); serc=Series(u[4],0.12,N)
    kh=(p['dh'][0,1]/serh.rho)/(2*p['dh'][1,0]); kc=(p['dc'][0,1]/serc.rho)/(2*p['dc'][1,0])
    print('A=%+.4f lam=%.6f rc=%.6f sigma_h=%.6f sigma_c=%.6f kh/kc=%.6f  a2_h=%.5f a2_c=%.5f |F|=%.0e'%(p['A'],lam,u[4],p['dh'][1,0],p['dc'][1,0],kh/kc,p['dh'][3,0],p['dc'][3,0],p['R']))
    print('    w=',np.round(p['w'],5))
