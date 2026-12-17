# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/cont_branch.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/cont_branch.py).
# ============================================================
# resumable continuation of the torsion-hair branch from lambda* down to lambda = 0 (r_h = 0.3, sample couplings)
import sys, pickle, time, os; sys.path.insert(0,'../bhm')
from branch import *
from probe import solve
ST='../bhm/branch_state.pkl'
budget=float(sys.argv[1]) if len(sys.argv)>1 else 520
T0=time.time()
if os.path.exists(ST): S=pickle.load(open(ST,'rb'))
else:
    H=pickle.load(open('hairy_sol.pkl','rb')); B=pickle.load(open('bif.pkl','rb'))
    S={'pts':[{'lam':B['lam_s'],'w':np.zeros(9),'dh':B['dh'],'dc':B['dc'],'R':0.0},
              {'lam':H['lam'],'w':H['u']-H['u_sds'],'dh':H['dh'],'dc':H['dc'],'R':float(np.abs(H['R']).max())}],
       'step':-0.006,'done':False,'log':[]}
while not S['done'] and time.time()-T0<budget:
    p1,p2=S['pts'][-2],S['pts'][-1]
    lam=max(p2['lam']+S['step'],0.0)
    if len(S['pts'])>=3:
        L=np.array([p['lam'] for p in S['pts'][-3:]]); W=np.array([p['w'] for p in S['pts'][-3:]])
        w_pred=sum(W[i]*np.prod([(lam-L[j])/(L[i]-L[j]) for j in range(3) if j!=i]) for i in range(3))
    else:
        t=(lam-p2['lam'])/(p2['lam']-p1['lam']); w_pred=p2['w']+t*(p2['w']-p1['w'])
    u_s,dh_s,dc_s=sds(lam)
    n,u=solve(lam,u_s+w_pred,p2["dh"],p2["dc"],nfev=70)
    ok=(u is not None) and n<1e-4
    msg='lambda=%.5f step=%.4f |R|=%.1e %s  t=%.0fs'%(lam,S['step'],n,'ok' if ok else 'reject',time.time()-T0)
    print(msg,flush=True); S['log'].append(msg)
    if ok:
        LAM[0]=lam; sh=Shooter(rh,rm,0.4*rh,0.12,p2['dh'],p2['dc']); sh.residual(u)
        S['pts'].append({'lam':lam,'w':u-u_s,'u':u,'dh':sh.dh,'dc':sh.dc,'R':n})
        S['step']=max(S['step']*1.3,-0.03)
        if lam<=0.0: S['done']=True
    else:
        S['step']=S['step']/2
        if abs(S["step"])<2e-4: S['log'].append('step too small, branch may turn'); S['done']=True
    pickle.dump(S,open(ST,'wb'))
print('points:',len(S['pts']),' last lambda=%.5f'%S['pts'][-1]['lam'],' done=',S['done'])
