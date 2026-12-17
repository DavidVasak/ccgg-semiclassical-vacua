# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/shoot2run.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/shoot2run.py).
# ============================================================
import sys; sys.path.insert(0,'../bhm')
from shootbh import *
from scipy.optimize import least_squares, brentq
G=pickle.load(open('../bhm/guess.pkl','rb'))
Hs_,bs_,Ms_=sp.symbols('H_s beta_s M_s'); beta=float(B['beta'])
def tay(fs,x0,rho): return np.array([[float(c)*rho**k for k,c in enumerate(mp.taylor(f,x0,N))] for f in fs])
def guess_d(rh,rho,which,M,x0):
    g=G[which]; sub={Hs_:Hs,bs_:beta,Ms_:M}
    fa={k:sp.lambdify(rsym,g[k].subs(sub),'mpmath') for k in g}
    hf=sp.lambdify(rsym,G['h'].subs(sub),'mpmath')
    sg=1 if which=='in' else -1
    return tay([hf,lambda x:sg+0*x,fa['a1'],fa['a2'],fa['P'],fa['Q']],x0,rho)
rh=float(sys.argv[1]); rm=float(sys.argv[2]); nfev=int(sys.argv[3])
M=rh*(1-Hs**2*rh**2)/2
rc=brentq(lambda x:1-2*M/x-Hs**2*x**2,0.5/Hs,1/Hs)
sh=Shooter(rh,rm,0.4*rh,0.08)
sh.dh=guess_d(rh,0.4*rh,'in',M,rh); sh.dc=guess_d(rc,0.08,'out',M,rc)
u0=np.concatenate([[sh.dh[f,n] for (f,n) in PH],[rc],[sh.dc[f,n] for (f,n) in PC]])
T0=time.time(); best=[1e9,None]
def fun(u):
    try:
        R,info=sh.residual(u)
        if info[2]!=0 or info[3]!=0 or not np.all(np.isfinite(R)) or max(info[0],info[1])>1e-6: return np.full(10,1e2)
    except Exception: return np.full(10,1e2)
    n=np.abs(R).max()
    if n<best[0]: best[0]=n; best[1]=u.copy(); print('  |R|=%.3e rc=%.6f t=%.0fs'%(n,u[4],time.time()-T0),flush=True)
    return R
R0=fun(u0); print('initial |R| =',np.abs(R0).max(), ' rc guess',rc)
res=least_squares(fun,u0,method='lm',xtol=1e-15,ftol=1e-15,max_nfev=nfev)
print('done |R|=%.3e'%np.abs(res.fun).max())
pickle.dump({'rh':rh,'rm':rm,'u':res.x,'R':res.fun,'dh':sh.dh,'dc':sh.dc,'M':M},open('bh_sol_%g.pkl'%rh,'wb'))
