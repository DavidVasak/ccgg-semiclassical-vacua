# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/bhB_diag.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/bhB_diag.py).
# ============================================================
import sys, pickle; sys.path.insert(0,'../bhm')
from contL import *
lam,rh,rm=0.0,0.1,0.5
LAM[0]=lam; H,Hw,beta=vacB(lam); M=rh*(1-H**2*rh**2)/2; rc=brentq(lambda x:1-2*M/x-H**2*x**2,rh*1.01,1/H)
dh=guess_taylor('in',rh,0.4*rh,N,H,beta,M); dc=guess_taylor('out',rc,0.12,N,H,beta,M)
u0=np.concatenate([[dh[f,n] for (f,n) in PH],[rc],[dc[f,n] for (f,n) in PC]])
sh=Shooter(rh,rm,0.4*rh,0.12,dh,dc)
Xh=sh.side_h(u0[:4]); Xc=sh.side_c(u0[4],u0[5:])
ser=Series(rh,0.4*rh,N); print('h-series err of guess (before solve):',np.abs(ser.F(dh)).max())
names='h hp s a1 a1p a2 P Pp Q Qp'.split()
# guess values at rm (ingoing)
G=pickle.load(open('guess.pkl','rb')); import sympy as sp
r=sp.Symbol('r'); Hs,bs,Ms=sp.symbols('H_s beta_s M_s'); sub={Hs:H,bs:beta,Ms:M,r:rm}
g=[float(G['h'].subs(sub)),float(sp.diff(G['h'],r).subs(sub)),1.0]
for k in ('a1','a2','P','Q'):
    g.append(float(G['in'][k].subs(sub)))
    if k in ('a1','P','Q'): g.append(float(sp.diff(G['in'][k],r).subs(sub)))
gv=[g[0],g[1],g[2],g[3],g[4],g[5],g[6],g[7],g[8],g[9]]
for n_,a,b,c in zip(names,Xh,Xc,gv): print('%4s  h-side %+.5f  c-side %+.5f  guess %+.5f'%(n_,a,b,c))
print('dh after series solve vs guess, max change per function:',np.round(np.abs(sh.dh_new-dh).max(1),4))
print('dc after series solve vs guess, max change per function:',np.round(np.abs(sh.dc_new-dc).max(1),4))
