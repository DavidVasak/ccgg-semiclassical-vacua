# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/lsqres.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/lsqres.py).
# ============================================================
# consistency of the 9 equations along the solution: residual of the least-squares solve for the highest derivatives
import sys, pickle, numpy as np; sys.path.insert(0,'../bhm')
from branch import *
import bhL
p=[q for q in pickle.load(open('pol_A.pkl','rb'))['pts'] if abs(q['A']+0.37)<1e-6][0]
lam=p['lam']; LAM[0]=lam; us,_,_=sds(lam); u=us+p['w']
ser=Series(rh,0.4*rh,N); d=p['dh'].copy(); d[0,0]=0
for (f,n),v in zip(PH,u[:4]): d[f,n]=v
d,_=ser.solve(d,[(0,0)]+PH); x0=rh+0.2*ser.rho
sol=solve_ivp(derivs,[x0,rm],series_state(ser,d,x0).real,method='DOP853',rtol=1e-12,atol=1e-14,dense_output=True)
worst=0; scale=0
for x in np.linspace(x0,rm,40):
    X=sol.sol(x); h_,hp,s,A1,A1p,A2,P_,Pp,Q_,Qp=X; dX=derivs(x,X)
    y=[h_,s,A1,A2,P_,Q_]; yp=[hp,dX[2],A1p,dX[5],Pp,Qp]; ypp=[dX[1],0,dX[4],0,dX[7],dX[9]]
    R=np.array(RES(x,y,yp,ypp),dtype=float)
    # scale: size of individual terms -> evaluate with zero highest derivatives
    R0=np.array(RES(x,y,yp,[0]*6),dtype=float)
    worst=max(worst,np.abs(R).max()); scale=max(scale,np.abs(R0).max())
print('max residual of all 9 equations along the h-side solution: %.1e (equation scale %.1e)'%(worst,scale))
