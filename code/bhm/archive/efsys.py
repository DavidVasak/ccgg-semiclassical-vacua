# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/efsys.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/efsys.py).
# ============================================================
import sympy as sp, pickle, numpy as np
_d=pickle.load(open('../bhm/ef_num.pkl','rb'))
_r,_Y,_Y1,_Y2=_d['syms']
RES=sp.lambdify([_r,_Y,_Y1,_Y2],_d['exprs'],'numpy',cse=True)
DYN=[0,2,4,5,7,8]; CON=[1,3,6]
# unknown highest derivatives: h'', sigma', a1'', a2', P'', Q''
UNK=[('pp',0),('p',1),('pp',2),('p',3),('pp',4),('pp',5)]
def unpack(X):
    h,hp,s,a1,a1p,a2,P,Pp,Q,Qp=X
    return [h,s,a1,a2,P,Q],[hp,0.0,a1p,0.0,Pp,Qp]
def lin(r,X):
    y,yp=unpack(X); yp=list(yp); ypp=[0.0]*6
    def ev(z):
        yp2=list(yp); ypp2=list(ypp)
        for (kind,i),zz in zip(UNK,z):
            if kind=='pp': ypp2[i]=zz
            else: yp2[i]=zz
        return np.array(RES(r,y,yp2,ypp2),dtype=complex)
    b=ev(np.zeros(6)); A=np.zeros((9,6),dtype=complex)
    for j in range(6):
        e=np.zeros(6); e[j]=1.0; A[:,j]=ev(e)-b
    return A,b,ev
def derivs(r,X,check=False):
    A,b,ev=lin(r,X)
    z=np.linalg.solve(A[DYN],-b[DYN])
    h,hp,s,a1,a1p,a2,P,Pp,Q,Qp=X
    dX=np.array([hp,z[0],z[1],a1p,z[2],z[3],Pp,z[4],Qp,z[5]])
    if check: return dX, np.abs(ev(z)).max(), np.linalg.cond(A[DYN])
    return dX
