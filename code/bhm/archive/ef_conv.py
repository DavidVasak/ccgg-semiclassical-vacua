# === CCGG semiclassical vacua, draft V10 ===
# ARCHIVED: bhm/ef_conv.py
# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce
# the results of V10 and is kept for the record only. Paths inside refer to the parent directory,
# so run it from code/bhm/ if at all (python3 archive/ef_conv.py).
# ============================================================
# conversion of outgoing-EF data (sigma<0) into ingoing-EF gauge (sigma>0) at the same r
import sympy as sp, pickle
r=sp.Symbol('r'); th=sp.Symbol('theta')
h,s,A1,A2,PP,QQ=[sp.Function(n)(r) for n in ('h','s','A1','A2','PP','QQ')]   # outgoing: sigma=-s
eta=sp.diag(1,-1,-1,-1); I4=range(4); sn=sp.sin(th)
def oml(a1,a2,P,Q):
    # om[mu] = matrix om^i_j along coordinate mu=(time, r, theta, phi)
    ol=[[[0]*4 for _ in I4] for _ in I4]
    def setp(i,j,vec):
        ol[i][j]=list(vec); ol[j][i]=[-q for q in vec]
    setp(0,1,[a1,a2,0,0]); setp(0,2,[0,0,P,0]); setp(0,3,[0,0,0,P*sn]); setp(1,2,[0,0,Q,0]); setp(1,3,[0,0,0,Q*sn]); setp(2,3,[0,0,0,sp.cos(th)])
    return [sp.Matrix(4,4,lambda i,j: eta[i,i]*ol[i][j][m]) for m in I4]
psi=-sp.log(h)            # e^psi = 1/h
Lb=sp.eye(4); Lb[0,0]=sp.cosh(psi); Lb[0,1]=sp.sinh(psi); Lb[1,0]=sp.sinh(psi); Lb[1,1]=sp.cosh(psi)
Rf=sp.diag(1,-1,1,1); L=Rf*Lb; Li=L.inv()
om=oml(A1,A2,PP,QQ)
omp=[sp.simplify(L*om[m]*Li-(sp.diff(L,r) if m==1 else sp.zeros(4))*Li) for m in I4]
# coordinates: u = v - 2 r*, dr*/dr = s/h  ->  omega_r(in) = omega_r - 2 (s/h) omega_u
om_v=omp[0]; om_r=sp.simplify(omp[1]-2*s/h*omp[0])
a1_in=sp.simplify(eta[0,0]*om_v[0,1]); a2_in=sp.simplify(eta[0,0]*om_r[0,1])
P_in=sp.simplify(eta[0,0]*omp[2][0,2]); Q_in=sp.simplify(eta[1,1]*omp[2][1,2])
print('a1_in =',a1_in); print('a2_in =',a2_in); print('P_in =',P_in); print('Q_in =',Q_in)
# consistency of the phi components
print('phi check:',sp.simplify(eta[0,0]*omp[3][0,3]-P_in*sn), sp.simplify(eta[1,1]*omp[3][1,3]-Q_in*sn), sp.simplify(omp[3][2,3]*eta[2,2]-sp.cos(th)))
pickle.dump({'a1':a1_in,'a2':a2_in,'P':P_in,'Q':Q_in},open('ef_conv.pkl','wb'))
