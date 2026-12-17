# === CCGG semiclassical vacua, draft V12 ===
# bh/ef_check.py
# Exact solutions in the horizon-regular frame
# Paper:  Sec. 5.5, App. F
# Method: Verifies that Schwarzschild-de Sitter and vacuum B solve the equations of ef_EL.pkl; shared by
#         guess.py.
# Run:    python3 ef_check.py   (from code/bh/)
# ============================================================
import sympy as sp, pickle, mpmath as mp
v,r,th,ph=sp.symbols('v r theta phi'); X=[v,r,th,ph]; I4=range(4)
D=pickle.load(open('ef_EL.pkl','rb')); EL=D['EL']
E00,E01,E10,E11,rho=[sp.Function(n)(r) for n in ('E00','E01','E10','E11','rho')]
a1,a2,P,Q=[sp.Function(n)(r) for n in ('a1','a2','P','Q')]
h,sg=sp.Function('h')(r),sp.Function('sigma')(r)
gauge={E00:(1+h)/2,E01:-sg,E10:(h-1)/2,E11:-sg,rho:r}
def eqs_on(hx,sx,conn):
    out={}
    for k,ex in EL.items():
        e2=ex.subs(gauge).subs({h:hx,sg:sx}).subs(conn).doit()
        out[k]=e2
    return out
# connection solving S(Omega e, omega)=0 for the gauge-fixed frame
def lc_conn(hx,sx,dlnO_v,dlnO_r):
    A1,A2,PP,QQ=sp.symbols('A1 A2 PP QQ')
    eta=sp.diag(1,-1,-1,-1); s=sp.sin(th)
    e=sp.Matrix([[(1+hx)/2,-sx,0,0],[(hx-1)/2,-sx,0,0],[0,0,r,0],[0,0,0,r*s]])
    ol=[[[0]*4 for _ in I4] for _ in I4]
    def setp(i,j,vec):
        ol[i][j]=list(vec); ol[j][i]=[-q for q in vec]
    setp(0,1,[A1,A2,0,0]); setp(0,2,[0,0,PP,0]); setp(0,3,[0,0,0,PP*s]); setp(1,2,[0,0,QQ,0]); setp(1,3,[0,0,0,QQ*s]); setp(2,3,[0,0,0,sp.cos(th)])
    om=[[[eta[i,i]*ol[i][j][m] for m in I4] for j in I4] for i in I4]
    dlnO=[dlnO_v,dlnO_r,0,0]
    conds=[]
    for i in I4:
        for m in I4:
            for n in I4:
                if m<n:
                    Sx=sp.Rational(1,2)*(sp.diff(e[i,m],X[n])-sp.diff(e[i,n],X[m])+sum(om[i][j][n]*e[j,m]-om[i][j][m]*e[j,n] for j in I4))
                    Sx+=sp.Rational(1,2)*(dlnO[n]*e[i,m]-dlnO[m]*e[i,n])
                    conds.append(sp.simplify(Sx))
    conds=[c for c in conds if c!=0]
    sol=sp.solve(conds,[A1,A2,PP,QQ],dict=True)
    assert len(sol)==1, (sol,conds)
    sol=sol[0]
    return {a1:sol[A1],a2:sol[A2],P:sol[PP],Q:sol[QQ]}
M=sp.Rational(1,10)
hS=1-2*M/r
c=lc_conn(hS,sp.Integer(1),0,0)
print('Schwarzschild connection:',c)
res=eqs_on(hS,1,c); print('Schwarzschild residuals:',{k:sp.simplify(x) for k,x in res.items()})
G1,G3=mp.mpf(7)/3,mp.mpf(5)/7
qa=192*G1**2*G3; qb=-4*G1*(48+72*G3+15*G3**2); qc=3*G3*(4+G3)**2
x2=(-qb-mp.sqrt(qb**2-4*qa*qc))/(2*qa); cB=mp.sqrt(x2); HB=(4+G3-8*G1*cB**2)/(8*G1*cB)
H=sp.Float(HB,30); beta=sp.Float(cB-HB,30)
hB=1-H**2*r**2
for sgn,lab in ((-1,'outgoing (sigma=-1)'),(1,'ingoing (sigma=+1)')):
    # outgoing: t_c = u + int dr/(1+Hr); ingoing: t_c = v - int dr/(1-Hr)
    dr_tc = 1/(1+H*r) if sgn==-1 else -1/(1-H*r)
    cB_=lc_conn(hB,sp.Integer(-sgn) if False else sp.Integer(sgn),beta,beta*dr_tc)
    res=eqs_on(hB,sgn,cB_)
    vals={k:float(abs(sp.N(x.subs(r,sp.Rational(3,4)),20))) for k,x in res.items()}
    print('vacuum B',lab,' residuals at r=3/4:',vals)
    print('   connection at r=1/H:',{str(k):sp.N(sp.limit(vv,r,1/H) if False else vv.subs(r,1/H-sp.Float(1e-12)),6) for k,vv in cB_.items()})
pickle.dump({'gauge':gauge},open('ef_gauge.pkl','wb'))
