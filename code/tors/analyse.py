# === CCGG semiclassical vacua, draft V12 ===
# tors/analyse.py
# No torsion: Schwarzschild-de Sitter is the only static solution
# Paper:  Sec. 5.2
# Method: Algebraic form of the torsion-free equations of fe.pkl; checks that Schwarzschild-de Sitter solves
#         them and factorises E_t - E_r.
# Run:    python3 analyse.py   (from code/tors/)
# ============================================================
import sympy as sp, pickle
r=sp.symbols('r',positive=True)
g1,Mp,l0=sp.symbols('g1 Mp lambda0',real=True)
A=sp.Function('A')(r); B=sp.Function('B')(r)
D=pickle.load(open('fe.pkl','rb')); K=D['K']; E=D['E']
a,b,c,d,kap,lam=sp.symbols('a b c d kappa lambda')
Ka,Kb,Kc,Kd=K[(0,1)],K[(0,2)],K[(1,2)],K[(2,3)]
Et=g1*(a**2+2*b**2-2*c**2-d**2)-Mp**2*(2*c+d+l0)
Er=g1*(a**2+2*c**2-2*b**2-d**2)-Mp**2*(2*b+d+l0)
Eth=g1*(d**2-a**2)-Mp**2*(a+b+c+l0)
sub={a:Ka,b:Kb,c:Kc,d:Kd}
print('algebraic form matches:',[sp.simplify(E[i]-x.subs(sub)) for i,x in zip([0,1,2],[Et,Er,Eth])])
# 1) Schwarzschild-de Sitter check
rs=sp.symbols('r_s')
As=1-rs/r-l0*r**2/3
print('SdS solves:',[sp.simplify(e.subs({A:As,B:1/As}).doit()) for e in E[:3]])
# 2) branch structure
print('E_t-E_r factor:',sp.factor(Et-Er))
# Case I: b=c  -> AB=1
EtI=Et.subs(c,b); EthI=Eth.subs(c,b)
print('Case I: sum',sp.factor(EtI+EthI),' diff',sp.factor(EtI-EthI))
# I-b: a+d=-Mp^2/(2 g1): b const, A=C+k r^2 ...
k,C=sp.symbols('k C')
AI=C+k*r**2
vals={x:sp.simplify(y.subs({A:AI,B:1/AI}).doit()) for x,y in sub.items()}
print('I-b curvatures',vals)
sol=sp.solve([sp.simplify(e.subs({A:AI,B:1/AI}).doit()) for e in E[:3]],[C,k,l0],dict=True)
print('I-b: A=C+k r^2 solutions incl. constraint on lambda0:',sol)
# Case II: b+c=-Mp^2/(2 g1), b!=c
s2=sp.solve([Et.subs(b,-Mp**2/(2*g1)-c),Er.subs(b,-Mp**2/(2*g1)-c),Eth.subs(b,-Mp**2/(2*g1)-c)],[a,d],dict=True)
print('Case II a,d:',s2)
d0=sp.symbols('d0')
BII=1/(1+d0*r**2)   # from K23=d0 const
print('check K23,K12 for BII:',sp.simplify(Kd.subs(B,BII).doit()),sp.simplify(Kc.subs(B,BII).doit()))
# then c=d0, b=b0 const, A'/A=2 b0 r B
b0=sp.symbols('b0')
AII=sp.exp(sp.integrate(2*b0*r*BII,r))
aII=sp.simplify(Ka.subs({A:AII,B:BII}).doit())
print('Case II a(r)=',sp.factor(aII),'  da/dr=',sp.factor(sp.diff(aII,r)))
# 3) regular centre: series
N=4
ac=sp.symbols('a1:%d'%(N+1)); bc=sp.symbols('b1:%d'%(N+1))
Aser=1+sum(ac[i]*r**(2*(i+1)) for i in range(N)); Bser=1+sum(bc[i]*r**(2*(i+1)) for i in range(N))
eqs=[]
for e in E[:3]:
    ex=sp.series(sp.simplify(e.subs({A:Aser,B:Bser}).doit()),r,0,5).removeO()
    eqs+= [sp.expand(ex).coeff(r,p) for p in (0,2,4)]
print('regular-centre solutions (lowest orders):',sp.solve(eqs[:3]+eqs[3:6],[ac[0],bc[0],ac[1],bc[1]],dict=True))
