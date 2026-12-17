# === CCGG semiclassical vacua, draft V12 ===
# cosmo/stab2.py
# Linear homogeneous stability, block structure
# Paper:  Sec. 4.3 (isotropic thresholds)
# Method: Linearises the reduced equations around flat space and de Sitter fixed points, separating
#         vector+metric and axial blocks.
# Run:    python3 stab2.py   (from code/cosmo/)
# ============================================================
import sympy as sp, pickle
t=sp.symbols('t'); g1,Mp,lam,g3=sp.symbols('g1 Mp lambda g3')
D=pickle.load(open('flrw.pkl','rb')); EL=D['EL']
n,a,P,Q=[sp.Function(s)(t) for s in ('n','a','P','Q')]
al,cf,qf=[sp.Function(s)(t) for s in ('alpha','cc','qq')]
sub={n:1,a:sp.exp(al),P:cf*sp.exp(al),Q:qf*sp.exp(al)}
eqs={k:sp.simplify((EL[k].subs(sub).doit())*sp.exp(-(3 if k=='n' else 2)*al)) for k in ('n','a','P','Q')}
eps,sig=sp.symbols('epsilon sigma'); h1,c1,q1=sp.symbols('h1 c1 q1')
def blocks(H0,c0,vals):
    pert={al:H0*t+eps*h1*sp.exp(sig*t)/sig, cf:c0+eps*c1*sp.exp(sig*t), qf:eps*q1*sp.exp(sig*t)}
    rows={}
    for k in ('n','a','P','Q'):
        e=eqs[k].subs(vals).subs(pert).doit()
        lin=sp.simplify(sp.diff(e,eps).subs(eps,0)*sp.exp(-sig*t))
        rows[k]=[sp.factor(sp.expand(sp.diff(lin,x))) for x in (h1,c1,q1)]
    return rows
# flat space, general couplings, lambda=0
rows=blocks(0,0,{lam:0})
print('FLAT: n-row',rows['n'],'\n a-row',rows['a'],'\n P-row',rows['P'],'\n Q-row',rows['Q'])
sample={g1:sp.Rational(7,3),Mp:1,lam:0,g3:sp.Rational(5,7)}
for H0,c0 in ((sp.Float('0.912917503034605'),sp.Float('0.222441544730164')),(sp.Float('0.912917503034605'),sp.Float('-1.13535904776477'))):
    rows=blocks(H0,c0,sample)
    M=sp.Matrix([rows['n'][:2],rows['P'][:2]])
    vec=sp.Poly(sp.expand(M.det()),sig).nroots()
    ax=sp.Poly(sp.expand(rows['Q'][2]),sig).nroots()
    print('c=%s: vector+metric sigma/H:'%c0,[sp.N(x/H0,5) for x in vec],' axial sigma/H:',[sp.N(x/H0,5) for x in ax])
    print('   n-row q-entry, P-row q-entry (decoupling check):',rows['n'][2],rows['P'][2])
