# === CCGG semiclassical vacua, draft V12 ===
# tors/gb.py
# Groebner basis of the vector-sector series conditions
# Paper:  Sec. 5.3
# Method: Groebner basis (SymPy) of the series conditions in serv_<mode>.pkl, to decide which lowest
#         coefficients are free.
# Run:    python3 gb.py u|z|uz [numeric]   (from code/tors/)
# ============================================================
import sympy as sp, pickle, sys
g1,Mp,lam,g3=sp.symbols('g1 Mp lambda g3')
mode=sys.argv[1]; numeric=len(sys.argv)>2
out,(f,h,a,b)=pickle.load(open('serv_%s.pkl'%mode,'rb'))
vals={g1:sp.Rational(7,3),Mp:1,lam:sp.Rational(int(sys.argv[2]),10) if numeric else lam,g3:sp.Rational(5,7)} if numeric else {}
maxord=6
eqs=[sp.numer(sp.together(c.subs(vals))) for nm,k,c in out if k<=maxord]
eqs=[e for e in eqs if e!=0]
z=sp.Symbol('z')
amp={'u':a[0],'v':b[0],'uv':a[0]*b[0]}[mode]
# unknown ordering: eliminate high-order coefficients first
allv=[f[2],h[2],a[2],b[2],f[1],h[1],a[1],b[1],h[0],f[0],a[0],b[0]]
used=[x for x in allv if any(e.has(x) for e in eqs)]
G=sp.groebner(eqs+[1-z*amp],z,*used,order='lex')
print(mode,'variables',used)
B=[sp.factor(x) for x in G.exprs]
print('basis size',len(B))
for x in B[-4:]: print('  ',x if len(str(x))<900 else '(long) vars: %s'%sorted(map(str,x.free_symbols)))
