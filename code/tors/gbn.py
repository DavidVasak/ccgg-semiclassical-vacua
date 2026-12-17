# === CCGG semiclassical vacua, draft V12 ===
# tors/gbn.py
# Groebner basis, numeric couplings
# Paper:  Sec. 5.3
# Method: As gb.py for servn_<mode>.pkl up to a given order.
# Run:    python3 gbn.py u|z|uz maxorder   (from code/tors/)
# ============================================================
import sympy as sp, pickle, sys
mode=sys.argv[1]; maxord=int(sys.argv[2])
out,(f,h,a,b)=pickle.load(open('servn_%s.pkl'%mode,'rb'))
eqs=[sp.numer(sp.together(c)) for nm,k,c in out if k<=maxord]; eqs=[e for e in eqs if e!=0]
z=sp.Symbol('z'); amp={'u':a[0],'v':b[0],'uv':a[0]*b[0]}[mode]
allv=[]
for i in reversed(range(len(f))): allv+=[f[i],h[i]]+([a[i]] if i<len(a) else [])+([b[i]] if i<len(b) else [])
allv=[a[-1],b[-1]]+allv
used=[x for x in allv if any(e.has(x) for e in eqs)]
G=sp.groebner(eqs+[1-z*amp],z,*used,order='lex')
B=G.exprs; print(mode,'max order',maxord,'basis size',len(B))
for x in B: print('  ',sp.factor(x) if len(str(x))<300 else '(long)')
