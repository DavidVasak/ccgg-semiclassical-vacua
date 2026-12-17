# === CCGG semiclassical vacua, draft V12 ===
# tors/gsolve.py
# Lowest-order conditions of the general regular centre
# Paper:  Sec. 5.3
# Method: Solves the equations that involve only the lowest coefficients, at any order (from gen_2_4.pkl).
#         Output: gb_low.pkl.
# Run:    python3 gsolve.py   (from code/tors/)
# ============================================================
import sympy as sp, pickle
out,f,h,k=pickle.load(open('gen_2_4.pkl','rb'))
k0=[k[i][0] for i in range(8)]; k1=[k[i][1] for i in range(8)]
lead=[(nm,o,c) for nm,o,c in out if o==0]
print('leading-order equations:')
for nm,o,c in lead: print(' ',nm,':',c)
low_vars=[f[0],h[0]]+k0
eqs0=[sp.numer(sp.together(c)) for nm,o,c in out if o==0]
# equations that involve only lowest coefficients, any order
only_low=[sp.numer(sp.together(c)) for nm,o,c in out if c.free_symbols<=set(low_vars)]
print('number of equations in lowest coefficients only:',len(only_low))
G=sp.groebner(only_low,*reversed(low_vars),order='grevlex')
print('basis size',len(G.exprs))
for b in G.exprs: print('  ',sp.factor(b))
pickle.dump(G.exprs,open('gb_low.pkl','wb'))
