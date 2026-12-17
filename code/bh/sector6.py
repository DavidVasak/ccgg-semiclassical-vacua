# === CCGG semiclassical vacua, draft V12 ===
# bh/sector6.py
# Parity-even sector {F, G, w1, w2, w3, w5}
# Paper:  Sec. 5.4 (item 3)
# Method: Output: sector6_eqs.pkl.
# Run:    python3 sector6.py   (from code/bh/)
# ============================================================
import sympy as sp, pickle, time
r=sp.Symbol('r'); g1,c1,c2,c3,Mp,lam=sp.symbols('g1 c1 c2 c3 Mp lambda')
EL=pickle.load(open('../mod/static_EL_c3.pkl','rb'))
F,G=sp.Function('F')(r),sp.Function('G')(r)
w=[sp.Function('w%d'%i)(r) for i in range(1,9)]
par={c2:0,c3:0,c1:sp.Rational(5,14),g1:sp.Rational(7,3),Mp:1,lam:0}
sub={w[3]:0,w[5]:0,w[6]:0,w[7]:0}
out={}
funcs=[F,G,w[0],w[1],w[2],w[4]]
for k in ('F','N','G','rho','w1','w2','w3','w5'):
    e2=sp.simplify(sp.together(EL[k].subs(par).subs(sub).doit()))
    num=sp.numer(sp.together(e2))
    out[k]=num
    ords={str(f.func):max([0]+[d.derivative_count for d in num.atoms(sp.Derivative) if d.expr==f]) for f in funcs}
    print(k,ords,'ops',sp.count_ops(num),flush=True)
pickle.dump(out,open('sector6_eqs.pkl','wb'))
