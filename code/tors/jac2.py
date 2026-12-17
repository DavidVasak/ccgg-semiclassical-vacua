# === CCGG semiclassical vacua, draft V12 ===
# tors/jac2.py
# Rank of the regular-centre conditions, all sectors
# Paper:  Sec. 5.3
# Method: As jac.py for the combined output gen_3_6_*.pkl. Output: gen_all.pkl.
# Run:    python3 jac2.py   (from code/tors/)
# ============================================================
import sympy as sp, pickle
out=[]
for tag in 'ABCD':
    o,f,h,k=pickle.load(open('gen_3_6_%s.pkl'%tag,'rb')); out+=o
tet=('F','G','rho','N')
eqs=[(nm,o,sp.numer(sp.together(c))) for nm,o,c in out if (nm in tet and o<=4) or (nm not in tet and o<=2)]
allv=list(f)+list(h)+[x for ki in k for x in ki]
low=[f[0],h[0]]+[ki[0] for ki in k]
print('equations',len(eqs),'unknowns',len(allv))
def analyse(point,label):
    res=[e.subs(point) for _,_,e in eqs]
    bad=[(nm,o) for (nm,o,_),x in zip(eqs,res) if x!=0]
    print(label,': residual nonzero in',bad[:8])
    J=sp.Matrix([[sp.diff(e,v).subs(point) for v in allv] for _,_,e in eqs])
    ns=J.nullspace()
    P=sp.Matrix([[n_[allv.index(v)] for v in low] for n_ in ns]) if ns else sp.zeros(1,len(low))
    print(label,': nullity',len(ns),' rank of projection on leading data',P.rank())
    if ns:
        R=P.rref()[0]
        for i in range(R.rows):
            if any(R[i,j]!=0 for j in range(R.cols)): print('    tangent direction:',{str(low[j]):R[i,j] for j in range(R.cols) if R[i,j]!=0})
flat={v:0 for v in allv}
analyse(flat,'flat')
kap=sp.Rational(3267,3920)
ds=dict(flat); ds.update({f[0]:-kap/2,f[1]:-kap**2/8,f[2]:-kap**3/16,h[0]:kap/2,h[1]:3*kap**2/8,h[2]:5*kap**3/16})
a=[sp.Rational(33,70),sp.Rational(417087,2744000),sp.Rational(3605451399,43025920000)]
for j in range(3): ds[k[0][j]]=a[j]; ds[k[5][j]]=-a[j]
analyse(ds,'torsionful de Sitter (radial)')
pickle.dump((eqs,allv,low),open('gen_all.pkl','wb'))
