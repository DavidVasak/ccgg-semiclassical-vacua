# === CCGG semiclassical vacua, draft V12 ===
# tors/jac.py
# Rank of the linearised regular-centre conditions
# Paper:  Sec. 5.3 (count of free parameters)
# Method: Jacobian rank of the series conditions with respect to the free coefficients, giving the dimension
#         of the family.
# Run:    python3 jac.py   (from code/tors/)
# ============================================================
import sympy as sp, pickle, sys
fn=sys.argv[1]
out,f,h,k=pickle.load(open(fn,'rb'))
M=len(f)
allv=list(f)+list(h)+[x for ki in k for x in ki]
def nullity(point,maxo,nv):
    vars_=list(f[:nv+1])+list(h[:nv+1])+[ki[j] for ki in k for j in range(nv+1)]
    eqs=[sp.numer(sp.together(c)) for nm,o,c in out if o<=maxo]
    J=sp.Matrix([[sp.diff(e,v).subs(point) for v in allv] for e in eqs])
    res=[e.subs(point) for e in eqs]
    assert all(x==0 for x in res), 'point is not a solution'
    ns=J.nullspace()
    # project nullspace on the low-order variables
    idx=[allv.index(v) for v in vars_ if v in allv]
    P=sp.Matrix([[n_[i] for i in idx] for n_ in ns]) if ns else sp.zeros(0,len(idx))
    return len(ns), P.rank() if ns else 0
flat={v:0 for v in allv}
for maxo in (0,2,4):
    try:
        tot,low=nullity(flat,maxo,0); print('flat: orders<=%d: nullity %d, of which in lowest coefficients %d'%(maxo,tot,low))
    except AssertionError as e: print(e)
