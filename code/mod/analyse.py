# === CCGG semiclassical vacua, draft V12 ===
# mod/analyse.py
# Map of the scan outcomes
# Paper:  Sec. 7.4
# Method: Prints the outcome classes of scan_*.pkl as a table.
# Run:    python3 analyse.py   (from code/mod/)
# ============================================================
import pickle, numpy as np, collections
out={}
for p in (0,1): out.update(pickle.load(open('scan_%d.pkl'%p,'rb')))
ks=sorted(set(k for k,q in out)); qs=sorted(set(q for k,q in out))
cnt=collections.Counter(v[0] if v else 'none' for v in out.values()); print(cnt)
sym={'closes':'C','singular':'S','fail':'x'}
print('rows: k0 from %.2f to %.2f; columns q0 from %.2f to %.2f'%(ks[0],ks[-1],qs[0],qs[-1]))
for k in ks:
    line=''
    for q in qs:
        v=out[(k,q)]
        if v is None: line+='?'; continue
        if v[0]=='ok':
            a1,a2=v[2][0],v[2][1]
            line+={(True,True):'+',(True,False):'/',(False,True):'\\',(False,False):'-'}[(a1>0,a2>0)]
        else: line+=sym[v[0]]
    print('%6.2f %s'%(k,line))
