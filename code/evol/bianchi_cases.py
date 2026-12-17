# === CCGG semiclassical vacua, draft V12 ===
# evol/bianchi_cases.py
# Anisotropic decay runs
# Paper:  Sec. 4.2-4.3 (end states, vacuum C of the status report)
# Method: Cases of bianchi_run. Output: bianchi_res.pkl.
# Run:    python3 bianchi_cases.py   (from code/evol/)
# ============================================================
import sys; sys.path.insert(0,'../evol')
from bianchi_run import *
res={}
cases=[('window g3=-1/2, tensor torsion',7/3,-0.5,[1,1,1e-3,-2e-3],[0,0,0,0],200,2),
       ('sample g3=5/7, tensor torsion',7/3,5/7,[1,1,1e-3,-2e-3],[0,0,0,0],80,2),
       ('sample g3=5/7, shear',7/3,5/7,[1,1,0,0],[1e-3,-2e-3,0,0],80,2)]
for lab,G1,G3,q0,qd0,tm,idx in cases:
    sol,cf=run(G1,G3,0,q0,qd0,tm,idx)
    tt=np.linspace(0,sol.t[-1],3000); Y=sol.sol(tt)
    H1=Y[4]/Y[0]; H3=Y[5]/Y[1]; W1=Y[2]/Y[0]; W3=Y[3]/Y[1]
    c=max(abs(cf(Y[:,i])) for i in range(0,3000,30))
    print('%s: end t=%.1f status %d | H1=%.4f H3=%.4f Hw1=%.4f Hw3=%.4f | max constraint %.1e'%(lab,sol.t[-1],sol.status,H1[-1],H3[-1],W1[-1],W3[-1],c))
    res[lab]=(tt,H1,H3,W1,W3)
pickle.dump(res,open('bianchi_res.pkl','wb'))
