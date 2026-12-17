# === CCGG semiclassical vacua, draft V12 ===
# evol/b6_cases.py
# Anisotropic decay runs with tensor torsion
# Paper:  Sec. 4.2-4.3
# Method: Cases of bianchi6_run. Output: b6_res.pkl.
# Run:    python3 b6_cases.py   (from code/evol/)
# ============================================================
import sys; sys.path.insert(0,'../evol')
from bianchi6_run import *
res={}
e=1e-3
cases=[('window: spin-2 rotation torsion',7/3,-0.5,[1,1,0,0,e,-2*e],[0,0,0,0,0,0],120,2),
       ('window: generic small data',7/3,-0.5,[1,1,e,-0.5*e,0.7*e,-0.3*e],[0.5*e,-0.2*e,0,0,0,0],120,2),
       ('sample: isotropic seed + small anisotropy',7/3,5/7,[1,1,1e-3+1e-6,1e-3-2e-6,0,0],[2.6e-3,2.6e-3,0,0,0,0],60,2),
       ('sample: spin-2 rotation torsion',7/3,5/7,[1,1,0,0,e,-2*e],[0,0,0,0,0,0],60,2)]
for lab,G1,G3,q0,qd0,tm,idx in cases:
    sol,cf=run(G1,G3,0,q0,qd0,tm,idx)
    tt=np.linspace(0,sol.t[-1],3000); Y=sol.sol(tt)
    H1=Y[6]/Y[0]; H3=Y[7]/Y[1]; U1=Y[2]/Y[0]; U3=Y[3]/Y[1]; W1=Y[4]/Y[0]; W3=Y[5]/Y[1]
    c=max(abs(cf(Y[:,i])) for i in range(0,3000,30))
    print('%-42s end t=%6.1f st %d | H1=%9.4f H3=%9.4f Hw1=%8.4f Hw3=%8.4f W1=%8.4f W3=%8.4f | cons %.0e'%(lab,sol.t[-1],sol.status,H1[-1],H3[-1],U1[-1],U3[-1],W1[-1],W3[-1],c))
    res[lab]=(tt,H1,H3,U1,U3,W1,W3)
pickle.dump(res,open('b6_res.pkl','wb'))
