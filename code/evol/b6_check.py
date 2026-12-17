# === CCGG semiclassical vacua, draft V12 ===
# evol/b6_check.py
# Late-time rates of the anisotropic runs
# Paper:  Sec. 4.2
# Method: Evaluates the rates at the end of b6 runs.
# Run:    python3 b6_check.py   (from code/evol/)
# ============================================================
import sys; sys.path.insert(0,'../evol')
from bianchi6_run import *
for lab,G3,q0,qd0,tm in (('window',-0.5,[1,1,0,0,1e-3,-2e-3],[0,0,0,0,0,0],120),('sample, boost tensor torsion',5/7,[1,1,1e-3,-2e-3,0,0],[0,0,0,0,0,0],60),('sample, shear',5/7,[1,1,0,0,0,0],[1e-3,-2e-3,0,0,0,0],60)):
    sol,cf=run(7/3,G3,0,q0,qd0,tm,2)
    T=sol.t[-1]
    for tt in (T-20,T-10,T-1):
        if tt<0: continue
        Y=sol.sol(tt); vol=Y[0]**2*Y[1]
        r=[Y[6]/Y[0],Y[7]/Y[1],Y[2]/Y[0],Y[3]/Y[1],Y[4]/Y[0],Y[5]/Y[1]]
        print('%-30s t=%6.1f rates H1,H3,U1,U3,W1,W3 = %s  rel.constraint %.1e'%(lab,tt,np.round(r,5),abs(cf(Y))/vol))
