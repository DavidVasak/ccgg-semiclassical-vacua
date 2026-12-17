# === CCGG semiclassical vacua, draft V12 ===
# bhm/firstlaw0.py
# First law along the branch
# Paper:  Sec. 7.5
# Method: dM = T dS_W along the branch. Output: firstlaw0.pkl.
# Run:    python3 firstlaw0.py   (from code/bhm/)
# ============================================================
# Wald entropy and first law along the lambda=0 hairy branch (modified theory, g1 = 1, Mp = 1)
import sys, pickle, numpy as np; sys.path.insert(0,'../bhm')
from nonlin0 import *
G1=1.0
O=pickle.load(open('obs0.pkl','rb'))     # A, rh, M_geom (fitted), kappa (normalised at infinity), rph, a2h
P={round(p['A'],4):p for f in ('nl_pos.pkl','nl_neg.pkl') for p in pickle.load(open(f,'rb'))}
rows=[]
for A,rh,M,kap,rph,a2h in sorted(O):
    z=P[round(A,4)]['z']; sol,d,ser=solve_out(z)
    a1p=d[2,1]/ser.rho; sig=d[1,0]; R0101=a1p/sig
    S_BH=8*np.pi**2*rh**2; S_W=S_BH*(1-2*G1*R0101)
    Mphys=8*np.pi*M; T=kap/(2*np.pi)
    rows.append((A,rh,Mphys,T,S_BH,S_W,R0101*rh**2))
rows=np.array(rows)
print('   A      r_h     M[Mp]      T        S_BH     S_W     R0101*r_h^2')
for r_ in rows: print('%+.3f %.5f %.5f %.6f %8.4f %9.4f %.5f'%tuple(r_))
# Schwarzschild references at the same r_h: M = 4 pi r_h, T = 1/(4 pi r_h), S_W = 8 pi^2 r_h^2 - 16 pi^2 g1
print('\nfirst law along the branch, central differences:  dM  vs  T dS_W  vs  T dS_BH')
for i in range(1,len(rows)-1):
    dM=rows[i+1,2]-rows[i-1,2]; dSW=rows[i+1,5]-rows[i-1,5]; dSB=rows[i+1,4]-rows[i-1,4]; T=rows[i,3]
    print('A=%+.3f  dM=%+.3e  T dS_W=%+.3e  T dS_BH=%+.3e   ratio dM/(T dS_W)=%.3f'%(rows[i,0],dM,T*dSW,T*dSB,dM/(T*dSW)))
pickle.dump(rows,open('firstlaw0.pkl','wb'))
