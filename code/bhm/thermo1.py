# === CCGG semiclassical vacua, draft V12 ===
# bhm/thermo1.py
# Entropy at equal mass
# Paper:  Sec. 7.5
# Method: Integrated first law; mass maximum chi_f. Output: thermo1.pkl.
# Run:    python3 thermo1.py   (from code/bhm/)
# ============================================================
# fixed-mass entropy difference by thermodynamic integration of the first law along the hairy branch (lambda=0, modified theory)
import pickle, numpy as np
from scipy.interpolate import PchipInterpolator
O=pickle.load(open('obs1.pkl','rb'))
A=np.array([o['A'] for o in O]); M=np.array([o['M'] for o in O]); tau=np.array([o['T']*o['M'] for o in O])   # T*M = T/T_S
# add the bifurcation point
s=(M[A>0][0]-M[A<0][-1])/(A[A>0][0]-A[A<0][-1]); Mb=M[A<0][-1]-A[A<0][-1]*s
A=np.r_[A,0.0]; M=np.r_[M,Mb]; tau=np.r_[tau,1.0]; o=np.argsort(A); A,M,tau=A[o],M[o],tau[o]
Mi=PchipInterpolator(A,M); ti=PchipInterpolator(A,tau); dM=Mi.derivative()
def dS(a):
    xs=np.linspace(0,a,400); beta_h=Mi(xs)/ti(xs); return np.trapezoid((beta_h-Mi(xs))*dM(xs),xs)
print('M_b = %.5f Mp, r_b = %.5f'%(Mb,Mb/(4*np.pi)))
iA=np.argmax(M); print('mass maximum on the branch at A = %.4f, M = %.5f Mp (M/M_b - 1 = %.2e)'%(A[iA],M[iA],M[iA]/Mb-1))
from scipy.optimize import minimize_scalar
r=minimize_scalar(lambda a:-Mi(a),bounds=(-0.1,0.0),method='bounded'); print('refined: A_f = %.4f, M_max/M_b - 1 = %.3e'%(r.x,Mi(r.x)/Mb-1))
out=[]
for a in A:
    out.append((a,Mi(a)/Mb,ti(a)-1,dS(a)))
    print('A=%+.4f  M/M_b=%.6f  T/T_S-1=%+.2e  S_hairy - S_Schw(M) = %+.3e'%out[-1])
pickle.dump(dict(Mb=Mb,Af=r.x,Mmax=float(Mi(r.x)),rows=out),open('thermo1.pkl','wb'))
