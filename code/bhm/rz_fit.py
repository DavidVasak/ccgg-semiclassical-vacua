# === CCGG semiclassical vacua, draft V12 ===
# bhm/rz_fit.py
# Global least-squares RZ coefficients
# Paper:  Sec. 8, Table 10
# Method: Fits with one to three terms, a2 >= -0.95. Output: rz_fit.pkl.
# Run:    python3 rz_fit.py   (from code/bhm/)
# ============================================================
# global least-squares RZ coefficients (cf. Kocherlakota & Rezzolla 2020) and accuracy of the truncated metric
import pickle, numpy as np
from scipy.optimize import least_squares, minimize_scalar
from rz_map import P, background, rz_funcs, cf
x=np.concatenate([np.linspace(2e-4,0.9,300),np.linspace(0.9,0.999,60)])
res=[]
for p in P:
    rh,M,NB,d,ser,sinf=background(p); eps,At,Bt=rz_funcs(rh,M,NB,x); r=rh/(1-x); N2ex,Bex=NB(r)
    def N2of(ac): return x*(1-eps*(1-x)-eps*(1-x)**2+cf(ac,x)*(1-x)**3)
    def Bof(bc): return 1+cf(bc,x)*(1-x)**2
    row=dict(A=p['A'],rh=rh,M=M,eps=eps)
    for n in (1,2,3):
        a0=np.r_[At[0],np.zeros(n-1)]; b0=np.r_[Bt[0],np.zeros(n-1)]
        fa=least_squares(lambda c: N2of(c)-N2ex,a0,bounds=([-np.inf]+[-0.95]*(n-1),[np.inf]*n)) if n>1 else least_squares(lambda c: N2of(c)-N2ex,a0)
        fb=least_squares(lambda c: Bof(c)-Bex,b0)
        ea=np.max(np.abs(N2of(fa.x)-N2ex)); eb=np.max(np.abs(Bof(fb.x)-Bex))
        f=lambda rr: rr/np.sqrt(np.interp(1-rh/rr,x,N2of(fa.x)))
        bc=minimize_scalar(f,bounds=(1.05*rh,4*rh),method='bounded',options={'xatol':1e-10}).fun
        row['n%d'%n]=dict(a=fa.x,b=fb.x,errN2=ea,errB=eb,delta=bc/(3*np.sqrt(3)*M)-1)
    fex=lambda rr: rr/np.sqrt(NB(rr)[0][0]); row['delta']=minimize_scalar(fex,bounds=(1.05*rh,4*rh),method='bounded',options={'xatol':1e-10}).fun/(3*np.sqrt(3)*M)-1
    res.append(row)
    print('A=%+.4f eps=%+.5f delta=%+.4f | n1 a1=%+.4f b1=%+.4f err %.0e/%.0e d=%+.4f | n2 a=%s b=%s err %.0e/%.0e d=%+.4f | n3 err %.0e/%.0e'%(
        p['A'],eps,row['delta'],row['n1']['a'][0],row['n1']['b'][0],row['n1']['errN2'],row['n1']['errB'],row['n1']['delta'],
        np.round(row['n2']['a'],4),np.round(row['n2']['b'],4),row['n2']['errN2'],row['n2']['errB'],row['n2']['delta'],row['n3']['errN2'],row['n3']['errB']),flush=True)
pickle.dump(res,open('rz_fit.pkl','wb'))
