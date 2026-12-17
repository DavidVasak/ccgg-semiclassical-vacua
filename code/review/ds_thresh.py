# === CCGG semiclassical vacua, draft V12 ===
# review/ds_thresh.py
# Thresholds of the multiplet masses on de Sitter
# Paper:  Sec. 4.3, Table 11 (lambda_2, lambda_1a, lambda_1b)
# Method: Effective masses m^2 = -(sigma^2 + 3 H sigma) of each multiplet as functions of lambda; zero
#         crossings.
# Run:    python3 ds_thresh.py   (from code/review/)
# ============================================================
# zero crossings of the multiplet masses on torsion-free de Sitter (sample couplings): m^2(lambda) from exponent pairs
import sys, io, contextlib; src=open('ds_eigs.py').read().split("g1v=sp.Rational(7,3)")[0]; exec(src)
import numpy as np
g1v=sp.Rational(7,3); g3v=sp.Rational(5,7)
def spectrum(L):
    Lr=sp.nsimplify(L,rational=True); Hq=mp.sqrt(mp.mpf(Lr.p)/Lr.q/3); buf=io.StringIO()
    with contextlib.redirect_stdout(buf): analyse('x',{H:Hq,cc:Hq,g1:g1v,c1:g3v/2,c3:0,lam:Lr})
    Hn=float(Hq); ms=set()
    for line in buf.getvalue().splitlines():
        if 'block' not in line: continue
        zs=[complex(t.replace('i','j')) for t in line.split('exponents:')[1].split()]
        used=[False]*len(zs)
        for i in range(len(zs)):
            for j in range(i+1,len(zs)):
                if not used[i] and not used[j] and abs(zs[i]+zs[j]+3*Hn)<3e-4 and not (abs(zs[i])<1e-9 or abs(zs[j])<1e-9):
                    used[i]=used[j]=True; ms.add(round((zs[i]*zs[j]).real,3))
    return Hn,sorted(ms)
for L in (0.001,0.1,0.2,0.25,0.3,0.35,0.3788,0.45,0.55,0.6):
    Hn,ms=spectrum(L); print('lambda=%.4f H^2=%.5f  m^2: %s'%(L,Hn**2,ms),flush=True)
