# === CCGG semiclassical vacua, draft V12 ===
# review/ds_scan.py
# Stability scan of the torsionful vacua
# Paper:  Sec. 4.3, Fig. 10
# Method: Runs ds_eigs on vacuum B over a grid of couplings and lambda.
# Run:    python3 ds_scan.py   (from code/review/)
# ============================================================
import sympy as sp, mpmath as mp, time
src=open('ds_eigs.py').read().split("g1v=sp.Rational(7,3)")[0]
exec(src)
def tors(G1,G3,L):
    G1,G3,L=mp.mpf(G1),mp.mpf(G3),mp.mpf(L)
    kap=(3*(4+G3)**2-64*G1*L)/(48*G1*G3)
    if kap<=0: return []
    Hb=mp.sqrt(kap); out=[]
    for s in (1,-1):
        c=(-8*G1*Hb+s*mp.sqrt(64*G1**2*Hb**2+32*G1*(4+G3)))/(16*G1)
        out.append((Hb,c))
    return out
cases=[]
for (G1,G3) in [(sp.Rational(7,3),sp.Rational(3,2)),(sp.Rational(7,3),3),(1,3),(2,sp.Rational(1,2)),(-1,-5)]:
    for (lname,L) in [('lambda=0',0),('lambda=lambda0',sp.Rational(3,2)/G1)]:
        for (Hb,c) in tors(G1,G3,L):
            cases.append(('g1=%s g3=%s %s torsionful c=%.4f H=%.4f'%(G1,G3,lname,float(c),float(Hb)),{H:Hb,cc:c,g1:G1,c1:sp.Rational(1,2)*G3,c3:0,lam:L}))
    L0=sp.Rational(3,2)/G1
    if L0>0:
        Hq=mp.sqrt(mp.mpf(3)/(2*mp.mpf(G1))/3)
        cases.append(('g1=%s g3=%s q=0 de Sitter H=%.4f'%(G1,G3,float(Hq)),{H:Hq,cc:Hq,g1:G1,c1:sp.Rational(1,2)*G3,c3:0,lam:L0}))
for name,vals in cases:
    t=time.time(); analyse(name,vals); print('   (%.0fs)'%(time.time()-t)); sys.stdout.flush()
