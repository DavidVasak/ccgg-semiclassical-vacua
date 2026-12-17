# === CCGG semiclassical vacua, draft V12 ===
# review/ds_lamb.py
# Spectrum of torsion-free de Sitter at given lambda
# Paper:  Sec. 4.3
# Method: Command-line wrapper of ds_eigs for a list of rational lambda.
# Run:    python3 ds_lamb.py 2/5 9/20 ...   (from code/review/)
# ============================================================
import sys; src=open('ds_eigs.py').read().split("g1v=sp.Rational(7,3)")[0]; exec(src)
g1v=sp.Rational(7,3); g3v=sp.Rational(5,7)
for L in sys.argv[1:]:
    Lr=sp.Rational(L); Hq=mp.sqrt(mp.mpf(Lr.p)/Lr.q/3)
    analyse('torsion-free dS lambda=%s H=%.5f 2H^2=%.5f'%(L,float(Hq),2*float(Hq)**2),{H:Hq,cc:Hq,g1:g1v,c1:g3v/2,c3:0,lam:Lr})
