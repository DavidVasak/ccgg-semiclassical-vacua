# === CCGG semiclassical vacua, draft V12 ===
# review/kinsign3.py
# Kinetic signs in the gauge-fixed basis
# Paper:  Sec. 4.4
# Method: As kinsign.py using the symmetric-tetrad basis of ghost_ds.py.
# Run:    python3 kinsign3.py   (from code/review/)
# ============================================================
import sympy as sp, pickle, numpy as np, mpmath as mp, io, contextlib, re
src=open('ds_eigs.py').read().split("g1v=sp.Rational(7,3)")[0]
exec(src)
basis=[]
n=A.shape[0]
for a_ in range(1,4):
    for b_ in range(a_,4):
        v=[0]*n; v[4*a_+b_]=1; v[4*b_+a_]=1; basis.append(v)
for k in range(16,n):
    v=[0]*n; v[k]=1; basis.append(v)
T=np.array(basis,dtype=complex).T
def run(vals,label):
    buf=io.StringIO()
    with contextlib.redirect_stdout(buf): analyse(label,vals)
    txt=buf.getvalue()
    sig=[complex(m.replace('i','j')) for m in re.findall(r'[+-]\d+\.\d+[+-]\d+\.\d+i',txt)]
    uniq=[]
    for s_ in sig:
        if abs(s_)<1e-6: continue
        if not any(abs(s_-u)<2e-3 for u in uniq): uniq.append(s_)
    An,Bn,Cn=[np.array(sp.Matrix(X.subs(vals)).evalf(30).tolist(),dtype=complex) for X in (A,B,C)]
    Hn=complex(sp.N(vals[H]))
    print('==',label)
    for s_ in sorted(uniq,key=lambda z:(z.real,z.imag)):
        if s_.imag<-1e-6: continue
        M=s_**2*An+s_*(Bn-Bn.T+3*Hn*An)+3*Hn*Bn-Cn
        U,S,Vt=np.linalg.svd(M@T)
        k=int(sum(S<1e-3*S[0]))
        ks=[]
        for j in range(k):
            X=T@Vt[-j-1].conj(); X=X/np.linalg.norm(X); Xd=s_*X; ks.append((Xd.conj()@An@Xd).real)
        print('  sigma=%-20s mult %d  kinetic %s'%(np.round(s_,4),k,sorted(set(np.sign(np.round(ks,8)).astype(int).tolist()))))
G1=sp.Rational(7,3); l0=sp.Rational(9,14); Hq=sp.sqrt(l0/3)
run({H:sp.N(Hq,30),cc:sp.N(Hq,30),g1:G1,c1:sp.Rational(3,2),c3:0,lam:l0},'q=0 state, g1=7/3, g3=3 (stable)')
