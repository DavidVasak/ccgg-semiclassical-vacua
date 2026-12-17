# === CCGG semiclassical vacua, draft V12 ===
# review/kinsign2.py
# Kinetic signs, extended
# Paper:  Sec. 4.4
# Method: As kinsign.py with all multiplets and several backgrounds.
# Run:    python3 kinsign2.py   (from code/review/)
# ============================================================
# sign of the kinetic energy X^dag A X of each mode (eigenvector of M(sigma)), as ghost diagnostic
import sympy as sp, pickle, numpy as np, mpmath as mp
A,B,C,lin=pickle.load(open('ds_quad.pkl','rb'))
H,cc,g1,c1,c3,lam=sp.symbols('H cc g1 c1 c3 lambda'); n=A.shape[0]
basis=[]
for a_ in range(1,4):
    for b_ in range(a_,4):
        v=[0]*n; v[4*a_+b_]=1; v[4*b_+a_]=1; basis.append(v)
for k in range(16,n):
    v=[0]*n; v[k]=1; basis.append(v)
T=np.array(basis,dtype=complex).T
def signs(vals,sigmas,label):
    An,Bn,Cn=[np.array(sp.Matrix(X.subs(vals)).evalf(30).tolist(),dtype=complex) for X in (A,B,C)]
    Hn=complex(sp.N(vals[H]))
    print('==',label)
    for nm,s in sigmas:
        M=s**2*An+s*(Bn-Bn.T+3*Hn*An)+3*Hn*Bn-Cn
        U,S,Vt=np.linalg.svd(M@T)
        mult={'0':1,'1':3,'2':5}[nm[0]]
        null=[Vt[-k-1].conj() for k in range(mult)]
        ks=[]
        for v in null:
            X=T@v; X=X/np.linalg.norm(X); Xd=s*X
            ks.append((Xd.conj()@An@Xd).real)
        print('  %-8s sigma=%-22s mult %d  kinetic signs %s'%(nm,np.round(s,4),len(null),sorted(np.sign(np.round(ks,10)).astype(int).tolist())))
# validation: modified theory flat, g1=1, g3=3, c3=-2: masses 4,1/3,2/3,1/4,1/4,1/6 for 0-,0+,1a,1b,2a,2b
# vacuum B, sample couplings
G1,G3=mp.mpf(7)/3,mp.mpf(5)/7
qa=192*G1**2*G3; qb=-4*G1*(48+72*G3+15*G3**2); qc=3*G3*(4+G3)**2
x2=(-qb-mp.sqrt(qb**2-4*qa*qc))/(2*qa); c=mp.sqrt(x2); Hb=(4+G3-8*G1*c**2)/(8*G1*c)
valsB={H:sp.Float(Hb,30),cc:sp.Float(c,30),g1:sp.Rational(7,3),c1:sp.Rational(5,14),c3:0,lam:0}
sigB=[('0+',-1.3810),('0+',-1.3578),('0-',-1.3694+0.4790j),('1(a)',-1.3694+0.2140j),('1(b)',-1.8258),('1(b)',-0.9129),('2(a)',-1.7428),('2(a)',-0.9959),('2(b)',-1.9577),('2(b)',-0.7811)]
signs(valsB,sigB,'vacuum B, sample couplings')

# q=0 state at g1=7/3, g3=3 (stable): exponents computed fresh
import sys
sys.argv=['x']
src=open('ds_eigs.py').read().split("g1v=sp.Rational(7,3)")[0]
