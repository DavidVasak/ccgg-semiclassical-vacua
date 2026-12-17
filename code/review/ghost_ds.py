# === CCGG semiclassical vacua, draft V12 ===
# review/ghost_ds.py
# Energy signs (Krein signatures) of the homogeneous modes
# Paper:  Sec. 4.4, eq. (LY), Table 4
# Method: Y = a^{3/2} X makes the quadratic Lagrangian autonomous, L = Y'AY'/2 + Y'B_aY + YKY/2, with
#         conserved energy E = Y'AY'/2 - YKY/2. For an oscillating mode the averaged energy has the sign of
#         w (w Y^+AY - i Y^+B_aY).
# Run:    python3 ghost_ds.py mod|ccgg|B|q0|all   (from code/review/)
# ============================================================
# energy signs (Krein signatures) of the homogeneous modes on flat, de Sitter, vacuum B and the q = 0 state
# L = a^3 (1/2 X'AX' + X'BX + 1/2 XCX);  Y = a^{3/2} X gives the autonomous L_Y = 1/2 Y'AY' + Y'B_aY + 1/2 YKY
# with conserved energy E = 1/2 Y'AY' - 1/2 YKY. For an oscillating mode Y ~ exp(i w t) phi the averaged energy has the sign of
# w (w phi^+ A phi - i phi^+ B_a phi). Non-oscillating modes: sign of phi^+ A phi (kinetic sign).
import sympy as sp, numpy as np, io, contextlib, re, sys, pickle
src=open('ds_eigs.py').read().split("g1v=sp.Rational(7,3)")[0]; exec(src)
n=A.shape[0]; basis=[]
for a_ in range(1,4):
    for b_ in range(a_,4):
        v=[0]*n; v[4*a_+b_]=1; v[4*b_+a_]=1; basis.append(v)
for k in range(16,n):
    v=[0]*n; v[k]=1; basis.append(v)
T=np.array(basis,dtype=complex).T
def run(vals,label,g1v,g3v,flatm=None):
    buf=io.StringIO()
    with contextlib.redirect_stdout(buf): analyse(label,vals)
    txt=buf.getvalue()
    sig=[complex(m.replace('i','j')) for m in re.findall(r'[+-]\d+\.\d+[+-]\d+\.\d+i',txt)]
    An,Bn,Cn=[np.array(sp.Matrix(X.subs(vals)).evalf(30).tolist(),dtype=complex) for X in (A,B,C)]
    Hn=float(sp.N(vals[H])); Ba=(Bn-Bn.T)/2
    groups=[]
    for s_ in sig:
        if abs(s_)<1e-6: continue
        for g in groups:
            if abs(g[0]-s_)<2e-3: g[1]+=1; break
        else: groups.append([s_,1])
    print('==',label,' H=%.4f'%Hn); rows=[]
    seen=set()
    for s_,mult in sorted(groups,key=lambda g:(round(-(g[0]**2+3*Hn*g[0]).real,4),g[0].imag)):
        m2=-(s_**2+3*Hn*s_)
        if s_.imag<-1e-6: continue
        Mf=lambda z: z**2*An+z*(Bn-Bn.T+3*Hn*An)+3*Hn*Bn-Cn
        from scipy.optimize import minimize
        fz=lambda p: np.log(np.linalg.svd(Mf(p[0]+1j*p[1])@T,compute_uv=False)[-mult if mult>0 else -1]+1e-300)
        if abs(s_.imag)<1e-9:
            from scipy.optimize import minimize_scalar
            r_=minimize_scalar(lambda x: fz([x,0.0]),bounds=(s_.real-2e-3,s_.real+2e-3),method='bounded',options={'xatol':1e-13}); s_=complex(r_.x,0)
        else:
            r_=minimize(fz,[s_.real,s_.imag],method='Nelder-Mead',options={'xatol':1e-12,'fatol':1e-12,'maxiter':4000}); s_=complex(*r_.x)
        m2=-(s_**2+3*Hn*s_)
        M=Mf(s_); U,S,Vt=np.linalg.svd(M@T); k=int(sum(S<1e-7*S[0]))
        ens=[]; kins=[]
        for j in range(max(k,1)):
            X=T@Vt[-j-1].conj(); X=X/np.linalg.norm(X)
            s=s_+1.5*Hn
            kins.append((X.conj()@An@X).real)
            if abs(s.real)<1e-5:
                w=s.imag; ens.append((w*(w*(X.conj()@An@X)-1j*(X.conj()@Ba@X))).real)
        key=(round(m2.real,3),round(m2.imag,3))
        if key in seen: continue
        seen.add(key)
        osc=abs((s_+1.5*Hn).real)<1e-5
        sgnE=sorted(set(np.sign(np.round(ens,9)).astype(int).tolist())) if ens else None
        sgnK=sorted(set(np.sign(np.round(kins,9)).astype(int).tolist()))
        rows.append((m2,mult,k,osc,sgnE,sgnK))
        print('  sigma=%-22s m^2=%-18s mult %d null %d  %s  energy sign %s  kinetic sign %s'%(np.round(s_,4),np.round(m2,4),mult,k,'oscillating' if osc else 'real s',sgnE,sgnK))
    sys.stdout.flush(); return rows
R={}
G1=sp.Rational(7,3); G3=sp.Rational(5,7)
which=sys.argv[1] if len(sys.argv)>1 else 'all'
if which in ('mod','all'):
    R['mod flat']=run({H:0,cc:0,g1:1,c1:sp.Rational(3,2),c3:-2,lam:0},'modified theory, flat (check: ghosts 0+,1a,2b)',1,3)
if which in ('ccgg','all'):
    R['ccgg flat']=run({H:0,cc:0,g1:G1,c1:G3/2,c3:0,lam:0},'CCGG flat, sample couplings',G1,G3)
    for l in (sp.Rational(2,5),sp.Rational(9,20),sp.Rational(1,2)):
        Hq=sp.sqrt(l/3); R['ccgg dS %s'%l]=run({H:sp.N(Hq,30),cc:sp.N(Hq,30),g1:G1,c1:G3/2,c3:0,lam:l},'CCGG torsion-free de Sitter, lambda=%s (window)'%l,G1,G3)
if which in ('B','all'):
    for l in (sp.Integer(0),sp.Rational(1,5),sp.Rational(7,20)):
        kap=(3*(4+G3)**2-64*G1*l)/(48*G1*G3); Hn=sp.sqrt(kap); Hw=-Hn/2+sp.sqrt(Hn**2/4+(4+G3)/(8*G1))
        R['ccgg B %s'%l]=run({H:sp.N(Hn,30),cc:sp.N(Hw,30),g1:G1,c1:G3/2,c3:0,lam:l},'CCGG vacuum B, lambda=%s'%l,G1,G3)
if which in ('q0','all'):
    l0=sp.Rational(9,14); Hq=sp.sqrt(l0/3)
    for g3v in (sp.Integer(2),sp.Integer(3)):
        R['q0 g3=%s'%g3v]=run({H:sp.N(Hq,30),cc:sp.N(Hq,30),g1:G1,c1:g3v/2,c3:0,lam:l0},'q=0 state, g1=7/3, g3=%s (stable window 1<g3<4)'%g3v,G1,g3v)
pickle.dump(R,open('ghost_ds_%s.pkl'%which,'wb'))
