# === CCGG semiclassical vacua, draft V12 ===
# ghost/ghost_runs.py
# Nonlinear evolution of B with the spin-1 ghost excited
# Paper:  Sec. 4.4 (basin of B)
# Method: Perturbs B along the ghost multiplet, ghost plus positive-energy singlet, or randomly, with
#         growing amplitude.
# Run:    python3 ghost_runs.py lam ghost|ghost+pos|random seed T eps1,eps2,...   (from code/ghost/)
# ============================================================
import numpy as np, sys, pickle, time
from evolve import Run
from spec import Bstate
g1=7/3; g3=5/7; lam=float(sys.argv[1]); which=sys.argv[2] if len(sys.argv)>2 else 'ghost'
H,Hw=Bstate(g1,g3,lam); R=Run(g1,g3,lam,H,Hw)
osc=[w for w in R.w if abs(w.imag)>1e-3 and w.imag>0]
print('lam=%g H=%.4f Hw=%.4f oscillating sigma:'%(lam,H,Hw),np.round(sorted(set(np.round(osc,4)),key=lambda z:z.imag),4))
def unit(v):
    v=np.real(v); return v/np.max(np.abs(v[:30]))
rng=np.random.default_rng(int(sys.argv[3]) if len(sys.argv)>3 else 0)
def pert(kind):
    if kind=='ghost':      # spin-1 multiplet with negative energy, sigma = -3H/2 + i w, lowest w
        s=sorted(osc,key=lambda z:z.imag); s=[z for z in s if abs(z.real+1.5*H)<1e-3]; V=R.modes(s[0])
        c=rng.normal(size=V.shape[1])+1j*rng.normal(size=V.shape[1]); return unit(V@c)
    if kind=='ghost+pos':  # ghost plus the positive-energy oscillating singlet
        s=sorted([z for z in osc if abs(z.real+1.5*H)<1e-3],key=lambda z:z.imag)
        Vg=R.modes(s[0]); Vp=R.modes(s[-1])
        cg=rng.normal(size=Vg.shape[1])+1j*rng.normal(size=Vg.shape[1]); cp=rng.normal()+1j*rng.normal()
        return unit(unit(Vg@cg)+unit(Vp[:,0]*cp))
    if kind=='random':     # random constraint-tangent perturbation of all physical directions
        return unit(R.Ker@rng.normal(size=R.Ker.shape[1]))
T=float(sys.argv[4]) if len(sys.argv)>4 else 40.0
res=[]
EPS=[float(x) for x in sys.argv[5].split(",")] if len(sys.argv)>5 else [0.01,0.03,0.1,0.2,0.3,0.5,0.7,1.0,1.5,2.0]
for eps in EPS:
    v=pert(which); Z,cerr=R.project(R.Z0+eps*np.r_[v[:30],v[30:]])
    d0=R.diag(Z); t0=time.time()
    if not np.isfinite(d0['dH']):                       # homogeneous slices not spacelike: invalid initial data, skip
        print('eps=%-5g invalid initial data (slices not spacelike), skipped'%eps,flush=True); res.append((eps,d0,d0,False,0.0,'invalid')); continue
    sol=R.evolve(Z,T,wall=float(sys.argv[6]) if len(sys.argv)>6 else 120.0)
    dE=R.diag(sol.y[:,-1])
    ok = sol.status==0 and max(abs(dE['dH']),abs(dE['sh2']),abs(dE['dSS']),abs(dE['dRR'])/max(1,abs(R.sc0['RR'])))<1e-5
    print('eps=%-5g start: dH=%+.2e sh2=%.2e dSS=%+.2e dRR=%+.2e cons=%.0e | end t=%.1f: dH=%+.1e sh2=%.1e dSS=%+.1e dRR=%+.1e cons=%.0e  -> %s (%.0fs)'%(
        eps,d0['dH'],d0['sh2'],d0['dSS'],d0['dRR'],cerr,sol.t[-1],dE['dH'],dE['sh2'],dE['dSS'],dE['dRR'],dE['cons'],'back to B' if ok else 'LEAVES B ('+sol.why+')',time.time()-t0),flush=True)
    res.append((eps,d0,dE,ok,sol.t[-1],sol.why))
    if not ok and eps>0.3: break
pickle.dump(res,open('gr_%s_%g_s%s.pkl'%(which,lam,sys.argv[3] if len(sys.argv)>3 else '0'),'wb'))
