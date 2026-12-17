# === CCGG semiclassical vacua, draft V12 ===
# figures11/fig_bhB.py
# Black holes inside vacuum B: the branch, its growing radial mode and the near-zone hair
# Paper:  Sec. 5.5 (the black hole inside vacuum B), Fig. bhB
# Task:   V11-T5 (notes/T5_bhB.md)
# Method: Matplotlib. (a) lambda against the hair rapidity scale chi r_h along the branch of static black holes with
#         the torsion of B (../bh/bhB_finite.py: profiles bhB_prof_*.pkl and adaptive branches bhB_br_*.pkl, every
#         point converged to |R|_2 < 1e-6), g1 = 7/3, g3 = 10, r_h = 0.1 and 0.05 Mp^-1. (b) The growing radial mode
#         x = Omega/kappa_h on these backgrounds (../bh/bhB_modes.py, files bhB_mtrack_*.pkl), real part and imaginary
#         part, with the small-hole limit of Schwarzschild (mode C1 at g3 = 10) at chi = 0. (c) Near-zone profiles at
#         chi r_h = -0.40 against r/r_h for both radii: boost connection a2 r_h and the lapse sigma - 1.
# Run:    python3 fig_bhB.py [OUT]   (from code/figures11/; default OUT = ../../paper/fig_bhB.pdf)
import sys, os, glob, pickle, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, '../_tools'); import figstyle; figstyle.apply()
sys.path.insert(0, '../bh'); sys.path.insert(0, '../tdep'); sys.path.insert(0, '../sds')
out = sys.argv[1] if len(sys.argv) > 1 else '../../paper/fig_bhB.pdf'
G1, G3 = 7/3, 10.0
D = '../bh/'
CASES = [(0.1, '#b22222', '-'), (0.05, '#1f5fa8', '--')]


def branch(rh):
    pts = []
    for fn in glob.glob(D + 'bhB_prof_g10_rh%s_*.pkl' % rh) + glob.glob(D + 'bhB_br_g10_rh%s_*.pkl' % rh):
        P = pickle.load(open(fn, 'rb'))
        if abs(P.get('G3', 10.0) - G3) > 1e-9 or abs(P['rh'] - rh) > 1e-12: continue
        pts += [(e['chi']*rh, e['lam']) for e in P.get('prof', []) if e['R2'] < 3e-5 and abs(e.get('g3', G3) - G3) < 1e-9 and abs(e.get('g1', G1) - G1) < 1e-9]
    pts = sorted(set((round(c, 6), l) for c, l in pts))
    return np.array(pts)


def modes(rh):
    pts = []
    for fn in glob.glob(D + 'bhB_mtrack_g10_rh%s_*.pkl' % rh):
        pts += [(p['chi']*p['rh'], p['x']) for p in pickle.load(open(fn, 'rb'))['track'] if p['res'] < 1e-8 and p['depth'] < 1e-3]
    pts = sorted(pts, key=lambda q: q[0])
    return np.array([q[0] for q in pts]), np.array([q[1] for q in pts])


fig = plt.figure(figsize=(6.2, 5.6))
a = fig.add_subplot(2, 2, 1); b = fig.add_subplot(2, 2, 2); c = fig.add_subplot(2, 1, 2)
lamc = 3*(4 + G3)/(16*G1)
for rh, col, ls in CASES:
    B = branch(rh)
    if len(B): a.plot(B[:, 0], B[:, 1], ls, color=col, label=r'$r_h = %g\,M_{\mathrm{p}}^{-1}$' % rh)
    cx, x = modes(rh)
    if len(cx):
        b.plot(cx, x.real, ls, color=col); b.plot(cx, x.imag, ls, color=col, lw=0.8, alpha=0.6)
a.axhline(lamc, color='0.6', lw=0.5, ls=':'); a.text(-0.35, lamc - 0.06, r'$\lambda_c$', fontsize=8, color='0.4')
a.set_xlabel(r'$\chi\, r_h$'); a.set_ylabel(r'$\lambda/M_{\mathrm{p}}^2$'); a.legend(loc='upper left', bbox_to_anchor=(0.0, 0.9))
xC1 = 0.7347 + 0.5029j                                    # small-hole limit of Schwarzschild, g3 = 10 (smallhole_modes.py)
b.plot([0], [xC1.real], 'o', ms=3.2, mfc='none', mec='0.3', mew=0.6); b.plot([0], [xC1.imag], 'o', ms=3.2, mfc='none', mec='0.3', mew=0.6)
b.text(-1.35, 0.86, r'$\mathrm{Re}\,\Omega/\kappa_h$', fontsize=8); b.text(-1.35, 0.62, r'$\mathrm{Im}\,\Omega/\kappa_h$', fontsize=8)
b.set_xlabel(r'$\chi\, r_h$'); b.set_ylim(0.45, 0.95)
# near-zone profiles at chi r_h = -0.40
try:
    from bhB_modes import BGnum, converged
    for (rh, col, ls), (fn, chi) in zip(CASES, (('bhB_prof_g10_rh0.1_lamdn2.pkl', -4.00426), ('bhB_prof_g10_rh0.05_lamdn.pkl', -8.0))):
        Dd, L = converged(D + fn); e = min(L, key=lambda e: abs(e['chi'] - chi)); bg = BGnum(Dd, e)
        u = np.linspace(1.0, 8.0, 300); S = np.array([bg.state(q*rh) for q in u])
        c.plot(u, S[:, 5]*rh, ls, color=col, label=r'$a_2 r_h$, $r_h = %g$' % rh)
        c.plot(u, S[:, 2] - 1, ls, color=col, lw=0.8, alpha=0.6, label=r'$\sigma - 1$, $r_h = %g$' % rh)
except Exception as ex:
    print('profiles skipped:', ex)
c.axhline(0, color='0.6', lw=0.5); c.set_xlabel(r'$r/r_h$'); c.legend(ncol=2, loc='lower right')
for ax, t in ((a, '(a)'), (b, '(b)'), (c, '(c)')):
    ax.text(0.02, 0.96, t, transform=ax.transAxes, fontsize=9, va='top')
fig.tight_layout(); fig.savefig(out, bbox_inches='tight'); plt.close(fig); print('written', out)
