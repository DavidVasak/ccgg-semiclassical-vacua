# === CCGG semiclassical vacua, draft V12 ===
# figures11/fig_g3scan.py
# Growing radial modes of small black holes against the torsion coupling g3 (small-hole limit r_h << sqrt(g1)/Mp)
# Paper:  Sec. 5.5, Fig. g3scan
# Method: Matplotlib. Curves: the modes of the small-hole limit system (../sds/smallhole_limit.mpl), followed in g3
#         by ../sds/smallhole_modes.py and, near Omega = 0, by ../sds/smallhole_static.py (far-start outgoing
#         solutions; tags slowf, ex1f-ex3f, ex4, ex4d, ex5, ex5d) (files ../sds/sh_track_<tag>.pkl; every point a zero
#         of the matching determinant, residual dip below 1e-3 of the background). Real rates solid, complex pairs
#         dashed (real part in panel a, imaginary part in panel b). Diamonds: couplings at which a real rate crosses
#         zero, from the static limit (smallhole_static.py): filled, the exact modes g3 = 4/((n+2)^2 - 2); open, the
#         zeros of the coefficient c_a. Points: the confirmed real rates of the earlier finite-size runs
#         (../sds/g3_scan.py, g3_refine.py; g1 = 7/3, r_h = 0.08 Mp^-1, 0.04 for g3 >= 3.5, lambda in the middle of
#         the stable de Sitter window) and the complex pair at finite size (mode_track.py, r_h = 0.08).
# Run:    python3 fig_g3scan.py [OUT]   (from code/figures11/; default OUT = ../../paper/fig_g3scan.pdf)
import sys, pickle, os, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'serif','font.serif':['Latin Modern Roman','DejaVu Serif'],'mathtext.fontset':'cm',
                     'font.size':10,'axes.linewidth':0.6})
import sys as _sys; _sys.path.insert(0, '../_tools'); import figstyle; figstyle.apply()   # one style for all figures
out = sys.argv[1] if len(sys.argv) > 1 else '../../paper/fig_g3scan.pdf'
D = '../sds/'
def trk(tag):
    fn = D + 'sh_track_%s.pkl' % tag
    if not os.path.exists(fn): return np.array([]), np.array([], complex)
    t = [p for p in pickle.load(open(fn, 'rb')) if p['depth'] < 1e-3 or p['ok']]
    if tag == 'slow':      # below Re x ~ 0.008 the inward integration (length <= 3000 r_h) fails; points dropped
        t = [p for p in t if p['g3'] <= 3.725]
    if tag in ('ex1', 'ex2', 'ex3'):   # same limit of smallhole_modes.py; replaced by the far-start tracks ex1f-ex3f
        t = [p for p in t if p['x'].real >= 0.01]
    t = sorted(t, key=lambda p: p['g3'])
    return np.array([p['g3'] for p in t]), np.array([p['x'] for p in t])
# branches: (tracks, colour)
BR = [(['upd', 'up', 'cxd', 'cx', 'cxl'], '#b22222'),          # upper fast mode -> first complex pair (g3 > 2.93)
      (['lod', 'lo'], '#e08a00'),                               # lower fast mode, Omega = 0 at g3 = 2 exactly
      (['mid', 'slowd', 'slow', 'slowf', 'c2d'], '#1f5fa8')]    # middle and slow modes, second complex pair (g3 < 2.49)
EXTRA = [os.path.basename(f)[9:-4] for f in sorted(__import__('glob').glob(D + 'sh_track_ex*.pkl'))]
BR += [([t], '#6a3d9a') for t in EXTRA]                         # further real branches at small g3
fig, (a, b) = plt.subplots(2, 1, figsize=(5.6, 5.0), sharex=True, gridspec_kw={'height_ratios': [2.2, 1]})
for tags, col in BR:
    for t in tags:
        g, x = trk(t)
        if len(g) == 0: continue
        re, im = x.real, np.abs(x.imag); cpx = im > 1e-6
        for mask, ls in [(~cpx, '-'), (cpx, '--')]:
            gg = np.where(mask, g, np.nan)
            a.plot(gg, np.where(mask, re, np.nan), ls, color=col, lw=1.1)
            if ls == '--': b.plot(gg, np.where(mask, im, np.nan), ls, color=col, lw=1.1)
# finite-size points (r_h = 0.08 Mp^-1, lambda mid-window, g1 = 7/3)
fs = [(0.2,0.6406),(0.2,0.9126),(0.2,1.5225),(0.2,1.7647),(0.2,2.4496),(0.4,0.8619),(0.4,1.5189),(0.4,2.4925),
      (0.6,1.0895),(0.6,2.0840),(5/7,0.9243),(5/7,1.9294),(1.0,0.6311),(1.0,1.6596),(1.4,0.3592),(1.4,1.4168),
      (1.8,1.2433),(2.0,1.1689),(2.2,1.0985),(2.6,0.1925),(2.6,0.4217),(2.6,0.9545),(3.0,0.0961)]
a.plot(*zip(*fs), 'o', ms=3.2, mfc='none', mec='0.35', mew=0.6, label=r'finite size, $r_h = 0.08\,M_{\mathrm{p}}^{-1}$')
fc = [(2.95, 0.71561+0.04388j), (2.97, 0.71644+0.07114j), (3.0, 0.71759+0.09814j), (4.0, 0.73419+0.33026j), (6.0, 0.73815+0.43714j),
      (10.0, 0.73551+0.49600j)]
a.plot([p[0] for p in fc], [p[1].real for p in fc], 'o', ms=3.2, mfc='none', mec='0.35', mew=0.6)
b.plot([p[0] for p in fc], [p[1].imag for p in fc], 'o', ms=3.2, mfc='none', mec='0.35', mew=0.6)
a.plot([], [], 'k-', lw=1.1, label='real rate'); a.plot([], [], 'k--', lw=1.1, label='complex pair')
a.axhline(0, color='0.6', lw=0.5)
# zero crossings from the static limit (smallhole_static.py): exact modes and zeros of c_a
TOWER = [2.0, 4/7, 2/7]                                         # 4/((n+2)^2 - 2), n = 0, 1, 2 (4/23 lies left of the plot)
ROOTS = [0.2138310, 0.3583597, 0.7501317, 3.8316457]
a.plot(TOWER, [0]*3, 'D', ms=4, mfc='k', mec='k', mew=0.4, zorder=5)
a.plot(ROOTS, [0]*4, 'D', ms=4, mfc='w', mec='k', mew=0.6, zorder=5)
a.annotate(r'exact static modes, $g_3 = 4M_{\mathrm{p}}^2/((n+2)^2-2)$', (4/7, 0.0), (0.45, -0.40), fontsize=7.5,
           arrowprops=dict(arrowstyle='-', lw=0.5, color='0.4'))
a.annotate(r'slow mode, $g_3^* = 3.832\,M_{\mathrm{p}}^2$', (3.8316, 0.0), (6.0, 0.25), fontsize=7.5,
           arrowprops=dict(arrowstyle='-', lw=0.5, color='0.4'))
for gc in [2.49, 2.93]: a.axvline(gc, color='0.75', lw=0.5, ls=':'); b.axvline(gc, color='0.75', lw=0.5, ls=':')
a.set_xscale('log'); a.set_xlim(0.18, 1500); a.set_ylim(-0.5, 3.4)
a.set_ylabel(r'$\mathrm{Re}\,\Omega/\kappa_h$'); b.set_ylabel(r'$\mathrm{Im}\,\Omega/\kappa_h$')
b.set_xlabel(r'$g_3/M_{\mathrm{p}}^2$'); b.set_ylim(0, 0.65)
a.legend(fontsize=7.5, frameon=False, loc='upper right')
a.text(0.012, 0.04, '(a)', transform=a.transAxes, fontsize=9, va='bottom'); b.text(0.012, 0.92, '(b)', transform=b.transAxes, fontsize=9, va='top')
fig.tight_layout(); fig.savefig(out, bbox_inches='tight'); plt.close(fig); print('written', out)
