# === CCGG semiclassical vacua, draft V12 ===
# figures11/fig_hairy_picture.py
# Picture of a black hole with torsion hair: equatorial cut through the torsion aura, horizon and photon sphere,
# compared with Schwarzschild of the same mass
# Paper:  Sec. 7.5, Fig. aura (modified theory, lambda = 0, g1 = 1, g3 = 3 Mp^2, alpha3 = -2 Mp^2)
# Method: The two ends of the computed asymptotically flat hairy branch (chi = -0.256 and +0.080 Mp, ../bhm/obs1.pkl,
#         ../bhm/nlB_{pos,neg}.pkl). The radial profile of the boost contortion Delta a2(r) = a2(r) (its Levi-Civita
#         value vanishes in the frame (5.11)) is recomputed with ../bhm/nonlin0.solve_out: horizon series for
#         r_h < r < 1.08 r_h, integration beyond. Colour: |Delta a2| on a log scale, i.e. the rate per unit radius at
#         which the connection boosts a radially carried frame relative to Levi-Civita transport. Lengths in units of
#         the Schwarzschild radius 2GM of the same mass M (measured far away). Circles: horizon and photon sphere of
#         the hairy black hole (solid) and of Schwarzschild (dashed, 2GM and 3GM).
# Run:    python3 fig_hairy_picture.py [OUT]   (from code/figures11/; default OUT = ../../paper/fig_aura.pdf)
import sys, pickle, numpy as np, matplotlib
sys.path.insert(0, '../bhm')
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import os; _cwd = os.getcwd(); os.chdir('../bhm')
from nonlin0 import solve_out, L, series_state                    # nonlin0 reads its data relative to ../bhm
os.chdir(_cwd)
plt.rcParams.update({'font.family': 'serif', 'font.serif': ['Latin Modern Roman', 'DejaVu Serif'],
                     'mathtext.fontset': 'cm', 'font.size': 10, 'axes.linewidth': 0.6})
import sys as _sys; _sys.path.insert(0, '../_tools'); import figstyle; figstyle.apply()   # one style for all figures
out = sys.argv[1] if len(sys.argv) > 1 else '../../paper/fig_aura.pdf'
O = pickle.load(open('../bhm/obs1.pkl', 'rb'))
P = {round(p['A'], 4): p for f in ('nlB_pos.pkl', 'nlB_neg.pkl') for p in pickle.load(open('../bhm/' + f, 'rb'))}

def profile(A):
    """r and Delta a2(r) from the horizon to r_h + L, and the observables of the solution"""
    o = min(O, key=lambda q: abs(q['A'] - A)); z = P[round(o['A'], 4)]['z']
    sol, d, ser = solve_out(z, dense=True); rh = z[4]; r0 = rh + 0.08*rh
    rs = np.linspace(rh*1.0005, r0, 40); a_in = np.array([series_state(ser, d, r).real[5] for r in rs])
    ro = np.linspace(r0, rh + L, 800); a_out = sol.sol(ro)[5]
    return np.concatenate([rs, ro[1:]]), np.concatenate([a_in, a_out[1:]]), o

cases = [(-0.33273, r'$\chi = -0.256\,M_{\mathrm{p}}$'), (0.0861, r'$\chi = +0.080\,M_{\mathrm{p}}$')]
data = [profile(A) + (lab,) for A, lab in cases]
fig = plt.figure(figsize=(10.2, 4.5))
gs = fig.add_gridspec(2, 3, width_ratios=[1, 1, 1.05], height_ratios=[1, 0.045], wspace=0.30, hspace=0.42)
norm = LogNorm(1e-4, 0.3); cmap = plt.get_cmap('inferno')
ext = 2.2                                                              # half width of the cut, in units of 2GM
for k, (r, a2, o, lab) in enumerate(data):
    ax = fig.add_subplot(gs[0, k]); rs = 2*o['Mg']                        # Schwarzschild radius of the same mass
    x = np.linspace(-ext, ext, 700); X, Y = np.meshgrid(x, x); R = np.hypot(X, Y)*rs
    img = np.interp(R, r, np.abs(a2), left=np.nan, right=np.abs(a2[-1]))
    img[R < o['rh']] = np.nan
    ax.set_facecolor('black')
    im = ax.imshow(img, extent=[-ext, ext, -ext, ext], origin='lower', cmap=cmap, norm=norm, interpolation='bilinear')
    th = np.linspace(0, 2*np.pi, 400)
    ax.fill(o['rh']/rs*np.cos(th), o['rh']/rs*np.sin(th), color='black', zorder=3)
    ax.plot(o['rh']/rs*np.cos(th), o['rh']/rs*np.sin(th), '-', color='white', lw=0.9, zorder=4)
    ax.plot(o['rph']/rs*np.cos(th), o['rph']/rs*np.sin(th), '-', color='#7fd3ff', lw=1.0, zorder=4)
    ax.plot(np.cos(th), np.sin(th), '--', color='white', lw=0.7, zorder=4)
    ax.plot(1.5*np.cos(th), 1.5*np.sin(th), '--', color='#7fd3ff', lw=0.7, zorder=4)
    ax.set_xlim(-ext, ext); ax.set_ylim(-ext, ext); ax.set_aspect('equal')
    ax.set_xlabel(r'$x/2GM$'); ax.set_ylabel(r'$y/2GM$' if k == 0 else '')
    ax.set_title('(%s) %s' % ('ab'[k], lab), fontsize=9.5)
    ax.text(-2.1, 1.95, r'$r_h = %.3f\cdot 2GM$' % (o['rh']/rs) + '\n' + r'$r_{\mathrm{ph}} = %.3f\cdot 3GM$' % (o['rph']/(3*o['Mg'])),
            color='white', fontsize=7.5, va='top')
    ax.text(-2.1, -2.08, r'total boost $\eta_\infty = %+.3f$' % o['eta'], color='white', fontsize=7.5, va='bottom')
cb = fig.colorbar(im, cax=fig.add_subplot(gs[1, 0:2]), orientation='horizontal')
cb.set_label(r'boost contortion $|\Delta a_2|\;[M_{\mathrm{p}}]$', fontsize=8.5)
ax = fig.add_subplot(gs[0, 2])
for (r, a2, o, lab), col in zip(data, ['#c0392b', '#2471a3']):
    rs = 2*o['Mg']
    ax.semilogy(r/rs, np.abs(a2), '-', color=col, lw=1.3, label=lab)
    ax.axvline(o['rh']/rs, color=col, lw=0.6, ls=':')
ax.axvline(1.0, color='0.4', lw=0.7, ls='--'); ax.axvline(1.5, color='0.4', lw=0.7, ls='--')
ax.text(0.96, 1.5e-4, '2GM', fontsize=7.5, color='0.35', ha='right'); ax.text(1.55, 1.5e-4, '3GM', fontsize=7.5, color='0.35')
ax.set_xlim(0.85, 6); ax.set_ylim(1e-4, 0.4)
ax.set_xlabel(r'$r/2GM$'); ax.set_ylabel(r'$|\Delta a_2(r)|\;[M_{\mathrm{p}}]$')
ax.set_title('(c) the torsion aura', fontsize=9.5); ax.legend(fontsize=7.5, frameon=False, loc='upper right')
fig.savefig(out, dpi=170, bbox_inches='tight'); plt.close(fig); print('written', out)
