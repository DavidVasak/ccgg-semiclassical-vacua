# === CCGG semiclassical vacua, draft V12 ===
# _tools/figstyle.py
# One style for all figures of the paper (author's decision of 11 Dec 2026: the style of Figs. g3scan and aura)
# Paper:  all figures
# Method: matplotlib rcParams, applied by every figure script after its own settings, so that it wins:
#           sys.path.insert(0, '../_tools'); import figstyle; figstyle.apply()
#         Serif Latin Modern text with Computer Modern mathematics, 10 pt text, 9 pt ticks, 8 pt legends, thin
#         axes, no background grid, legends without frame.
# Run:    imported, not run
import matplotlib
STYLE = {
    'font.family': 'serif', 'font.serif': ['Latin Modern Roman', 'DejaVu Serif'], 'mathtext.fontset': 'cm',
    'font.size': 10, 'axes.titlesize': 10, 'axes.labelsize': 10,
    'xtick.labelsize': 9, 'ytick.labelsize': 9, 'legend.fontsize': 8,
    'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
    'xtick.minor.width': 0.4, 'ytick.minor.width': 0.4, 'lines.linewidth': 1.1,
    'axes.grid': False, 'legend.frameon': False,
}
def apply():
    matplotlib.rcParams.update(STYLE)
