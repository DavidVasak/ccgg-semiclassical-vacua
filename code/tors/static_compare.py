# === CCGG semiclassical vacua, draft V12 ===
# tors/static_compare.py
# Static Euler-Lagrange equations: Maple (V11) against SymPy (V10), and the LaTeX of App. G
# Paper:  App. H (the twelve equations), Sec. 5.1
# Task:   programme step B2; V101-L4895 (second derivatives on the left-hand side)
# Method: Reads static_el_maple.txt (static_derive.mpl) and el.pkl (el.py, draft V10), sets N = 0 and rho = r,
#         and compares the twelve equations at random numerical values of all functions, derivatives, couplings
#         and r. Each equation is then multiplied by its denominator, grouped by the couplings g1, Mp^2, g3,
#         and written as (terms with second derivatives) = (all other terms), in LaTeX, to static_el.tex.
# Run:    python3 static_compare.py   (from code/tors/)
import pickle, random
import sympy as sp
from sympy.parsing.sympy_parser import parse_expr, standard_transformations, convert_xor

r, g1, g3, Mp, lam = sp.symbols('r g1 g3 Mp lambda')
names = ['F', 'N', 'G', 'rho'] + ['w%d' % i for i in range(1, 9)]
fun = {n: sp.Function(n) for n in names}
loc = dict(fun); loc.update({'r': r, 'g1': g1, 'g3': g3, 'Mp': Mp, 'lam_': lam, 'diff': sp.diff})
maple = {}
for line in open('static_el_maple.txt'):
    n, txt = line.split(' ', 1)
    txt = txt.replace('lambda', 'lam_')
    maple[n] = parse_expr(txt.strip(), local_dict=loc, transformations=standard_transformations + (convert_xor,))
old = pickle.load(open('el.pkl', 'rb'))
fixN = {fun['N'](r): 0, fun['rho'](r): r}


def numeric(ex, vals):
    ex = ex.subs(fixN).doit()
    rep = {}
    for n in names:
        f = fun[n](r)
        for k in (2, 1):
            rep[sp.Derivative(f, (r, k))] = vals[(n, k)]
        ex = ex.subs(rep); rep = {}
        ex = ex.subs(f, vals[(n, 0)])
    return complex(ex.subs({r: vals['r'], g1: vals['g1'], g3: vals['g3'], Mp: vals['Mp'], lam: vals['lam']}).evalf())


worst = 0
for n in names:
    ratios = []
    for trial in range(3):
        random.seed(10*trial + names.index(n))
        vals = {(m, k): random.uniform(0.3, 1.4) for m in names for k in range(3)}
        vals.update({'r': random.uniform(0.5, 2), 'g1': random.uniform(0.5, 3), 'g3': random.uniform(0.2, 3),
                     'Mp': 1.0, 'lam': random.uniform(-0.5, 0.8)})
        a = numeric(old[n], vals); b = numeric(maple[n], vals)
        ratios.append(b/a if abs(a) > 1e-300 else float('nan'))
    spread = max(abs(q - ratios[0]) for q in ratios)/abs(ratios[0])
    worst = max(worst, spread)
    print('%-4s Maple/V10 = %s  (spread %.1e)' % (n, ['%.6f' % q.real for q in ratios], spread))
print('largest relative spread of the ratio over random points: %.1e' % worst)

# LaTeX for App. G: second derivatives on the left
pr = {n: sp.Symbol(n.replace('w', 'w_')) for n in names}
out = []
for n in names:
    ex = sp.together(maple[n].subs(fixN).doit())
    num, den = sp.fraction(ex)
    num = sp.expand(num)
    rep = {}
    for m in names:
        f = fun[m](r)
        rep[sp.Derivative(f, (r, 2))] = sp.Symbol(pr[m].name + "''")
        rep[sp.Derivative(f, r)] = sp.Symbol(pr[m].name + "'")
    num = num.subs(rep)
    num = num.subs({fun[m](r): pr[m] for m in names})
    num = sp.expand(num.subs(Mp, sp.Symbol('M_p')))
    second = [sp.Symbol(pr[m].name + "''") for m in names]
    terms = sp.Add.make_args(num)
    lhs = sp.Add(*[tm for tm in terms if any(tm.has(s2) for s2 in second)])
    rhs = -sp.Add(*[tm for tm in terms if not any(tm.has(s2) for s2 in second)])
    def grouped(e):
        e = sp.expand(e); parts = []
        for c, lab in ((g1, 'g_1'), (sp.Symbol('M_p')**2, 'M_{\\mathrm{p}}^2'), (g3, 'g_3')):
            co = sp.expand(e).coeff(c)
            if co != 0:
                parts.append((lab, co)); e = sp.expand(e - c*co)
        rest = sp.expand(e)
        s = ' + '.join('%s\\bigl[%s\\bigr]' % (lab, sp.latex(co)) for lab, co in parts)
        if rest != 0: s += ' + ' + sp.latex(rest)
        return s if s else '0'
    out.append((n, grouped(lhs) if lhs != 0 else '0', grouped(rhs), sp.latex(den)))
import re
def fixprimes(t):
    t = re.sub(r"w_\{(\d)('+)\}\^\{2\}", lambda m: 'w_{%s}^{%s 2}' % (m.group(1), '\\prime' if len(m.group(2)) == 1 else '\\prime\\prime'), t)
    t = re.sub(r"w_\{(\d)('+)\}", lambda m: 'w_{%s}%s' % (m.group(1), m.group(2)), t)
    t = re.sub(r"([FG])'\^\{2\}", lambda m: '%s^{\\prime 2}' % m.group(1), t)
    return t
with open('static_el.tex', 'w') as fh:
    for n, l, rr, den in out:
        l, rr = fixprimes(l), fixprimes(rr)
        fh.write('\\paragraph{Equation of $%s$.}\n\\begin{dmath*}\n%s = %s\n\\end{dmath*}\n\n' % (sp.latex(pr[n]), l, rr))
print('wrote static_el.tex')
