#!/usr/bin/env python3
# === Workspace tool: check reference order and forward references of the paper ===
# Purpose: enforce two standing rules of the author. (1) Appendices, figures and tables are numbered in the order
#          of their first reference in the text. (2) The text never relies on something explained only later.
# Method:  flatten paper/sv_main.tex (as flatten_tex.py does), strip comments, and record the position of every
#          \label and every \ref, \eqref, \eq{} and \autoref. Each label is assigned to the top-level section or
#          appendix that contains it. Numbers come from sv_main.aux, so build the paper first.
#          Rule 1: for figures, tables and appendices, the order of first reference must equal the numbering.
#          Rule 2: a reference to a section, subsection or equation of the main text that is defined further on is
#          listed with its context, for a human decision (a promise such as "we show in Sec. 5" can be harmless,
#          the use of a concept defined later is not). References into appendices are counted separately; they
#          point to derivations and are allowed.
# Run:     cd paper && latexmk -pdf sv_main.tex && cd .. && python tools/check_order.py paper/sv_main.tex [--context]
import re
import sys
from pathlib import Path

INPUT = re.compile(r'^(\s*)\\input\{([^}]+)\}\s*$')
REF = re.compile(r'\\(?:ref|eqref|eq|autoref)\{([^}]+)\}')
LABEL = re.compile(r'\\label\{([^}]+)\}')
SECTION = re.compile(r'\\section\*?\{')


def expand(path: Path, base: Path) -> str:
    out = []
    for line in path.read_text(encoding='utf-8').splitlines():
        m = INPUT.match(line)
        if m and not line.lstrip().startswith('%'):
            name = m.group(2)
            out.append(expand(base / (name if name.endswith('.tex') else name + '.tex'), base))
        else:
            out.append(re.sub(r'(?<!\\)%.*', '', line))
    return '\n'.join(out)


def main():
    main_tex = Path(sys.argv[1])
    context = '--context' in sys.argv
    text = expand(main_tex, main_tex.parent)
    text = text[text.find(r'\begin{document}'):]
    app_start = text.find(r'\appendix')
    aux = main_tex.with_suffix('.aux').read_text(encoding='utf-8', errors='replace')
    number = {m.group(1): m.group(2) for m in re.finditer(r'\\newlabel\{([^}]+)\}\{\{([^}]*)\}', aux)}

    sec_starts = [m.start() for m in SECTION.finditer(text)]

    def section_of(pos):
        k = 0
        for i, s in enumerate(sec_starts):
            if s <= pos:
                k = i
        return k

    labels = {m.group(1): m.start() for m in LABEL.finditer(text)}
    refs = [(m.start(), k.strip()) for m in REF.finditer(text) for k in m.group(1).split(',')]

    # Rule 1: order of first reference
    print('== Rule 1: numbering in the order of first reference')
    for prefix, name in (('fig:', 'figures'), ('tab:', 'tables')):
        first = {}
        for pos, k in refs:
            if k.startswith(prefix):
                first.setdefault(k, pos)
        defined = [k for k in labels if k.startswith(prefix)]
        unref = [k for k in defined if k not in first]
        by_ref = sorted(first, key=first.get)
        by_num = sorted(defined, key=lambda k: float(number.get(k, '0') or 0))
        bad = [(k, number.get(k)) for i, k in enumerate(by_ref) if i < len(by_num) and by_num[i] != k]
        print(f'{name}: {"OK" if not bad and not unref else "NOT in order"}')
        if bad:
            print('   first-reference order:', ', '.join(f'{k}={number.get(k)}' for k in by_ref))
        if unref:
            print('   never referenced:', ', '.join(unref))
    # appendices: first reference of any label inside each appendix
    app_secs = [i for i, s in enumerate(sec_starts) if s > app_start]
    first_app = {}
    for pos, k in refs:
        if k in labels and labels[k] > app_start:
            a = section_of(labels[k])
            if section_of(pos) != a:
                first_app.setdefault(a, pos)
    order = sorted(first_app, key=first_app.get)
    title = lambda i: re.match(r'\\section\*?\{([^}]*)\}', text[sec_starts[i]:]).group(1)
    print('appendices:', 'OK' if order == [a for a in app_secs if a in first_app] else 'NOT in order')
    for n, a in enumerate(order):
        print(f'   {chr(65 + n)} should be: {title(a)}')
    for a in app_secs:
        if a not in first_app:
            print('   never referenced:', title(a))

    # Rule 2: forward references within the main text
    print('\n== Rule 2: forward references from the main text')
    fw_main, fw_app = [], 0
    for pos, k in refs:
        if pos > app_start or k not in labels or labels[k] <= pos:
            continue
        if k.startswith(('fig:', 'tab:')):
            continue            # floats are placed after their first mention
        if labels[k] > app_start:
            fw_app += 1
            continue
        if section_of(labels[k]) == section_of(pos) and labels[k] - pos < 1500:
            continue            # a label a few lines ahead in the same section
        fw_main.append((pos, k))
    print(f'references into appendices (allowed): {fw_app}')
    print(f'forward references within the main text: {len(fw_main)}')
    for pos, k in fw_main:
        line = text.count('\n', 0, pos) + 1
        msg = f'   {k:28s} ({number.get(k, "?")}) from section {title(section_of(pos))[:40]}'
        if context:
            snippet = ' '.join(text[max(0, pos - 160):pos + 40].split())
            msg += f'\n        ...{snippet}'
        print(msg)


if __name__ == '__main__':
    main()
