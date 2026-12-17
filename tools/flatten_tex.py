#!/usr/bin/env python3
# === Workspace tool: make the single-file version of the paper ===
# Purpose: expand every \input{...} of paper/sv_main.tex (sections, TikZ figures) recursively into one
#          self-contained .tex file, the form in which each draft is distributed
#          (CCGG_semiclassical_vacua_Vnn.tex). Figures in PDF stay external files.
# Method:  line-based replacement. A line holding only \input{name} (optionally indented) is replaced by the
#          content of name.tex, found relative to the directory of the main file. Commented lines are kept as
#          they are. Applied recursively, so TikZ files inside sections are expanded too.
# Run:     python tools/flatten_tex.py paper/sv_main.tex paper/CCGG_semiclassical_vacua_V11.tex
import re
import sys
from pathlib import Path

INPUT = re.compile(r'^(\s*)\\input\{([^}]+)\}\s*$')


def expand(path: Path, base: Path, depth: int = 0) -> str:
    if depth > 10:
        raise RuntimeError(f'\\input nesting too deep at {path}')
    out = []
    for line in path.read_text(encoding='utf-8').splitlines(keepends=True):
        m = INPUT.match(line)
        if m and not line.lstrip().startswith('%'):
            name = m.group(2)
            sub = base / (name if name.endswith('.tex') else name + '.tex')
            text = expand(sub, base, depth + 1)
            out.append(text if text.endswith('\n') else text + '\n')
        else:
            out.append(line)
    return ''.join(out)


if __name__ == '__main__':
    if len(sys.argv) != 3:
        sys.exit('usage: flatten_tex.py MAIN.tex OUTPUT.tex')
    main, target = Path(sys.argv[1]), Path(sys.argv[2])
    target.write_text(expand(main, main.parent), encoding='utf-8')
    print(f'wrote {target} ({target.stat().st_size} bytes)')
