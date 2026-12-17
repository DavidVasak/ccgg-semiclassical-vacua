#!/usr/bin/env python3
# === Workspace tool: carry an edited single-file draft back into the section files ===
# Purpose: the author reviews a draft in a single-file copy (made by flatten_tex.py) and edits it there. This tool
#          writes his edits back into paper/sv_main.tex and the files it \input's (sections, TikZ figures).
# Method:  flatten the current sources again, remembering for every line the file it came from. Align this
#          flat text with the edited file line by line (difflib). Unchanged lines keep their file; inserted or
#          replaced lines go to the file of the preceding unchanged line. The \input lines are re-created where the
#          file of consecutive lines changes. Insertions that sit exactly at a file boundary are reported, since
#          they could belong to either file. The result is written to a staging directory and checked: flattening
#          it must reproduce the edited file up to blank lines. Nothing in paper/ is touched unless --apply is given.
# Run:     python tools/unflatten_tex.py paper/sv_main.tex paper/previous/CCGG_semiclassical_vacua_V101.tex STAGE_DIR [--apply]
import difflib
import re
import shutil
import sys
from pathlib import Path

INPUT = re.compile(r'^(\s*)\\input\{([^}]+)\}\s*$')


def expand(path: Path, base: Path, parent=None, rows=None, parents=None, inputs=None):
    """Flatten like flatten_tex.py; rows = [(line, file)], parents[file] = parent file, inputs[file] = \\input line."""
    if rows is None:
        rows, parents, inputs = [], {}, {}
    parents[path] = parent
    for line in path.read_text(encoding='utf-8').splitlines():
        m = INPUT.match(line)
        if m and not line.lstrip().startswith('%'):
            name = m.group(2)
            sub = base / (name if name.endswith('.tex') else name + '.tex')
            inputs[sub] = line
            expand(sub, base, path, rows, parents, inputs)
        else:
            rows.append((line, path))
    return rows, parents, inputs


def main():
    if len(sys.argv) < 4:
        sys.exit('usage: unflatten_tex.py MAIN.tex EDITED.tex STAGE_DIR [--apply]')
    main_tex, edited, stage = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
    apply = '--apply' in sys.argv[4:]
    base = main_tex.parent
    rows, parents, inputs = expand(main_tex, base)
    old = [r[0] for r in rows]
    new = edited.read_text(encoding='utf-8').splitlines()

    # file of every line of the edited text
    owner = [None] * len(new)
    sm = difflib.SequenceMatcher(None, old, new, autojunk=False)
    for tag, i1, i2, j1, j2 in sm.get_opcodes():
        if tag == 'equal':
            for k in range(j2 - j1):
                owner[j1 + k] = rows[i1 + k][1]
        elif tag in ('insert', 'replace'):
            if tag == 'replace':
                files = {rows[i][1] for i in range(i1, i2)}
                if len(files) > 1:
                    print(f'WARNING: replaced block crosses files {sorted(f.name for f in files)} '
                          f'(edited lines {j1 + 1}-{j2}); assigned to {rows[i1][1].name}')
                f = rows[i1][1]
            else:
                f = rows[i1 - 1][1] if i1 > 0 else rows[0][1]
                if 0 < i1 < len(rows) and rows[i1 - 1][1] != rows[i1][1]:
                    txt = [new[j] for j in range(j1, j2) if new[j].strip()]
                    if not txt:          # blank lines at a file junction come from flattening: drop them
                        continue
                    else:
                        print(f'NOTE: insertion at the boundary {rows[i1 - 1][1].name} | {rows[i1][1].name} '
                              f'(edited lines {j1 + 1}-{j2}) assigned to {f.name}')
            for j in range(j1, j2):
                owner[j] = f

    # rebuild the files, re-creating the \input lines
    out = {f: [] for f in parents}
    stack = [main_tex]
    for line, f in zip(new, owner):
        if f is None:
            continue
        if f != stack[-1]:
            if f in stack:
                while stack[-1] != f:
                    stack.pop()
            else:
                while stack[-1] != parents[f]:
                    stack.pop()
                out[stack[-1]].append(inputs[f])
                stack.append(f)
        out[f].append(line)

    stage.mkdir(parents=True, exist_ok=True)
    changed = []
    for f, lines in out.items():
        orig = f.read_text(encoding='utf-8')
        text = '\n'.join(lines) + ('\n' if orig.endswith('\n') else '')
        (stage / f.name).write_text(text, encoding='utf-8')
        if text != f.read_text(encoding='utf-8'):
            changed.append(f)

    # check: flattening the staged files must give the edited text up to blank lines
    rows2, _, _ = expand(stage / main_tex.name, stage)
    a = [l for l, _ in rows2 if l.strip()]
    b = [l for l in new if l.strip()]
    if a != b:
        sys.exit('CHECK FAILED: staged files do not reproduce the edited text')
    print('check passed: staged files reproduce the edited text (up to blank lines)')
    print('changed files:', ', '.join(f.name for f in changed) or 'none')
    if apply:
        for f in changed:
            shutil.copyfile(stage / f.name, f)
        print('applied to', base)


if __name__ == '__main__':
    main()
