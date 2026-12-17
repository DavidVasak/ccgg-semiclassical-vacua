# Consolidation tool (run once from code/): inserts a standard header into every script that reproduces a result
# of the paper and moves exploratory or superseded scripts into <dir>/archive/ with a short header of their own.
# Idempotent: a file that already carries the marker line is left unchanged.
import os, sys, json, shutil, textwrap
sys.path.insert(0, os.path.dirname(__file__))
from headers import H
MARK = '# === CCGG semiclassical vacua, draft V12 ==='
ARCH = json.load(open(sys.argv[1]))['arch'] if len(sys.argv) > 1 else []

def block(path, title, paper, method, run):
    w = lambda label, text: textwrap.fill(text, 108, initial_indent='# %-8s' % label, subsequent_indent='#' + ' ' * 9)
    lines = [MARK, '# %s' % path, '# %s' % title, w('Paper:', paper), w('Method:', method), w('Run:', run + '   (from code/%s/)' % os.path.dirname(path)),
             '# ' + '=' * 60]
    return '\n'.join(lines) + '\n'

def insert(path, text):
    src = open(path).read()
    if MARK in src: return False
    if src.startswith('#!'):
        first, rest = src.split('\n', 1); src = first + '\n' + text + rest
    else:
        src = text + src
    open(path, 'w').write(src); return True

n = 0
for path, (title, paper, method, run) in sorted(H.items()):
    if title is None or not os.path.exists(path):
        if title is not None: print('missing', path)
        continue
    n += insert(path, block(path, title, paper, method, run))
print('headers inserted:', n)

m = 0
for path in ARCH:
    if not os.path.exists(path): continue
    d, f = os.path.split(path); os.makedirs(os.path.join(d, 'archive'), exist_ok=True)
    txt = '\n'.join([MARK, '# ARCHIVED: %s' % path,
                     '# Exploratory, diagnostic or superseded script of an earlier draft. It is not needed to reproduce',
                     '# the results of V11 or later and is kept for the record only. Paths inside refer to the parent directory,',
                     '# so run it from code/%s/ if at all (python3 archive/%s).' % (d, f), '# ' + '=' * 60]) + '\n'
    insert(path, txt); shutil.move(path, os.path.join(d, 'archive', f)); m += 1
print('archived:', m)
