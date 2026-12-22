#!/usr/bin/env python3
"""Union of per-case gcov annotations: a line counts as run if any case ran it.
Usage: annotate_union.py <stem>   (cases from $UNION_CASES, default all four comorph cases)"""
import os, subprocess, sys
root = os.path.abspath(os.path.join(os.path.dirname(__file__), '../../../..'))  # lfric_apps
cat = os.path.join(root, 'reference/kcap/annotate_case.sh')
cases = os.environ.get('UNION_CASES', 'coma9_bomex coma9_toga comorph_dev_bomex comorph_dev_toga').split()
outs = []
for c in cases:
    env = dict(os.environ, COVCASE=c)
    p = subprocess.run([cat, sys.argv[1]], capture_output=True, text=True, env=env)
    if p.returncode == 0 and p.stdout:
        outs.append(p.stdout.split('\n'))
if not outs:
    sys.exit(1)
res = []
for i, line in enumerate(outs[0]):
    best = line
    for o in outs:
        if i < len(o):
            f = o[i].split(':', 2)
            if len(f) == 3 and f[0].strip() not in ('#####', '=====', '-', ''):
                best = o[i]; break
    res.append(best)
print('\n'.join(res), end='')
