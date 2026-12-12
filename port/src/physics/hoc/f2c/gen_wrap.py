#!/usr/bin/env python3
"""Prints the kcap::Record call of a translated kernel: the call site's arguments (<capture>/<site>.args, in the
Fortran's order) zipped with the translated routine's parameters (gen/<file>.hpp).
   gen_wrap.py <site .args> <gen .hpp> <routine>
Scalars come from the record by name; arrays as pointers; `map_x(:,cell)` as the cell's column of the map (per-cell
kernels); pointer dummies (V1&) as views that are null for an empty field (one value), as the Fortran's
associated(x, empty_real_data)."""
import re, sys

args = [l.rstrip('\n').split('|') for l in open(sys.argv[1]) if l.strip()]
hdr = open(sys.argv[2]).read()
m = re.search(r'void %s\((.*?)\);' % re.escape(sys.argv[3]), hdr, re.S)
params = [p.strip() for p in m.group(1).split(',')]
if len(params) != len(args):
    raise SystemExit('%d parameters, %d arguments' % (len(params), len(args)))
out = []
views = []
for p, a in zip(params, args):
    typ, pname = p.rsplit(' ', 1)
    if a[0] == 'L':
        out.append(a[1].split('_')[0])
        continue
    name, expr = a[1], a[2]
    if typ in ('int', 'int&', 'const int'):
        out.append('r.i4s("%s")' % name)
    elif typ in ('double', 'double&'):
        out.append('r.r8s("%s")' % name)
    elif typ in ('lg', 'bool'):
        out.append('r.l4s("%s")' % name)
    elif typ == 'double*':
        out.append('r.r8("%s")' % name)
    elif typ == 'int*':
        if expr.endswith('(:,cell)'):
            out.append('r.i4("%s") + (cell - 1) * r.i4s("ndf%s")' % (name, name[3:]))
        else:
            out.append('r.i4("%s")' % name)
    elif typ == 'V1<double>&':
        v = 'v_' + pname
        views.append('V1<double> %s = r.get("%s").count() > 1 ? V1<double>{r.r8("%s"), 1, int(r.get("%s").count())} : V1<double>{};'
                     % (v, name, name, name))
        out.append(v)
    else:
        raise SystemExit('type %s of %s' % (typ, pname))
print('\n'.join('  ' + v for v in views))
print('  ' + sys.argv[3] + '(' + ',\n      '.join(out) + ');')
