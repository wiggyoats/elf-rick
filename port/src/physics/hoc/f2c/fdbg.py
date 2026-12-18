# Instruments (in the scratch build copy) the Fortran routines named on the command line with argument dumps at
# entry and exit, matching f2c.py --dump.  usage: fdbg.py <dbgw dir> routine ...
import re, sys, os
from f2c_parse import *

dbgw = sys.argv[1]
names = sys.argv[2:]
idx = get_index()
done_files = {}
ALLINS = {}
ALLREPL = {}
for nm in names:
    cands = idx['routine'].get(nm)
    if not cands:
        print('no routine', nm); continue
    path = cands[0]
    rel = os.path.relpath(path, WORK)
    tgt = os.path.join(dbgw, rel)
    mods, routines = parse_file(path, True)
    R = [r for r in routines if r.name == nm][0]
    if tgt not in done_files:
        done_files[tgt] = open(path).read().split('\n')
    lines = done_files[tgt]
    def calls(which):
        out = []
        for a in R.args:
            s = [d for d in R.decls if d.name == a]
            if not s: continue
            s = s[0]
            if s.ftype not in ('real', 'integer', 'logical') or s.optional or s.pointer or s.alloc:
                continue
            if s.ftype == 'real' and s.kind in ('real32', 'r_single'):
                continue
            if s.dims is not None and any(d[2] != 'e' for d in s.dims):
                continue
            fn = {'real': 'dbgd', 'integer': 'dbgi', 'logical': 'dbgl'}[s.ftype]
            inn = s.intent in ('in', 'inout', None)
            out = s.intent in ('out', 'inout')
            if (which == 'IN' and inn) or (which == 'OUT' and out):
                if s.dims is not None:
                    out_ = "call %s('%s:%s:%s', %s, size(%s))" % (fn, nm, which, a, a, a)
                else:
                    out_ = "call %s('%s:%s:%s', (/ %s /), 1)" % (fn, nm, which, a, a)
                out.append(out_) if False else None
                yield out_
    ins = []   # (line index (0-based), text, mode) mode 'before'
    if os.path.exists(os.environ.get('F2C_PROBES', '/nonexistent')):
        for _l in open(os.environ.get('F2C_PROBES', '/nonexistent')):
            _p = _l.split(None, 2)
            if len(_p) == 3 and not _l.startswith('#') and _p[0] == nm:
                txt = []
                for sp in _p[2].split(';'):
                    sp = sp.strip()
                    if not sp: continue
                    kind, ex = sp.split(':', 1)
                    ex = ex.strip()
                    if kind in ('a', 'ai'):
                        txt.append("      call dbg%s('probe:%s', %s, size(%s))" % ('d' if kind == 'a' else 'i', ex, ex, ex))
                        continue
                    if kind == 'l':
                        val = 'merge(1.0d0, 0.0d0, %s)' % ex
                    else:
                        val = 'real(%s, 8)' % ex
                    txt.append("      call dbgd('probe:%s', (/ %s /), 1)" % (ex, val))
                ins.append((int(_p[1]) - 1, '\n'.join(txt)))
    # the dump routines' module, before the routine's first USE (or IMPLICIT NONE)
    for _k in range(R.first - 1, len(lines)):
        if re.match(r'^\s*(use\b|implicit\s+none)', lines[_k], re.I):
            ins.append((_k, '  use f2c_dbg_mod, only: dbgd, dbgi, dbgl'))
            break
    first = R.body[0].line
    ins.append((first - 1, '\n'.join('      ' + c for c in calls('IN'))))
    exitcalls = '\n'.join('      ' + c for c in calls('OUT'))
    ins.append((R.last - 1, exitcalls))
    def walk(sts):
        for st in sts:
            if st.kind == 'return':
                yield st
            elif st.kind == 'if1' and st.stmt.kind == 'return':
                yield st
            elif st.kind == 'if':
                for _, b, _ in st.branches:
                    yield from walk(b)
            elif st.kind == 'do':
                yield from walk(st.body)
            elif st.kind == 'select':
                for _, b, _ in st.cases:
                    yield from walk(b)
    repl = {}
    for st in walk(R.body):
        ln = st.line - 1
        raw = lines[ln]
        if st.kind == 'return':
            ins.append((ln, exitcalls))
        else:
            m = re.match(r'^(\s*)(if\s*\(.*\))\s*return\s*(!.*)?$', raw, re.I)
            if not m:
                print('cannot rewrite return in', nm, st.line, raw)
                continue
            repl[ln] = '%s%s then\n%s\n      return\n    end if' % (m.group(1), m.group(2), exitcalls)
    ALLREPL.setdefault(tgt, {}).update(repl)
    ALLINS.setdefault(tgt, []).extend(ins)
for tgt, lines in done_files.items():
    for ln, t in ALLREPL.get(tgt, {}).items():
        lines[ln] = t
    for ln, t in sorted(ALLINS.get(tgt, []), key=lambda x: -x[0]):
        if t.strip():
            lines.insert(ln, t)
    open(tgt, 'w').write('\n'.join(lines))
print('instrumented', len(names), 'routines in', len(done_files), 'files')
