# Fortran -> C++ translator for the SOCRATES radiation port (a second generator beside f2c.py: same parser,
# but derived types, arrays of any rank, assumed-shape and optional dummies, array sections and internal
# procedures).  Code that the reference runs never execute is turned into a throw, as in f2c.py.
#
#   COVCASES=glob-gal10-dump,lam-ral4-seuk python3 f2c_soc.py <outdir> <routine> [<routine> ...]
#
# Lives in lfric_apps only: its output belongs to two repositories, socrates (socrates/, socrates/modules/) and
# lfric_apps (interfaces/socrates_interface/{.,kernel,modules}), and the Fortran it reads is under lfric_apps/reference.
# Point <outdir> at a scratch directory and compare: the committed files were edited by hand after they were
# generated, from the coverage of cases (rad_gas and others) that is no longer kept.
#
# COVCASES: comma-separated names of coverage trees (reference/coverage/<case> or scm-<case>, made by
# reference/scripts) whose gcov counts are summed; a line counts as run if any runs it. SOC_ANNOTATE names the
# script that prints the annotated source for case $COVCASE (default reference/kcap/annotate_case.sh).
# Writes <outdir>/<fortran file stem>.{cpp,hpp} for every routine reached (callees included) and new module mirrors
# to <outdir>/modules; the lw/sw kernels with their kcap runner go to F2C_KERNEL_DIR (default <outdir>/kernel).
# Routines named in <outdir>/skip.txt, or in the socrates clone's socrates/skip.txt if <outdir> has none, are not
# translated (hand-written C++ is expected); type definitions are written to <outdir>/<module file stem>.hpp.
import re, os, sys, subprocess, collections
from f2c_parse import *
import f2c
from f2c import mangle, lit_real, find_routine, module_sym, parsed, find_module, INDEX, Unsupported

ANNOTATE = os.environ.get('SOC_ANNOTATE') or os.path.join(ROOT, 'reference', 'kcap', 'annotate_case.sh')
COVCASES = [c for c in os.environ.get('COVCASES', '').split(',') if c]
if not COVCASES:
    sys.exit('f2c_soc.py: set COVCASES to the coverage case(s) to use (see the header comment)')
RT = 'socrates/fio.hpp'

SKIP_CALLS = {'dr_hook', 'log_event', 'umprint', 'umprintflush', 'release_file_unit'}
THROW_CALLS = {'ereport', 'ereport_vector'}
SKIP_STMTS = {'write', 'print', 'format', 'flush', 'continue'}

_cov = {}


def coverage(path):
    stem = os.path.basename(path)[:-4]
    if stem in _cov:
        return _cov[stem]
    tot = None
    for c in COVCASES:
        p = subprocess.run([ANNOTATE, stem], capture_output=True, text=True, env=dict(os.environ, COVCASE=c))
        if 'no coverage tree' in p.stderr:
            sys.exit('f2c_soc.py: ' + p.stderr.strip())
        if p.returncode != 0 or not p.stdout:
            continue
        cov = {}
        n = 0
        for l in p.stdout.split('\n'):
            n += 1
            m = re.match(r'^\s*([^:\s]*):\s*(\d+):', l)
            if m:
                cc = m.group(1)
                ln = int(m.group(2))
                if cc == '-':
                    cov[ln] = '-'
                elif cc in ('#####', '====='):
                    cov[ln] = 0
                else:
                    cov[ln] = int(cc.rstrip('*'))
        if tot is None:
            tot = cov
        else:
            for ln, v in cov.items():
                o = tot.get(ln, '-')
                if isinstance(v, int) and v > 0:
                    tot[ln] = v if not (isinstance(o, int) and o > 0) else o + v
                elif o == '-':
                    tot[ln] = v
    _cov[stem] = tot
    return tot


# ------------------------------------------------------------------ derived types
_types = {}


def find_type(name):
    """component list of derived type `name`: [Sym]"""
    if name in _types:
        return _types[name]
    for mod, paths in INDEX['module'].items():
        pass
    return None


def load_types(paths):
    for p in paths:
        mods, _ = parsed(p)
        for mn, mi in mods.items():
            for t, comps in mi.get('types', {}).items():
                _types[t] = (comps, mn, p)


def type_comps(tname):
    if tname not in _types:
        raise Unsupported('unknown derived type ' + str(tname))
    return _types[tname][0]


def ctype_of(s):
    if s.ftype == 'type':
        return s.tname
    return s.ctype()


def elem_ctype(s):
    t = ctype_of(s)
    return t


def mark_allocs(R):
    """flag dummy arguments that the routine allocates / deallocates / pointer-assigns (they are passed as Fal&)"""
    if getattr(R, '_marked', False):
        return
    R._marked = True
    names = set()

    def walk(stmts):
        for st in stmts:
            if st.kind in ('allocate', 'deallocate'):
                for it in st.items:
                    m = re.match(r'^([a-z_][a-z0-9_]*)', it)
                    if m:
                        names.add(m.group(1))
            elif st.kind == 'assign' and st.ptr:
                e = st.lhs
                while e[0] in ('call', 'comp'):
                    e = e[1]
                if e[0] == 'name':
                    names.add(e[1])
            for b in ((st.branches and [b for _, b, _ in st.branches]) if st.kind in ('if', 'where') else
                      [b for _, b, _ in st.cases] if st.kind == 'select' else [st.body] if st.kind == 'do' else []):
                walk(b)
            if st.kind == 'if1':
                walk([st.stmt])
    walk(R.body)
    for s in R.decls:
        s.realloc = s.name in names
    for r2 in R.internal:
        mark_allocs(r2)


class Ctx:
    pass


class Gen:
    def __init__(self, R, cov, host=None):
        self.R = R
        self.cov = cov
        self.host = host
        mark_allocs(R)
        self.tab = dict(host.tab) if host else {}
        self.callees = []
        self.uses_ns = collections.OrderedDict()
        self.used_mods = collections.OrderedDict()
        self.labels_exit = set()
        self.labels_cycle = set()
        self.tmpn = host.tmpn if host else 0
        self.warn = []
        self.vars = None       # elementwise mode: loop variables
        self.hoist = None
        self.internal_names = {r.name for r in (host.R.internal if host else R.internal)}
        self.local_types = {}
        for s in R.decls:
            self.tab[s.name] = s
        if R.rtype:
            self.tab[R.result or R.name] = R.rtype
            R.rtype.dims = None
        top = R if host is None else host.R
        modlevel = []
        if top.module:
            mods0, _ = parsed(top.file, True)
            modlevel = list(mods0[top.module]['uses']) if top.module in mods0 else []
        self.imports = {}
        for mod, names in list(top.uses) + list(R.uses if host else []) + modlevel:
            if names is None:
                self.warn.append('use %s without only' % mod)
                continue
            for local, orig in names:
                r = module_sym(mod, orig)
                if r is not None:
                    s2, defmod, dorig = r
                    self.tab.setdefault(local, s2)
                    self.uses_ns.setdefault(defmod, []).append((local, dorig))
        self.own = {}
        if top.module:
            mods, _ = parsed(top.file, True)
            mi = mods.get(top.module)
            if mi:
                for s in mi['decls']:
                    if s.name not in self.tab:
                        self.tab[s.name] = s
                        self.own[s.name] = s

    # ------------------------------------------------------------ helpers
    def tmp(self, p='t'):
        self.tmpn += 1
        return '_%s%d' % (p, self.tmpn)

    def sym(self, name):
        return self.tab.get(name)

    def prefer(self):
        top = self.R if self.host is None else self.host.R
        return [m for m, _ in top.uses] + [top.module]

    # ------------------------------------------------------------ designators
    def desig(self, e):
        """For a variable reference: (code, sym, rank) with rank = remaining array dims (0: scalar element)."""
        k = e[0]
        if k == 'name':
            s = self.sym(e[1])
            if s is None:
                raise Unsupported('unknown name ' + e[1])
            code = mangle(e[1])
            if s.optional and s.dummy and s.dims is not None and self.dummy_kind(s) == 'alloc':
                return '(*%s_p)' % code, s, s.rank()
            if s.ftype == 'type' and s.pointer and s.dims is None and not (s.optional and s.dummy):
                return '(*%s)' % code, s, 0
            if s.optional and s.dummy and s.dims is None and s.ftype != 'type':
                code = '(*%s_p)' % code
            elif s.optional and s.dummy and s.ftype == 'type':
                code = '(*%s_p)' % code
            return code, s, s.rank()
        if k == 'comp':
            bc, bs, br = self.desig(e[1])
            if bs.ftype != 'type':
                raise Unsupported('component of non-type')
            if br != 0:
                raise Unsupported('component of array of types')
            for c in type_comps(bs.tname):
                if c.name == e[2]:
                    return bc + '.' + mangle(e[2]), c, c.rank()
            raise Unsupported('no component %s in %s' % (e[2], bs.tname))
        if k == 'call':
            fb = e[1]
            if fb[0] not in ('name', 'comp'):
                raise Unsupported('call of non-name')
            bc, bs, br = self.desig(fb)
            if bs.dims is None or br == 0:
                raise Unsupported('subscripts on a scalar ' + bs.name)
            args = e[2]
            if len(args) != br:
                raise Unsupported('wrong number of subscripts for ' + bs.name)
            if any(a is not None and a[0] == 'range' for a in args):
                specs = []
                m = 0
                for i, a in enumerate(args):
                    if a is not None and a[0] == 'range':
                        lo = self.ex(a[1])[0] if a[1] is not None else '%s.lbound(%d)' % (bc, i + 1)
                        hi = self.ex(a[2])[0] if a[2] is not None else '%s.ubound(%d)' % (bc, i + 1)
                        st = self.ex(a[3])[0] if a[3] is not None else '1'
                        specs.append('RG(%s, %s, %s)' % (lo, hi, st))
                        m += 1
                    else:
                        specs.append('IX(%s)' % self.ex(a)[0])
                return '%s.sec<%d>(%s)' % (bc, m, ', '.join(specs)), bs, m
            idx = ', '.join(self.ex(a)[0] for a in args)
            return '%s(%s)' % (bc, idx), bs, 0
        raise Unsupported('designator ' + k)

    def is_designator(self, e):
        k = e[0]
        if k == 'name':
            s = self.sym(e[1])
            return s is not None
        if k == 'comp':
            return self.is_designator(e[1])
        if k == 'call':
            if e[1][0] == 'name':
                s = self.sym(e[1][1])
                return s is not None and s.dims is not None
            return e[1][0] == 'comp' and self.is_designator(e[1])
        return False

    # elementwise mode -------------------------------------------------
    def elem_ref(self, code, rank):
        """in elementwise mode, an array operand `code` of `rank` -> element access"""
        v = self.tmp('v')
        self.hoist.append((v, code, rank))
        return '%s.at(%s)' % (v, ', '.join(self.vars[:rank]))

    # ------------------------------------------------------------ expressions
    def ex(self, e):
        """returns (code, type) type in r i l c t"""
        k = e[0]
        if k == 'num':
            v = e[1]
            if re.match(r'^\d+(_\w+)?$', v):
                return v.split('_')[0], 'i'
            return lit_real(v), 'r'
        if k == 'lit':
            return ('true' if e[1].startswith('.true') else 'false'), 'l'
        if k == 'str':
            return '"' + e[1][1:-1].replace('"', '\\"') + '"', 'c'
        if k == 'paren':
            c, t = self.ex(e[1])
            return '(' + c + ')', t
        if k in ('name', 'comp') or (k == 'call' and self.is_designator(e)):
            code, s, rank = self.desig(e)
            t = {'real': 'r', 'integer': 'i', 'logical': 'l', 'character': 'c', 'type': 't'}.get(s.ftype)
            if t is None:
                raise Unsupported('type of ' + s.name)
            if rank > 0:
                if self.vars is None:
                    raise Unsupported('array in scalar context: ' + s.name)
                code = self.elem_ref(code, rank)
            return code, t
        if k == 'un':
            c, t = self.ex(e[2])
            if e[1] == '-':
                return '(-%s)' % c, t
            return '(!%s)' % c, 'l'
        if k == 'bin':
            op = e[1]
            lc, lt = self.ex(e[2])
            rc, rt = self.ex(e[3])
            if op == '**':
                if rt == 'i':
                    if lt == 'i':
                        return 'int(fipow(double(%s), %s))' % (lc, rc), 'i'
                    return 'fipow(%s, %s)' % (lc, rc), lt
                return 'frpow(%s, %s)' % (lc, rc), 'r'
            if op in ('+', '-', '*', '/'):
                t = 'r' if 'r' in (lt, rt) else 'i'
                return '(%s %s %s)' % (lc, op, rc), t
            if op in ('==', '!=') and 'c' in (lt, rt):
                return '(%sfseq(%s, %s))' % ('!' if op == '!=' else '', lc, rc), 'l'
            if op in ('==', '!=', '<', '<=', '>', '>='):
                return '(%s %s %s)' % (lc, op, rc), 'l'
            if op == '.and.':
                return '(%s && %s)' % (lc, rc), 'l'
            if op == '.or.':
                return '(%s || %s)' % (lc, rc), 'l'
            if op == '.eqv.':
                return '(bool(%s) == bool(%s))' % (lc, rc), 'l'
            if op == '.neqv.':
                return '(bool(%s) != bool(%s))' % (lc, rc), 'l'
            if op == '//':
                return '(std::string(%s) + std::string(%s))' % (lc, rc), 'c'
        if k == 'call':
            return self.ex_call(e)
        if k == 'ctor':
            if self.vars is None:
                raise Unsupported('array constructor in scalar context')
            xs = [self.ex(x) for x in e[1]]
            T = 'int' if all(t == 'i' for _, t in xs) else 'double'
            code = '[&]() { static %s _d[] = {%s}; return Fa<%s, 1>(_d, 1, %d); }()' % (T, ', '.join(c for c, _ in xs), T, len(xs))
            return self.elem_ref(code, 1), 'i' if T == 'int' else 'r'
        raise Unsupported('expr ' + str(k))

    def ex_call(self, e):
        f = e[1]
        args = e[2]
        if f[0] != 'name':
            raise Unsupported('call of non-name')
        n = f[1]
        sy = self.sym(n)
        if sy is not None and sy.ftype == 'character' and sy.dims is None and args and args[0] is not None and args[0][0] == 'range':
            a0 = args[0]
            lo = self.ex(a0[1])[0] if a0[1] is not None else '1'
            code = mangle(n)
            if a0[2] is None:
                return 'fsub_from(%s, %s)' % (code, lo), 'c'
            return 'fsub(%s, %s, %s)' % (code, lo, self.ex(a0[2])[0]), 'c'
        r = self.intrinsic(n, args)
        if r is not None:
            return r
        callee = self.find_callee(n)
        if callee is None or callee.kind != 'function':
            raise Unsupported('unknown function ' + n)
        self.add_callee(n, callee)
        rt = callee.rtype or next(d for d in callee.decls if d.name == (callee.result or callee.name))
        t = {'real': 'r', 'integer': 'i', 'logical': 'l'}[rt.ftype]
        return '%s(%s)' % (n, self.call_args(callee, args)), t

    def find_callee(self, n):
        if n in self.internal_names:
            host = self.host.R if self.host else self.R
            for r in host.internal:
                if r.name == n:
                    return r
        return find_routine(n, self.prefer())

    def add_callee(self, n, callee):
        if n not in self.internal_names:
            self.callees.append(n)

    # ------------------------------------------------------------ array expressions
    def elementwise(self, exprs_fn):
        """run exprs_fn() in elementwise mode; returns (result, hoists, nvars_used)"""
        sv, sh = self.vars, self.hoist
        self.vars = ['_i1', '_i2', '_i3', '_i4', '_i5', '_i6', '_i7']
        self.vars = [self.tmp('i') for _ in range(7)]
        self.hoist = []
        try:
            res = exprs_fn()
            hs = self.hoist
            vs = self.vars
        finally:
            self.vars, self.hoist = sv, sh
        return res, hs, vs

    def loops(self, hs, body, ind, vs, lead=None):
        """statements looping over the first hoisted operand's extents (or `lead` = (code, rank))."""
        if not hs and lead is None:
            raise Unsupported('no array operand')
        out = []
        decls = []
        for v, code, rank in hs:
            decls.append('const auto %s = fview(%s);' % (v, code))
        if lead is None:
            lv, lcode, lrank = hs[0]
            lead = (lv, lrank)
        lv, lrank = lead
        out.append(ind + '{')
        for d in decls:
            out.append(ind + '  ' + d)
        pad = ind + '  '
        for j in range(lrank - 1, -1, -1):
            out.append(pad + 'for (int %s = 1; %s <= %s.ext[%d]; ++%s)' % (vs[j], vs[j], lv, j, vs[j]))
            pad += '  '
        out.append(pad + body)
        out.append(ind + '}')
        return out

    def reduction(self, n, args):
        """sum/product/maxval/minval/any/all/count of an array expression -> scalar expression"""
        a0 = args[0]
        mask = None
        for a in args[1:]:
            if a[0] == 'kw' and a[1] == 'mask':
                mask = a[2]
            elif a[0] == 'kw':
                raise Unsupported(n + ' with ' + a[1])
            else:
                raise Unsupported(n + ' with dim')

        def build():
            c, t = self.ex(a0)
            mc = self.ex(mask)[0] if mask is not None else None
            return c, t, mc
        (c, t, mc), hs, vs = self.elementwise(build)
        if not hs:
            raise Unsupported(n + ' of a scalar')
        lv, lcode, lrank = hs[0]
        T = {'r': 'double', 'i': 'int', 'l': 'bool'}[t]
        init = {'sum': '%s(0)' % T, 'product': '%s(1)' % T, 'any': 'false', 'all': 'true', 'count': '0',
                'maxval': 'std::numeric_limits<%s>::lowest()' % T if t != 'l' else 'false',
                'minval': 'std::numeric_limits<%s>::max()' % T}[n]
        if n == 'maxval' and t == 'r':
            init = '-std::numeric_limits<double>::infinity()'
        if n == 'minval' and t == 'r':
            init = 'std::numeric_limits<double>::infinity()'
        RT_ = 'int' if n == 'count' else ('bool' if n in ('any', 'all') else T)
        upd = {'sum': '_acc = _acc + (%s);' % c, 'product': '_acc = _acc * (%s);' % c,
               'any': 'if (%s) _acc = true;' % c, 'all': 'if (!(%s)) _acc = false;' % c,
               'count': 'if (%s) ++_acc;' % c,
               'maxval': '{ const auto _x = %s; if (_x > _acc) _acc = _x; }' % c,
               'minval': '{ const auto _x = %s; if (_x < _acc) _acc = _x; }' % c}[n]
        if mc is not None:
            upd = 'if (%s) { %s }' % (mc, upd)
        code = '[&]() { '
        for v, cc, rk in hs:
            code += 'const auto %s = fview(%s); ' % (v, cc)
        code += '%s _acc = %s; ' % (RT_, init)
        pad = ''
        for j in range(lrank - 1, -1, -1):
            code += 'for (int %s = 1; %s <= %s.ext[%d]; ++%s) ' % (vs[j], vs[j], lv, j, vs[j])
        code += '{ %s } return _acc; }()' % upd
        return code, {'count': 'i', 'any': 'l', 'all': 'l'}.get(n, t)

    def locate(self, n, args):
        a0 = args[0]
        mask = None
        pos = [a for a in args[1:] if a[0] != 'kw']
        if len(pos) >= 1 and not (pos[0][0] == 'num' and pos[0][1] == '1'):
            raise Unsupported(n + ' with dim /= 1')
        if len(pos) >= 2:
            mask = pos[1]
        for a in args[1:]:
            if a[0] == 'kw' and a[1] == 'mask':
                mask = a[2]

        def build():
            c, t = self.ex(a0)
            mc = self.ex(mask)[0] if mask is not None else 'true'
            return c, mc
        (c, mc), hs, vs = self.elementwise(build)
        lv, lcode, lrank = hs[0]
        if lrank != 1:
            raise Unsupported(n + ' of a rank > 1 array')
        cmp = '<' if n == 'minloc' else '>'
        code = '[&]() { '
        for v, cc, rk in hs:
            code += 'const auto %s = fview(%s); ' % (v, cc)
        code += 'int _acc = 0; double _best = 0; for (int %s = 1; %s <= %s.ext[0]; ++%s) { if (%s) { const double _x = %s; if (_acc == 0 || _x %s _best) { _best = _x; _acc = %s; } } } return _acc; }()' % (vs[0], vs[0], lv, vs[0], mc, c, cmp, vs[0])
        return code, 'i'

    def intrinsic(self, n, args):
        A = lambda: [self.ex(a) for a in args]
        if n in ('sum', 'product', 'maxval', 'minval', 'any', 'all', 'count'):
            return self.reduction(n, args)
        if n in ('minloc', 'maxloc'):
            return self.locate(n, args)
        if n == 'abs':
            (c, t), = A()
            return 'std::abs(%s)' % c, t
        if n in ('sqrt', 'exp', 'log', 'log10', 'sin', 'cos', 'tan', 'asin', 'acos', 'atan', 'sinh', 'cosh', 'tanh'):
            (c, t), = A()
            return 'std::%s(%s)' % (n, c), 'r'
        if n == 'atan2':
            (a, _), (b, _) = A()
            return 'std::atan2(%s, %s)' % (a, b), 'r'
        if n in ('amin1', 'amax1', 'min0', 'max0'):
            n = n[1:4] if n.startswith('a') else n[:3]
        if n in ('max', 'min'):
            xs = A()
            allint = all(t == 'i' for _, t in xs)
            code = xs[0][0]
            for c, t in xs[1:]:
                if allint:
                    code = 'std::%s<int>(%s, %s)' % (n, code, c)
                else:
                    code = 'f%s2(%s, %s)' % (n, code, c)
            return code, 'i' if allint else 'r'
        if n in ('real', 'dble', 'float'):
            xs = [a for a in args if a[0] != 'kw']
            c, t = self.ex(xs[0])
            ct = 'double'
            if len(xs) > 1 and xs[1][0] == 'name' and xs[1][1] in ('real32', 'r_single'):
                ct = 'float'
            return 'static_cast<%s>(%s)' % (ct, c), 'r'
        if n == 'int':
            c, t = self.ex(args[0])
            return 'static_cast<int>(%s)' % c, 'i'
        if n == 'nint':
            c, t = self.ex(args[0])
            return 'fnint(%s)' % c, 'i'
        if n == 'floor':
            c, t = self.ex(args[0])
            return 'static_cast<int>(std::floor(%s))' % c, 'i'
        if n == 'ceiling':
            c, t = self.ex(args[0])
            return 'static_cast<int>(std::ceil(%s))' % c, 'i'
        if n == 'mod':
            (a, ta), (b, tb) = A()
            if ta == 'i' and tb == 'i':
                return '(%s %% %s)' % (a, b), 'i'
            return 'std::fmod(%s, %s)' % (a, b), 'r'
        if n == 'sign':
            (a, ta), (b, tb) = A()
            return 'fsign(%s, %s)' % (a, b), ta
        if n == 'epsilon':
            return 'std::numeric_limits<double>::epsilon()', 'r'
        if n == 'tiny':
            return 'std::numeric_limits<double>::min()', 'r'
        if n == 'huge':
            xt = self.ex(args[0])[1] if args else 'r'
            return ('2147483647' if xt == 'i' else 'std::numeric_limits<double>::max()'), xt
        if n == 'present':
            a = args[0]
            s = self.sym(a[1])
            if s.dims is not None and s.dummy and not (s.optional and self.dummy_kind(s) == 'alloc'):
                return '(%s.p != nullptr)' % mangle(a[1]), 'l'
            return '(%s_p != nullptr)' % mangle(a[1]), 'l'
        if n == 'allocated':
            c, s, r = self.desig(args[0])
            return '%s.allocated()' % c, 'l'
        if n == 'associated':
            if args[0][0] == 'name' and self.sym(args[0][1]) is not None and self.sym(args[0][1]).ftype == 'type' and self.sym(args[0][1]).dims is None:
                return '(%s != nullptr)' % mangle(args[0][1]), 'l'
            c, s, r = self.desig(args[0])
            if len(args) == 2 and args[1][0] == 'name' and args[1][1].startswith('empty_'):
                return '(%s.p == nullptr)' % c, 'l'
            if len(args) == 2:
                c2, _, _ = self.desig(args[1])
                return '(%s.p == %s.p)' % (c, c2), 'l'
            return '(%s.p != nullptr)' % c, 'l'
        if n == 'merge':
            (a, ta), (b, tb), (m, tm) = A()
            return '(%s ? %s : %s)' % (m, a, b), ta
        if n == 'size':
            c, s, r = self.desig(args[0])
            if len(args) == 2:
                return 'fsize(%s, %s)' % (c, self.ex(args[1])[0]), 'i'
            return 'fsize(%s)' % c, 'i'
        if n in ('ubound', 'lbound'):
            c, s, r = self.desig(args[0])
            if len(args) < 2:
                raise Unsupported(n + ' without dim')
            return '%s.%s(%s)' % (c, n, self.ex(args[1])[0]), 'i'
        if n in ('iand', 'ior', 'ieor'):
            (a, ta), (b, tb) = A()
            op = {'iand': '&', 'ior': '|', 'ieor': '^'}[n]
            return '(%s %s %s)' % (a, op, b), 'i'
        if n == 'ishft':
            (a, ta), (b, tb) = A()
            return '((%s) >= 0 ? (%s << (%s)) : (%s >> -(%s)))' % (b, a, b, a, b), 'i'
        if n == 'btest':
            (a, ta), (b, tb) = A()
            return '(((%s >> %s) & 1) != 0)' % (a, b), 'l'
        if n == 'trim':
            c, t = self.ex(args[0])
            return 'ftrim(%s)' % c, 'c'
        if n == 'adjustl':
            c, t = self.ex(args[0])
            return 'std::string(%s)' % c, 'c'
        if n == 'len_trim':
            c, t = self.ex(args[0])
            return 'flen_trim(%s)' % c, 'i'
        if n == 'len':
            c, t = self.ex(args[0])
            return 'int(std::string(%s).size())' % c, 'i'
        if n == 'index':
            (a, _), (b, _) = A()
            return 'findex(%s, %s)' % (a, b), 'i'
        if n == 'scan':
            xs = [self.ex(a)[0] for a in args if a[0] != 'kw']
            back = 'false'
            for a in args:
                if a[0] == 'kw' and a[1] == 'back':
                    back = self.ex(a[2])[0]
            if len(xs) > 2:
                back = xs[2]
            return 'fscan(%s, %s, %s)' % (xs[0], xs[1], back), 'i'
        if n in ('spread', 'reshape', 'transpose', 'maxloc', 'minloc', 'transfer', 'dot_product', 'matmul', 'shape', 'cshift', 'eoshift', 'pack'):
            raise Unsupported('intrinsic ' + n)
        return None

    # ------------------------------------------------------------ calls
    def call_args(self, callee, args):
        mark_allocs(callee)
        dummies = callee.args
        dsyms = {s.name: s for s in callee.decls}
        slots = {}
        pos = 0
        for a in args:
            if a[0] == 'kw':
                slots[a[1]] = a[2]
            else:
                slots[dummies[pos]] = a
                pos += 1
        out = []
        for d in dummies:
            ds = dsyms.get(d)
            if ds is None:
                raise Unsupported('dummy %s of %s undeclared' % (d, callee.name))
            a = slots.get(d)
            if a is None:
                if not ds.optional:
                    raise Unsupported('missing arg %s of %s' % (d, callee.name))
                out.append(self.absent(ds))
                continue
            out.append(self.actual(ds, a, callee))
        return ', '.join(out)

    def sect_contig(self, args, s):
        """True when the section s(args) occupies consecutive memory (whole-extent ranges in the leading dimensions, then one range
        of unit stride, then scalar subscripts only; a range spelled with the declared bounds of an explicit-shape dimension is whole)"""
        rng = [i for i, x in enumerate(args) if x is not None and x[0] == 'range']
        if not rng:
            return True
        if any(len(args[i]) > 3 and args[i][3] is not None for i in rng):
            return False
        if rng[0] > 0:
            return False
        for i in range(rng[0], rng[-1] + 1):
            if i not in rng:
                return False
        for i in rng[:-1]:
            x = args[i]
            if x[1] is None and x[2] is None:
                continue
            dd = s.dims[i] if i < len(s.dims) else None
            if dd is not None and dd[2] == 'e' and x[2] == dd[1] and (x[1] == dd[0] or (dd[0] is None and x[1] == ('num', '1'))):
                continue
            return False
        return True

    def absent(self, ds):
        if ds.dims is not None:
            if self.dummy_kind(ds) in ('ptr', 'alloc'):
                return 'nullptr'
            return '%s()' % self.fa_type(ds)
        return 'nullptr'

    def dummy_kind(self, ds):
        """'ptr' (explicit-shape / assumed-size: raw pointer), 'view' (assumed shape), 'alloc'"""
        if ds.dims is None:
            return None
        if ds.alloc and getattr(ds, 'realloc', False):
            return 'alloc'
        if ds.pointer or ds.alloc:
            return 'view'
        if all(d[2] == 'a' for d in ds.dims):
            return 'view'
        return 'ptr'

    def fa_type(self, s):
        return 'Fa<%s, %d>' % (ctype_of(s), len(s.dims))

    def actual(self, ds, a, callee):
        if ds.ftype == 'character':
            if ds.optional:
                if a[0] == 'name' and self.sym(a[1]) is not None and self.sym(a[1]).optional and self.sym(a[1]).dummy:
                    return '%s_p' % mangle(a[1])
                return 'tmpaddr(std::string(%s))' % self.ex(a)[0]
            return 'std::string(%s)' % self.ex(a)[0]
        if ds.ftype == 'type' and ds.dims is None:
            code, s, r = self.desig(a)
            if ds.optional:
                if a[0] == 'name' and s.optional and s.dummy:
                    return '%s_p' % mangle(a[1])
                return '&' + code
            return code
        if ds.dims is not None:
            kind = self.dummy_kind(ds)
            if a[0] == 'ctor' or not self.is_designator(a):
                raise Unsupported('array expression as actual argument')
            code, s, r = self.desig(a)
            if s.dims is None:
                # a scalar passed to an array dummy (address of the element)
                if kind == 'ptr':
                    return '&' + code
                raise Unsupported('scalar actual for assumed-shape dummy')
            whole = a[0] in ('name', 'comp')
            if kind == 'view':
                if s.dims is not None and r == 0:
                    raise Unsupported('element passed to assumed-shape dummy')
                return code
            if kind == 'alloc':
                if ds.optional:
                    if a[0] == 'name' and s.optional and s.dummy and self.dummy_kind(s) == 'alloc':
                        return '%s_p' % mangle(a[1])
                    return '&' + code
                return code
            # raw pointer
            if r == 0:
                return '&%s' % code
            if whole:
                if s.optional and s.dummy and s.dims is not None and s.alloc is False and self.dummy_kind(s) == 'ptr':
                    return '%s_p' % mangle(s.name)
                return '%s.p' % code
            if a[0] == 'call' and not self.sect_contig(a[2], s):
                # a non-contiguous section: Fortran passes a contiguous copy (copy-in, copy-out unless intent(in)); frt_pack
                # holds the copy until the end of the call's full-expression
                return 'frt_pack(%s, %s).ptr()' % (code, 'false' if ds.intent == 'in' else 'true')
            return '%s.p' % code
        # scalar dummy
        if ds.optional:
            if a[0] == 'name':
                s = self.sym(a[1])
                if s is not None and s.optional and s.dummy:
                    return '%s_p' % mangle(a[1])
            if self.is_designator(a) and not (ds.intent == 'in' and (ds.ftype == 'logical' or (self.sym(a[1]) is not None and a[0] == 'name' and (self.sym(a[1]).param or self.sym(a[1]).module)))):
                return '&' + self.desig(a)[0]
            c, t = self.ex(a)
            return 'tmpaddr(static_cast<%s>(%s))' % (ctype_of(ds), c)
        c, t = self.ex(a)
        return c

    # ------------------------------------------------------------ statements
    def cov_state(self, st):
        if self.cov is None:
            return True
        if st.kind == 'goto':
            return None
        vals = [self.cov.get(l) for l in range(st.line, st.end + 1)]
        if any(isinstance(v, int) and v > 0 for v in vals):
            return True
        if any(v == 0 for v in vals):
            return False
        return None

    def hdr_state(self, st):
        inner = [x.line for b in self.sub_blocks(st) for x in b]
        if st.kind in ('if', 'where'):
            inner += [ln for _, _, ln in st.branches if ln]
        if st.kind == 'select':
            inner += [ln for _, _, ln in st.cases if ln]
        last = (min(inner) - 1) if inner else st.end
        if self.cov is None:
            return True
        vals = [self.cov.get(l) for l in range(st.line, max(st.line, last) + 1)]
        if any(isinstance(v, int) and v > 0 for v in vals):
            return True
        if any(v == 0 for v in vals):
            return False
        return None

    def block_unexec(self, stmts):
        any0 = False
        for st in stmts:
            if st.kind in ('if', 'do', 'select', 'where'):
                h = self.hdr_state(st)
                if h is True:
                    return False
                for b in self.sub_blocks(st):
                    r = self.block_unexec(b)
                    if r is False:
                        return False
                    if r is True:
                        any0 = True
                if h is False:
                    any0 = True
            elif st.kind == 'if1':
                cs = self.cov_state(st)
                if cs is True:
                    return False
                if cs is False:
                    any0 = True
            else:
                cs = self.cov_state(st)
                if cs is True:
                    return False
                if cs is False:
                    any0 = True
        return True if any0 else None

    def sub_blocks(self, st):
        if st.kind in ('if', 'where'):
            return [b for _, b, _ in st.branches]
        if st.kind == 'do':
            return [st.body]
        if st.kind == 'select':
            return [b for _, b, _ in st.cases]
        return []

    def emit_block(self, stmts, ind):
        ok = self.block_unexec(stmts) is True and stmts
        if ok:
            return [ind + 'throw std::runtime_error("%s: lines %d-%d not ported (not run in the reference cases)");' %
                    (self.R.name, stmts[0].line, stmts[-1].end)]
        out = []
        for st in stmts:
            out += self.emit_stmt(st, ind)
        return out

    def emit_stmt(self, st, ind):
        try:
            return self._emit_stmt(st, ind)
        except Unsupported as e:
            self.warn.append('line %d: %s' % (st.line, e))
            return [ind + '/* F2C-UNSUPPORTED (line %d): %s */' % (st.line, e),
                    ind + 'throw std::runtime_error("%s: line %d not ported (%s)");' % (self.R.name, st.line, str(e).replace('"', "'"))]

    def _emit_stmt(self, st, ind):
        k = st.kind
        out = []
        if k == 'assign':
            return self.emit_assign(st, ind)
        if k == 'call':
            n = st.name
            if n in SKIP_CALLS:
                return []
            if n in THROW_CALLS:
                if self.sym('cmessage') is not None and self.sym('cmessage').ftype == 'character':
                    return [ind + 'throw std::runtime_error("%s: error exit (%s): " + ftrim(cmessage));' % (self.R.name, n)]
                return [ind + 'throw std::runtime_error("%s: error exit (%s)");' % (self.R.name, n)]
            if n == 'get_file_unit_number':
                return [ind + '%s = fio_new_unit();' % self.desig(st.args[0])[0]]
            if n == 'assign_file_unit':
                return [ind + '%s = fio_new_unit();' % self.desig(st.args[1])[0]]
            callee = self.find_callee(n)
            if callee is None:
                raise Unsupported('unknown routine ' + n)
            self.add_callee(n, callee)
            return [ind + '%s(%s);' % (n, self.call_args(callee, st.args))]
        if k == 'if':
            first = True
            for cnd, body, ln in st.branches:
                if cnd is not None:
                    c = self.ex(cnd)[0]
                    out.append(ind + ('if (%s) {' % c if first else '} else if (%s) {' % c))
                else:
                    out.append(ind + '} else {')
                first = False
                out += self.emit_block(body, ind + '  ')
            out.append(ind + '}')
            return out
        if k == 'if1':
            s = st.stmt
            if s.kind == 'call' and s.name in SKIP_CALLS:
                return []
            if s.kind in ('write', 'print') or s.kind in SKIP_STMTS:
                return []
            c = self.ex(st.cond)[0]
            inner = self._emit_stmt(s, '')
            if len(inner) == 1:
                return [ind + 'if (%s) %s' % (c, inner[0])]
            return [ind + 'if (%s) {' % c] + [ind + '  ' + x for x in inner] + [ind + '}']
        if k == 'where':
            return self.emit_where(st, ind)
        if k == 'where1':
            return self.emit_where(Stmt('where', st.line, st.end, cond=st.cond, branches=[(st.cond, [st.stmt], None)]), ind)
        if k == 'do':
            return self.emit_do(st, ind)
        if k == 'select':
            return self.emit_select(st, ind)
        if k == 'return':
            if self.R.kind == 'function':
                return [ind + 'return %s;' % mangle(self.R.result or self.R.name)]
            return [ind + 'return;']
        if k == 'exit':
            if st.arg:
                self.labels_exit.add(st.arg)
                return [ind + 'goto %s_exit;' % st.arg]
            return [ind + 'break;']
        if k == 'cycle':
            if st.arg:
                self.labels_cycle.add(st.arg)
                return [ind + 'goto %s_cycle;' % st.arg]
            return [ind + 'continue;']
        if k == 'stop':
            return [ind + 'throw std::runtime_error("%s: stop");' % self.R.name]
        if k in ('read', 'open', 'close', 'inquire', 'backspace', 'rewind'):
            return self.emit_io(st, ind)
        if k == 'nullify':
            for nm in re.findall(r'[a-z_][a-z0-9_]*', st.arg):
                sy = self.sym(nm)
                if sy is not None and sy.ftype == 'type' and sy.dims is None:
                    out.append(ind + '%s = nullptr;' % mangle(nm))
            return out
        if k in SKIP_STMTS:
            return []
        if k == 'deallocate':
            for it in st.items:
                if it.startswith('stat'):
                    continue
                c, s, r = self.desig(parse_expr(it))
                out.append(ind + '%s.deallocate();' % c)
            return out
        if k == 'allocate':
            for it in st.items:
                if it.startswith('stat') or it.startswith('source') or it.startswith('mold'):
                    continue
                e = parse_expr(it)
                c, s, r = self.desig(e[1]) if e[0] == 'call' else self.desig(e)
                if e[0] != 'call':
                    raise Unsupported('allocate without bounds')
                parts = []
                for d in e[2]:
                    if d[0] == 'range':
                        parts += [self.ex(d[1])[0], self.ex(d[2])[0]]
                    else:
                        parts += ['1', self.ex(d)[0]]
                out.append(ind + '%s.allocate(%s);' % (c, ', '.join(parts)))
            return out
        raise Unsupported('statement kind ' + k)

    def parse_io(self, text):
        t = text.strip()
        if not t.startswith('('):
            raise Unsupported('io statement without control list')
        j = match_paren(t, 0)
        ctrl = []
        for part in split_top(t[1:j], ','):
            part = part.strip()
            m = re.match(r'^([a-z_]+)\s*=\s*(.*)$', part)
            if m and not part.startswith("'"):
                ctrl.append(('kw', m.group(1), m.group(2).strip()))
            else:
                ctrl.append(('pos', part))
        items = [parse_expr(x.strip()) for x in split_top(t[j + 1:], ',') if x.strip()]
        return ctrl, items

    def io_expr(self, txt):
        return self.ex(parse_expr(txt))

    def emit_io(self, st, ind):
        k = st.kind
        ctrl, items = self.parse_io(st.arg)
        kw = {c[1]: c[2] for c in ctrl if c[0] == 'kw'}
        pos = [c[1] for c in ctrl if c[0] == 'pos']
        unit = kw.get('unit') or (pos[0] if pos else None)
        iostat = kw.get('iostat')
        out = []

        def status(expr):
            if iostat:
                return ind + '%s = %s;' % (self.io_expr(iostat)[0], expr)
            return ind + '{ const int _st = %s; if (_st != 0) throw std::runtime_error("%s: I/O error line %d"); }' % (expr, self.R.name, st.line)
        if k == 'open':
            f = self.io_expr(kw['file'])[0]
            out.append(status('fio_open(%s, %s)' % (self.io_expr(unit)[0], f)))
            if 'iomsg' in kw:
                out.append(ind + '%s = "";' % self.io_expr(kw['iomsg'])[0])
            return out
        if k == 'close':
            return [ind + 'fio_close(%s);' % self.io_expr(unit)[0]]
        if k == 'rewind':
            return [ind + 'fio_rewind(%s);' % self.io_expr(unit)[0]]
        if k == 'backspace':
            return [ind + 'fio_backspace(%s);' % self.io_expr(unit)[0]]
        if k == 'inquire':
            return [ind + '%s = fio_exists(%s);' % (self.io_expr(kw['exist'])[0], self.io_expr(kw['file'])[0])]
        # read
        fmt = pos[1] if len(pos) > 1 else kw.get('fmt', '*')
        if fmt.strip() == '*':
            fcode = '"*"'
        else:
            fcode = self.io_expr(fmt)[0]
        ucode, ut = self.io_expr(unit) if unit.strip() != '*' else ('5', 'i')
        out.append(ind + '{ FRead _r(%s, %s);' % (ucode, fcode))
        for it in items:
            out += self.read_item(it, ind + '  ')
        if iostat:
            out.append(ind + '  %s = _r.finish(); }' % self.io_expr(iostat)[0])
        else:
            out.append(ind + '  const int _st = _r.finish(); if (_st != 0) throw std::runtime_error("%s: read error line %d"); }' % (self.R.name, st.line))
        return out

    def read_item(self, it, ind):
        if it[0] == 'implied':
            parts = it[1]
            ki = next(i for i, x in enumerate(parts) if x is not None and x[0] == 'kw')
            body_items = parts[:ki]
            v, lo = parts[ki][1], parts[ki][2]
            hi = parts[ki + 1]
            step = parts[ki + 2] if len(parts) > ki + 2 else None
            vn = mangle(v)
            out = [ind + 'for (%s = %s; %s <= %s; %s += %s) {' % (vn, self.ex(lo)[0], vn, self.ex(hi)[0], vn, self.ex(step)[0] if step else '1')]
            for b in body_items:
                out += self.read_item(b, ind + '  ')
            out.append(ind + '}')
            return out
        code, sy, rank = self.desig(it)
        if rank == 0:
            return [ind + '_r.get(%s);' % code]
        v = self.tmp('v')
        vs = [self.tmp('i') for _ in range(rank)]
        out = [ind + '{ const auto %s = fview(%s);' % (v, code)]
        pad = ind + '  '
        for j in range(rank - 1, -1, -1):
            out.append(pad + 'for (int %s = 1; %s <= %s.ext[%d]; ++%s)' % (vs[j], vs[j], v, j, vs[j]))
            pad += '  '
        out.append(pad + '_r.get(%s.at(%s));' % (v, ', '.join(vs)))
        out.append(ind + '}')
        return out

    def emit_do(self, st, ind):
        out = []
        lab = st.label
        if st.mode == 'for':
            v = mangle(st.var)
            lo = self.ex(st.lo)[0]
            hi = self.ex(st.hi)[0]
            te = self.tmp('e')
            if st.step is None:
                out.append(ind + '{ const int %s = %s;' % (te, hi))
                out.append(ind + 'for (%s = %s; %s <= %s; ++%s) {' % (v, lo, v, te, v))
            else:
                sc, _ = self.ex(st.step)
                ts = self.tmp('s')
                out.append(ind + '{ const int %s = %s; const int %s = %s;' % (te, hi, ts, sc))
                out.append(ind + 'for (%s = %s; %s > 0 ? %s <= %s : %s >= %s; %s += %s) {' % (v, lo, ts, v, te, v, te, v, ts))
        elif st.mode == 'while':
            out.append(ind + '{ while (%s) {' % self.ex(st.cond)[0])
        else:
            out.append(ind + '{ for (;;) {')
        out += self.emit_block(st.body, ind + '  ')
        if lab and lab in self.labels_cycle:
            out.append(ind + '  %s_cycle:;' % lab)
        out.append(ind + '} }')
        if lab and lab in self.labels_exit:
            out.append(ind + '%s_exit:;' % lab)
        return out

    def emit_select(self, st, ind):
        out = []
        c, t = self.ex(st.expr)
        tv = self.tmp('c')
        out.append(ind + '{ const auto %s = %s;' % (tv, c))
        first = True
        for sel, body, ln in st.cases:
            if sel is None:
                cnd = None
            else:
                conds = []
                for it in sel:
                    if it[0] == 'val':
                        if t == 'c':
                            conds.append('fseq(%s, %s)' % (tv, self.ex(it[1])[0]))
                        else:
                            conds.append('%s == %s' % (tv, self.ex(it[1])[0]))
                    else:
                        parts = []
                        if it[1] is not None:
                            parts.append('%s >= %s' % (tv, self.ex(it[1])[0]))
                        if it[2] is not None:
                            parts.append('%s <= %s' % (tv, self.ex(it[2])[0]))
                        conds.append('(' + ' && '.join(parts) + ')')
                cnd = ' || '.join(conds)
            if cnd is None:
                out.append(ind + '%s {' % ('else' if not first else ''))
            else:
                out.append(ind + '%sif (%s) {' % ('else ' if not first else '', cnd))
            first = False
            out += self.emit_block(body, ind + '  ')
            out.append(ind + '}')
        out.append(ind + '}')
        return out

    # assignments ------------------------------------------------------
    def emit_assign(self, st, ind):
        lhs, rhs = st.lhs, st.rhs
        if st.ptr:
            return self.emit_ptr_assign(lhs, rhs, ind)
        if lhs[0] == 'call' and any(a is not None and a[0] == 'name' and self.sym(a[1]) is not None and self.sym(a[1]).dims is not None and self.sym(a[1]).ftype == 'integer' for a in lhs[2]):
            return self.emit_vector_subscript_assign(lhs, rhs, ind)
        if rhs[0] == 'call' and rhs[1] == ('name', 'pack'):
            return self.emit_pack(lhs, rhs, ind)
        lc, ls, lr = self.desig(lhs)
        if lr == 0:
            if ls.ftype == 'type':
                rc, rs, rr = self.desig(rhs)
                return [ind + '%s = %s;' % (lc, rc)]
            rc, rt = self.ex(rhs)
            if ls.ftype == 'integer' and rt == 'r':
                rc = 'static_cast<int>(%s)' % rc
            return [ind + '%s = %s;' % (lc, rc)]
        return self.emit_array_assign(lhs, lc, ls, lr, rhs, ind)

    def emit_ptr_assign(self, lhs, rhs, ind):
        if lhs[0] == 'call' and any(a is not None and a[0] == 'range' for a in lhs[2]):
            # bounds remapping: lhs(lo1:hi1, lo2:hi2) => contiguous rhs
            lc0, ls0, _ = self.desig(lhs[1])
            rc, rs, rr = self.desig(rhs)
            parts = []
            for a in lhs[2]:
                parts += [self.ex(a[1])[0], self.ex(a[2])[0]]
            return [ind + '%s.point(Fa<%s, %d>(%s.p, %s));' % (lc0, ctype_of(ls0), len(lhs[2]), rc, ', '.join(parts))]
        if lhs[0] == 'name' and self.sym(lhs[1]) is not None and self.sym(lhs[1]).ftype == 'type' and self.sym(lhs[1]).dims is None:
            if rhs[0] == 'name' and rhs[1] == 'null':
                return [ind + '%s = nullptr;' % mangle(lhs[1])]
            rc, rs, rr = self.desig(rhs)
            if rc.startswith('(*') and rc.endswith(')'):
                return [ind + '%s = %s;' % (mangle(lhs[1]), rc[2:-1])]
            return [ind + '%s = &%s;' % (mangle(lhs[1]), rc)]
        lc, ls, lr = self.desig(lhs)
        if rhs[0] == 'name' and rhs[1] == 'null':
            return [ind + '%s = {};' % lc]
        rc, rs, rr = self.desig(rhs)
        if not ls.alloc:
            raise Unsupported('pointer assignment to non-pointer')
        if lhs[0] == 'name' and ls.dummy:
            raise Unsupported('pointer assignment to a pointer dummy argument')
        return [ind + '%s.point(%s);' % (lc, rc)]

    def emit_array_assign(self, lhs, lc, ls, lr, rhs, ind):
        def build():
            c, t = self.ex(rhs)
            return c, t
        (rc, rt), hs, vs = self.elementwise(build)
        lv = self.tmp('l')
        hs = [(lv, lc, lr)] + hs
        out = self.loops(hs, '%s.at(%s) = %s;' % (lv, ', '.join(vs[:lr]), rc), ind, vs, lead=(lv, lr))
        # conservative alias handling: same array on both sides -> go through a temporary
        lbase = re.search(r'[A-Za-z_][\w.]*', lc).group(0)
        if any((re.search(r'[A-Za-z_][\w.]*', h[1]) is not None and re.search(r'[A-Za-z_][\w.]*', h[1]).group(0) == lbase) and h[1] != lc for h in hs[1:]):
            tv = self.tmp('tmp')
            body = '%s[%s] = %s;' % (tv, '_pos', rc)
            out = [ind + '{']
            for v, code, rk in hs:
                out.append(ind + '  const auto %s = fview(%s);' % (v, code))
            out.append(ind + '  std::vector<%s> %s(%s.size());' % (ctype_of(ls), tv, lv))
            pad = ind + '  '
            out.append(pad + 'long _pos = 0;')
            for j in range(lr - 1, -1, -1):
                out.append(pad + 'for (int %s = 1; %s <= %s.ext[%d]; ++%s)' % (vs[j], vs[j], lv, j, vs[j]))
                pad += '  '
            out.append(pad + '%s[_pos++] = %s;' % (tv, rc))
            pad = ind + '  '
            out.append(pad + '_pos = 0;')
            for j in range(lr - 1, -1, -1):
                out.append(pad + 'for (int %s = 1; %s <= %s.ext[%d]; ++%s)' % (vs[j], vs[j], lv, j, vs[j]))
                pad += '  '
            out.append(pad + '%s.at(%s) = %s[_pos++];' % (lv, ', '.join(vs[:lr]), tv))
            out.append(ind + '}')
        return out

    def emit_vector_subscript_assign(self, lhs, rhs, ind):
        """x(:, idx) = scalar  with idx an integer array (vector subscript)"""
        if rhs[0] in ('name', 'call') and self.is_designator(rhs) and self.desig(rhs)[2] > 0:
            raise Unsupported('array right-hand side with a vector subscript')
        base, bs, br = self.desig(lhs[1])
        rc, rt = self.ex(rhs)
        out = [ind + '{']
        idx = []
        pad = ind + '  '
        for d, a in enumerate(lhs[2]):
            v = self.tmp('i')
            if a is not None and a[0] == 'range':
                lo = self.ex(a[1])[0] if a[1] is not None else '%s.lbound(%d)' % (base, d + 1)
                hi = self.ex(a[2])[0] if a[2] is not None else '%s.ubound(%d)' % (base, d + 1)
                out.append(pad + 'for (int %s = %s; %s <= %s; ++%s)' % (v, lo, v, hi, v))
                idx.append(v)
            elif a[0] == 'name' and self.sym(a[1]).dims is not None:
                vc = self.desig(a)[0]
                out.append(pad + 'for (int %s = 1; %s <= %s.ext[0]; ++%s)' % (v, v, vc, v))
                idx.append('%s.at(%s)' % (vc, v))
            else:
                idx.append(self.ex(a)[0])
                continue
            pad += '  '
        out.append(pad + '%s(%s) = %s;' % (base, ', '.join(idx), rc))
        out.append(ind + '}')
        return out

    def emit_pack(self, lhs, rhs, ind):
        """x = pack([(l, l=1, n)], mask): the indices where the rank-1 mask holds (x is allocatable)"""
        a0 = rhs[2][0]
        mask = next((a[2] for a in rhs[2] if a[0] == 'kw' and a[1] == 'mask'), rhs[2][1] if len(rhs[2]) > 1 else None)
        if a0[0] != 'ctor' or len(a0[1]) != 1 or a0[1][0][0] != 'implied' or mask is None:
            raise Unsupported('pack form')
        lc, ls, lr = self.desig(lhs)

        def build():
            return self.ex(mask)[0]
        mc, hs, vs = self.elementwise(build)
        lv, lcode, lrank = hs[0]
        out = [ind + '{']
        for v, cc, rk in hs:
            out.append(ind + '  const auto %s = fview(%s);' % (v, cc))
        out.append(ind + '  std::vector<int> _pk;')
        out.append(ind + '  for (int %s = 1; %s <= %s.ext[0]; ++%s) if (%s) _pk.push_back(%s);' % (vs[0], vs[0], lv, vs[0], mc, vs[0]))
        out.append(ind + '  %s.allocate(1, int(_pk.size()));' % lc)
        out.append(ind + '  for (std::size_t _q = 0; _q < _pk.size(); ++_q) %s(int(_q) + 1) = _pk[_q];' % lc)
        out.append(ind + '}')
        return out

    def emit_where(self, st, ind):
        out = []
        # masks: first branch cond, then elsewhere(mask) / elsewhere
        prev = []
        for cnd, body, ln in st.branches:
            for s in body:
                if s.kind != 'assign':
                    raise Unsupported('non-assignment in where')
                lc, ls, lr = self.desig(s.lhs)

                def build():
                    m = self.ex(cnd)[0] if cnd is not None else 'true'
                    pm = [self.ex(p)[0] for p in prev]
                    r = self.ex(s.rhs)[0]
                    return m, pm, r
                (m, pm, r), hs, vs = self.elementwise(build)
                lv = self.tmp('l')
                hs = [(lv, lc, lr)] + hs
                cond = ' && '.join(['(%s)' % m] + ['!(%s)' % p for p in pm])
                out += self.loops(hs, 'if (%s) %s.at(%s) = %s;' % (cond, lv, ', '.join(vs[:lr]), r), ind, vs, lead=(lv, lr))
            if cnd is not None:
                prev.append(cnd)
        return out

    # ------------------------------------------------------------ routine
    def signature(self, name=None):
        R = self.R
        ps = []
        for a in R.args:
            s = self.tab.get(a)
            if s is None:
                raise Unsupported('dummy %s undeclared in %s' % (a, R.name))
            nm = mangle(a)
            if s.ftype == 'type' and s.dims is None:
                ps.append('%s%s %s' % (s.tname, '*' if s.optional else '&', nm + ('_p' if s.optional else '')))
                continue
            if s.ftype == 'character':
                ps.append('std::string* %s_p' % nm if s.optional else 'std::string %s' % nm)
                continue
            ct = ctype_of(s)
            if s.dims is not None:
                kind = self.dummy_kind(s)
                if kind == 'ptr':
                    ps.append('%s* %s_p' % (ct, nm))
                elif kind == 'alloc':
                    if s.optional:
                        ps.append('Fal<%s, %d>* %s_p' % (ct, len(s.dims), nm))
                    else:
                        ps.append('Fal<%s, %d>& %s' % (ct, len(s.dims), nm))
                else:
                    ps.append('Fa<%s, %d> %s_a' % (ct, len(s.dims), nm))
            elif s.optional:
                ps.append('%s* %s_p' % (ct, nm))
            elif s.intent == 'in' or s.param or (s.intent is None and a not in self.assigned_dummies()):
                ps.append('%s %s' % (ct, nm))
            else:
                ps.append('%s& %s' % (ct, nm))
        if R.kind == 'function':
            rt = ctype_of(self.tab[R.result or R.name])
        else:
            rt = 'void'
        return '%s %s(%s)' % (rt, name or R.name, ', '.join(ps))

    def routine_text(self, r):
        out = []

        def walk(stmts):
            for st in stmts:
                if st.kind == 'call':
                    out.append(st.name)
                out.append(getattr(st, 'text', '') or '')
                for b in self.sub_blocks(st):
                    walk(b)
                if st.kind == 'do':
                    walk(st.body)
                if st.kind == 'if1':
                    walk([st.stmt])
        walk(r.body)
        return ' '.join(out)

    def assigned_dummies(self):
        if not hasattr(self, '_assigned'):
            names = set()

            def walk(stmts):
                for st in stmts:
                    if st.kind == 'assign':
                        e = st.lhs
                        while e[0] in ('call', 'comp'):
                            e = e[1]
                        if e[0] == 'name':
                            names.add(e[1])
                    elif st.kind == 'do' and st.mode == 'for':
                        names.add(st.var)
                        walk(st.body)
                    elif st.kind in ('if', 'where', 'select'):
                        for b in self.sub_blocks(st):
                            walk(b)
                    elif st.kind == 'if1':
                        walk([st.stmt])
                    elif st.kind == 'do':
                        walk(st.body)
                    elif st.kind == 'call':
                        for a in st.args:
                            if a is not None and a[0] == 'name':
                                names.add(a[1])   # possibly intent(out)
            walk(self.R.body)
            self._assigned = names
        return self._assigned

    def dim_exprs(self, s):
        """list of (lo_code, hi_code) for an explicit-shape declaration"""
        res = []
        for d in s.dims:
            if d[2] == 'e':
                lo = self.ex(d[0])[0] if d[0] is not None else '1'
                res.append((lo, self.ex(d[1])[0]))
            elif d[2] == '*':
                res.append(('1', '1000000000'))
            elif d[2] == 'a':
                lo = self.ex(d[0])[0] if d[0] is not None else '1'
                res.append((lo, None))
            else:
                raise Unsupported('dim kind')
        return res

    def prologue(self, ind):
        R = self.R
        out = []
        for a in R.args:
            s = self.tab[a]
            if s.dims is None or s.ftype == 'type' and False:
                continue
            nm = mangle(a)
            kind = self.dummy_kind(s)
            n = len(s.dims)
            if kind == 'ptr':
                des = self.dim_exprs(s)
                out.append(ind + 'Fa<%s, %d> %s(%s_p, %s);' % (ctype_of(s), n, nm, nm, ', '.join('%s, %s' % d for d in des)))
            elif kind == 'view':
                los = [self.ex(d[0])[0] if d[0] is not None else '1' for d in s.dims]
                if s.pointer or s.alloc:
                    out.append(ind + 'Fa<%s, %d> %s = %s_a;' % (ctype_of(s), n, nm, nm))
                else:
                    out.append(ind + 'Fa<%s, %d> %s = %s_a.rebase(%s);' % (ctype_of(s), n, nm, nm, ', '.join(los)))
        return out

    def local_decl(self, s):
        nm = mangle(s.name)
        if s.ftype == 'character':
            if s.param:
                return 'const std::string %s = %s;' % (nm, self.ex(parse_expr(s.init))[0])
            ln = None
            if s.charlen:
                ln = re.sub(r'^len\s*=\s*', '', s.charlen.strip())
                try:
                    ln = self.ex(parse_expr(ln))[0] if ln != '*' else None
                except Exception:
                    ln = None
            return 'std::string %s%s;' % (nm, '(%s, \' \')' % ln if ln else '')
        ct = ctype_of(s)
        if s.dims is None:
            if s.ftype == 'type':
                if s.pointer:
                    return '%s* %s = nullptr;' % (ct, nm)
                return '%s %s;' % (ct, nm)
            if s.param:
                init = self.ex(parse_expr(s.init))[0]
                if ct == 'lg':
                    ct = 'bool'
                return 'constexpr %s %s = %s;' % (ct, nm, init) if ct in ('int', 'double', 'bool', 'float') else 'const %s %s = %s;' % (ct, nm, init)
            if s.init is not None:
                init = self.ex(parse_expr(s.init))[0]
                return 'static %s %s = %s;' % (ct, nm, init)
            if s.ftype == 'logical':
                return '[[maybe_unused]] lg %s = 1;  // uninitialised logicals are .true. in the reference build' % nm
            return '[[maybe_unused]] %s %s = uninit_value<%s>();' % (ct, nm, ct)
        n = len(s.dims)
        if s.alloc:
            return '[[maybe_unused]] Fal<%s, %d> %s;' % (ct, n, nm)
        if s.param:
            vals = self.array_init_values(s)
            return 'static const %s %s_data[] = {%s}; [[maybe_unused]] const Fa<%s, %d> %s = Fa<%s, %d>(const_cast<%s*>(%s_data), %s);' % (
                ct, nm, ', '.join(vals), ct, n, nm, ct, n, ct, nm, ', '.join('%s, %s' % d for d in self.dim_exprs(s)))
        if getattr(s, 'data', None) or s.init:
            vals = self.array_init_values(s)
            return 'static %s %s_data[] = {%s}; [[maybe_unused]] Fa<%s, %d> %s(%s_data, %s);' % (
                ct, nm, ', '.join(vals), ct, n, nm, nm, ', '.join('%s, %s' % d for d in self.dim_exprs(s)))
        des = self.dim_exprs(s)
        return '[[maybe_unused]] Fal<%s, %d> %s; %s.allocate(%s);' % (ct, n, nm, nm, ', '.join('%s, %s' % d for d in des))

    def array_init_values(self, s):
        if getattr(s, 'data', None):
            out = []
            for v in s.data:
                m = re.match(r'^(\d+)\*(.*)$', v)
                if m:
                    out += [self.ex(parse_expr(m.group(2)))[0]] * int(m.group(1))
                else:
                    out.append(self.ex(parse_expr(v))[0])
            return out
        return self.ctor_values(parse_expr(s.init))

    def ctor_values(self, e):
        if e[0] == 'call' and e[1] == ('name', 'reshape'):
            order = [a[2] for a in e[2] if a[0] == 'kw' and a[1] == 'order']
            if order:
                return self.reorder(self.ctor_values(e[2][0]), e[2][1], order[0])
            if len(e[2]) != 2:
                raise Unsupported('reshape with pad')
            e = e[2][0]
        if e[0] != 'ctor':
            raise Unsupported('array parameter initialiser')
        out = []
        for x in e[1]:
            if x[0] == 'name' and self.sym(x[1]) is not None and self.sym(x[1]).dims is not None:
                out += self.array_init_values(self.sym(x[1]))
            else:
                out.append(self.ex(x)[0])
        return out

    def reorder(self, vals, shape, order):
        """RESHAPE(vals, shape, ORDER=order): the values in the array's memory order (first subscript fastest)"""
        try:
            n = [int(v) for v in self.ctor_values(shape)]
            o = [int(v) - 1 for v in self.ctor_values(order)]
        except ValueError:
            raise Unsupported('reshape with a non-literal shape or order')
        stride = [1] * len(n)
        for d in range(1, len(n)):
            stride[d] = stride[d - 1] * n[d - 1]
        if len(vals) != stride[-1] * n[-1] or sorted(o) != list(range(len(n))):
            raise Unsupported('reshape: sizes do not match')
        out = [None] * len(vals)
        for i, v in enumerate(vals):
            p = 0
            for d in o:  # subscript o[0] varies fastest in the source
                i, r = divmod(i, n[d])
                p += r * stride[d]
            out[p] = v
        return out

    def emit(self, as_lambda=False):
        R = self.R
        ind = '  '
        lines = []
        sig = self.signature()
        body = []
        body += self.prologue(ind)
        locs = [s for s in R.decls if not s.dummy and s.name != (R.result or R.name) and s.module is None]
        for s in [x for x in locs if x.param] + [x for x in locs if not x.param]:
            try:
                d = self.local_decl(s)
            except Unsupported as e:
                body.append(ind + '/* F2C-UNSUPPORTED: %s */' % e)
                self.warn.append(str(e))
                continue
            if d:
                body.append(ind + d)
        if R.kind == 'function':
            s = self.tab[R.result or R.name]
            body.append(ind + '%s %s = uninit_value<%s>();' % (ctype_of(s), mangle(R.result or R.name), ctype_of(s)))
        # internal procedures as lambdas
        ilines = []
        order = []
        pending = list(R.internal)
        while pending:
            progressed = False
            for r2 in list(pending):
                others = [x.name for x in pending if x is not r2]
                txt2 = self.routine_text(r2)
                if not any(re.search(r'\b%s\b' % re.escape(o), txt2) for o in others):
                    order.append(r2)
                    pending.remove(r2)
                    progressed = True
            if not progressed:
                order += pending
                break
        for r2 in order:
            g2 = Gen(r2, self.cov, host=self)
            l2 = g2.emit(as_lambda=True)
            self.tmpn = max(self.tmpn, g2.tmpn)
            ilines += l2
            self.callees += g2.callees
            self.warn += g2.warn
            for m, nm in g2.used_mods.items():
                self.used_mods.setdefault(m, []).extend(nm)
            for m, nm in g2.uses_ns.items():
                self.uses_ns.setdefault(m, []).extend(nm)
        bl = self.emit_block(R.body, ind)
        text = '\n'.join(bl + ilines)
        usings = []
        if not as_lambda:
            for mod, names in self.uses_ns.items():
                used = [n for n in dict.fromkeys(names) if re.search(r'(?<![\w.])%s(?!\w)' % re.escape(mangle(n[0])), text + '\n'.join(body))]
                for local, orig in used:
                    ns = MODRENAME.get(mod, mod)
                    if local == orig:
                        usings.append(ind + 'using %s::%s;' % (ns, mangle(orig)))
                    else:
                        usings.append(ind + 'const auto& %s = %s::%s;' % (mangle(local), ns, mangle(orig)))
                    self.used_mods.setdefault(mod, []).append(orig)
        if as_lambda:
            ps = sig[sig.index('(') + 1:sig.rindex(')')]
            rt = sig.split(' ')[0]
            lines.append(ind + 'auto %s = [&](%s) -> %s {' % (R.name, ps, rt))
            lines += [ind + l for l in body] + [ind + l for l in bl]
            if R.kind == 'function':
                lines.append(ind + '  return %s;' % mangle(R.result or R.name))
            lines.append(ind + '};')
            return lines
        lines.append('// %s (%s lines %d-%d)' % (R.name, os.path.basename(R.file), R.first, R.last))
        lines.append(sig + ' {')
        lines += usings + body + ilines + bl
        if R.kind == 'function':
            lines.append(ind + 'return %s;' % mangle(R.result or R.name))
        lines.append('}')
        return lines


# ------------------------------------------------------------------ driver
def type_init_code(init, modname, hdr_mods):
    """C++ for a component's default initialisation (names resolved through the module's use statements)"""
    return type_expr_code(parse_expr(init), modname, hdr_mods)


def type_expr_code(ast, modname, hdr_mods):
    R = Routine()
    R.name = modname
    R.module = modname
    R.file = find_module(modname)
    R.decls = []
    R.uses = []
    g = Gen(R, None)
    code = g.ex(ast)[0]
    for nm, sy in g.own.items():   # parameters of the module itself
        if sy.param and sy.init and re.search(r'(?<![\w.])%s(?!\w)' % re.escape(mangle(nm)), code):
            code = re.sub(r'(?<![\w.:])%s(?!\w)' % re.escape(mangle(nm)), '(' + g.ex(parse_expr(sy.init))[0] + ')', code)
    for mod, names in g.uses_ns.items():
        for local, orig in names:
            if re.search(r'(?<![\w.])%s(?!\w)' % re.escape(mangle(local)), code):
                code = re.sub(r'(?<![\w.:])%s(?!\w)' % re.escape(mangle(local)), '%s::%s' % (MODRENAME.get(mod, mod), mangle(orig)), code)
                hdr_mods.setdefault(mod, []).append(orig)
    return code


def struct_decl(tname, comps, modname=None, hdr_mods=None):
    out = ['struct %s {' % tname]
    if hdr_mods is None:
        hdr_mods = {}
    for c in comps:
        ct = ctype_of(c)
        if c.ftype == 'character':
            out.append('  std::string %s;' % mangle(c.name))
            continue
        if c.dims is not None:
            n = len(c.dims)
            if c.alloc:
                out.append('  Fal<%s, %d> %s;' % (ct, n, mangle(c.name)))
            elif c.dims and all(d[2] == 'e' for d in c.dims) and not c.pointer:
                # fixed-size array component: owns its storage
                bounds = []
                for d in c.dims:
                    bounds.append(type_expr_code(d[0], modname, hdr_mods) if d[0] is not None else '1')
                    bounds.append(type_expr_code(d[1], modname, hdr_mods))
                if c.init is not None:
                    iv = type_init_code(c.init, modname, hdr_mods)
                    iv = {'true': '1', 'false': '0'}.get(iv, iv)
                else:
                    iv = 'frt_uninit<%s>()' % ct
                out.append('  Fal<%s, %d> %s = fal_make<%s, %d>(%s, %s);' % (ct, n, mangle(c.name), ct, n, iv, ', '.join(bounds)))
            else:
                out.append('  Fa<%s, %d> %s;' % (ct, n, mangle(c.name)))
        elif c.ftype == 'type':
            out.append('  %s %s;' % (ct, mangle(c.name)))
        else:
            init = ''
            if c.init is not None:
                try:
                    init = ' = ' + type_init_code(c.init, modname, hdr_mods)
                except Exception as e:
                    print('WARN type %s component %s: init %s not translated (%s)' % (tname, c.name, c.init, e))
                    init = ''
            if ct == 'lg':
                ct = 'lg'
            out.append('  %s %s%s;' % (ct, mangle(c.name), init))
    out.append('};')
    return out


def translate(rname):
    R = find_routine(rname)
    if R is None:
        raise SystemExit('no routine ' + rname)
    cov = coverage(R.file)
    g = Gen(R, cov)
    lines = g.emit()
    return g, lines


MODNEED = {}


# modules whose C++ mirror lives under another name (a full, generated copy, independent of the UM mirror
# other kernels use): module -> mirror namespace/header name
MODRENAME = {'radiation_config_mod': 'radiation_config_mod_all', 'gas_calc_all_mod': 'gas_calc_all_soc',
             'aerosol_config_mod': 'aerosol_config_mod_soc', 'tuning_segments_mod': 'tuning_segments_mod_soc'}


def modpath(m):
    if m in MODRENAME:
        return inc('physics/socrates/modules/%s.hpp' % MODRENAME[m])
    for d in ('socrates', 'jules', 'um'):
        if find_header(d + '/modules', m + '.hpp'):
            return inc('physics/%s/modules/%s.hpp' % (d, m))
    return inc('physics/socrates/modules/%s.hpp' % m)


def soc_inc(stem):
    """include path of the header of a translated file: socrates/ or interfaces/socrates_interface/"""
    return inc('physics/socrates/%s.hpp' % stem)


def main():
    outdir = sys.argv[1]
    roots = sys.argv[2:]
    os.makedirs(outdir, exist_ok=True)
    tpaths = set()
    for sub in ('socrates/radiance_core', 'socrates/interface_core', 'socrates/illumination', 'socrates/cosp_control'):
        d = os.path.join(WORK, sub)
        for fn in os.listdir(d):
            if fn.endswith('.f90'):
                tpaths.add(os.path.join(d, fn))
    load_types(sorted(tpaths))
    skipf = os.path.join(outdir, 'skip.txt')
    if not os.path.exists(skipf):
        skipf = find_header('socrates', 'skip.txt')
    skip = set(open(skipf).read().split()) if skipf else set()
    done = {}
    work = list(roots)
    byfile = collections.OrderedDict()
    while work:
        n = work.pop(0)
        if n in done or n in skip:
            continue
        R = find_routine(n)
        if R is None:
            print('NO ROUTINE', n)
            continue
        try:
            g, lines = translate(n)
        except Exception as ex:
            import traceback
            print('FAILED', n, type(ex).__name__, ex)
            traceback.print_exc()
            continue
        done[n] = g
        stem = os.path.basename(R.file)[:-4]
        byfile.setdefault(stem, []).append((n, g, lines))
        for c in g.callees:
            if c not in done and c not in work:
                work.append(c)
        for w in g.warn:
            print('WARN %s: %s' % (n, w))
    # write
    for stem, items in byfile.items():
        mods = collections.OrderedDict()
        for n, g, lines in items:
            for m, nm in g.used_mods.items():
                mods.setdefault(m, []).extend(nm)
        for m in mods:
            MODNEED.setdefault(m, set()).update(mods[m])
        hdr_incs = collections.OrderedDict()
        for n, g, lines in items:
            for c in g.callees:
                cr = find_routine(c)
                if cr is not None:
                    cs = os.path.basename(cr.file)[:-4]
                    if cs != stem:
                        hdr_incs[cs] = 1
        # types needed by the routines' signatures/locals
        type_incs = collections.OrderedDict()
        for n, g, lines in items:
            text = '\n'.join(lines)
            for t, (comps, mn, p) in _types.items():
                if re.search(r'\b%s\b' % re.escape(t), text) or any(re.search(r'\b%s\b' % re.escape(t), x) for x in [g.signature()]):
                    type_incs[os.path.basename(p)[:-4]] = 1
        with open(os.path.join(outdir, stem + '.cpp'), 'w') as f:
            f.write('// %s (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py\n' % stem)
            f.write('#include "%s"\n\n#include <cmath>\n#include <limits>\n#include <stdexcept>\n#include <string>\n\n#include "%s"\n' % (soc_inc(stem), RT))
            for m in mods:
                f.write('#include "%s"\n' % modpath(m))
            m0 = items[0][1].R.module
            if m0 and find_header('socrates/modules', m0 + '.hpp') and m0 not in mods:
                f.write('#include "%s"\n' % inc('physics/socrates/modules/%s.hpp' % m0))
            for cs in hdr_incs:
                if cs != stem:
                    f.write('#include "%s"\n' % soc_inc(cs))
            for ts in type_incs:
                if ts != stem and ts not in hdr_incs:
                    f.write('#include "%s"\n' % soc_inc(ts))
            f.write('\nnamespace lfric::physics {\n\n')
            own = collections.OrderedDict()
            for n, g, lines in items:
                for nm, sy in g.own.items():
                    if re.search(r'(?<![\w.])%s(?!\w)' % re.escape(mangle(nm)), '\n'.join(lines)):
                        own[nm] = (sy, g)
            if own:
                f.write('namespace {\n')
                for nm, (sy, g) in own.items():
                    modname = items[0][1].R.module
                    hp = modname and find_header('socrates/modules', '%s.hpp' % modname)
                    if hp and re.search(r'\b%s\b' % re.escape(nm), open(hp).read()):
                        f.write('using %s::%s;\n' % (modname, mangle(nm)))
                        continue
                    try:
                        d = g.local_decl(sy)
                    except Unsupported as e:
                        d = '/* F2C-UNSUPPORTED: %s */' % e
                    if d:
                        f.write(d.replace('static ', '') + '\n')
                f.write('}  // namespace\n\n')
            for n, g, lines in items:
                f.write('\n'.join(lines) + '\n\n')
            f.write('}  // namespace lfric::physics\n')
        with open(os.path.join(outdir, stem + '.hpp'), 'w') as f:
            f.write('// %s (SOCRATES)\n#pragma once\n\n#include <string>\n\n#include "%s"\n' % (stem, RT))
            # derived types defined in this module file
            deft = [(t, c) for t, (c, mn, p) in _types.items() if os.path.basename(p)[:-4] == stem]
            deps = collections.OrderedDict()
            for t, c in deft:
                for cc in c:
                    if cc.ftype == 'type' and cc.tname in _types and os.path.basename(_types[cc.tname][2])[:-4] != stem:
                        deps[os.path.basename(_types[cc.tname][2])[:-4]] = 1
            for n, g, lines in items:
                sg = g.signature()
                for t2, (c2, mn2, p2) in _types.items():
                    st2 = os.path.basename(p2)[:-4]
                    if st2 != stem and re.search(r'\b%s\b' % t2, sg):
                        deps[st2] = 1
            for d in deps:
                f.write('#include "%s"\n' % soc_inc(d))
            # order types so that components come first
            emitted = set()
            stext = []
            type_mods = collections.OrderedDict()

            def emit_t(t):
                if t in emitted:
                    return
                emitted.add(t)
                for cc in _types[t][0]:
                    if cc.ftype == 'type' and cc.tname in dict(deft):
                        emit_t(cc.tname)
                stext.append('\n'.join(struct_decl(t, _types[t][0], _types[t][1], type_mods)) + '\n\n')
            for t, c in deft:
                emit_t(t)
            for m in type_mods:
                f.write('#include "%s"\n' % modpath(m))
                MODNEED.setdefault(m, set()).update(type_mods[m])
            f.write('\nnamespace lfric::physics {\n\n')
            for tx in stext:
                f.write(tx)
            for n, g, lines in items:
                f.write(g.signature() + ';\n')
            f.write('\n}  // namespace lfric::physics\n')
    # headers for types whose defining file has no translated routine
    alltext = ''.join(open(os.path.join(outdir, st + '.cpp')).read() + open(os.path.join(outdir, st + '.hpp')).read() for st in byfile)
    for t, (c, mn, p) in list(_types.items()):
        stem = os.path.basename(p)[:-4]
        if stem not in byfile and re.search(r'\b%s\b' % t, alltext):
            byfile[stem] = []
            tm = collections.OrderedDict()
            stext = ''.join('\n'.join(struct_decl(t2, c2, mn2, tm)) + '\n\n' for t2, (c2, mn2, p2) in _types.items() if os.path.basename(p2)[:-4] == stem)
            with open(os.path.join(outdir, stem + '.hpp'), 'w') as f:
                f.write('// %s (SOCRATES): derived types\n#pragma once\n\n#include <string>\n\n#include "%s"\n' % (stem, RT))
                for m in tm:
                    f.write('#include "%s"\n' % modpath(m))
                    MODNEED.setdefault(m, set()).update(tm[m])
                f.write('\nnamespace lfric::physics {\n\n' + stext + '}  // namespace lfric::physics\n')
    for kcode, key in (('lw_code', 'lw'), ('sw_code', 'sw'), ('lw_mts_code', 'lw_mts'), ('sw_mts_code', 'sw_mts')):
        if kcode in done:
            write_kernel(outdir, done[kcode], key)
    os.makedirs(os.path.join(outdir, 'modules'), exist_ok=True)
    # module headers are only ever created under <outdir>/modules (never added to the committed ones)
    def ext_header(m):
        if os.path.exists(os.path.join(outdir, 'modules', m + '.hpp')):
            return None
        return find_header('jules/modules', m + '.hpp') or find_header('um/modules', m + '.hpp')
    soc_need = {m: v for m, v in MODNEED.items() if m not in MODRENAME and ext_header(m) is None}
    for m, v in MODNEED.items():
        if m not in soc_need and m not in MODRENAME:
            txt = open(ext_header(m)).read()
            miss = sorted(n for n in v if not re.search(r'\b%s\b' % re.escape(n), txt))
            if miss:
                print('MISSING in %s: %s' % (ext_header(m), ' '.join(miss)))
    r = f2c.modgen(soc_need, os.path.join(outdir, 'modules'), apply=True, search=False)
    fix_array_params(os.path.join(outdir, 'modules'))
    print('\n'.join(r))
    print('translated', ' '.join(done))


def fix_array_params(moddir):
    """module parameter arrays (modgen leaves F2C-TODO lines): emit them as inline Fa views over static data"""
    for fn in os.listdir(moddir):
        path = os.path.join(moddir, fn)
        txt = open(path).read()
        mod = fn[:-4]
        changed = False
        seen = set()
        lines2 = []
        for ln in txt.split('\n'):
            m0 = re.match(r'^constexpr (?:int|double) (imdi|rmdi) = ', ln)
            if m0:
                if m0.group(1) in seen:
                    changed = True
                    continue
                seen.add(m0.group(1))
            lines2.append(ln)
        txt = '\n'.join(lines2)

        def repl(m):
            nonlocal changed
            name = m.group(1)
            r = module_sym(mod, name)
            if r is None or r[0].dims is None or not r[0].param or not r[0].init:
                return m.group(0)
            sy = r[0]
            R = Routine()
            R.name = mod
            R.module = None
            R.file = find_module(mod)
            R.decls = []
            R.uses = []
            g = Gen(R, None)
            for d in parsed(find_module(mod))[0][mod]['decls']:
                g.tab[d.name] = d
            try:
                vals = g.array_init_values(sy)
                des = g.dim_exprs(sy)
            except Unsupported:
                return m.group(0)
            ct = sy.ctype()
            changed = True
            return 'inline %s %s_data[] = {%s};\ninline const Fa<%s, %d> %s(%s_data, %s);' % (
                ct, name, ', '.join(vals), ct, len(sy.dims), name, name, ', '.join('%s, %s' % d for d in des))
        txt2 = re.sub(r'// F2C-TODO: (\w+) \(\w+, rank \d+\)', repl, txt)
        if changed:
            if 'socrates/frt.hpp' not in txt2:
                txt2 = txt2.replace('#pragma once\n', '#pragma once\n\n#include "socrates/frt.hpp"\n', 1)
            open(path, 'w').write(txt2)


def write_kernel(outdir, g, key):
    """<kernel dir>/<key>.{cpp,hpp}: the translated kernel routine plus its kcap runner"""
    R = g.R
    kdir = os.environ.get('F2C_KERNEL_DIR') or os.path.join(outdir, 'kernel')
    os.makedirs(kdir, exist_ok=True)
    stem = os.path.basename(R.file)[:-4]
    argsf = os.path.join(ROOT, 'reference/atm/scm-rad_gas/kcap/%s.args' % key)
    rec = [l.strip().split('|')[1] for l in open(argsf)]
    if len(rec) != len(R.args):
        print('WARNING: %s: %d recorded args, %d dummies' % (key, len(rec), len(R.args)))
    src = open(os.path.join(outdir, stem + '.cpp')).read()
    src = src.replace('#include "%s"' % soc_inc(stem), '#include "interfaces/socrates_interface/kernel/%s.hpp"\n#include "support/kcap.hpp"\n#include "interfaces/socrates_interface/socrates_setup.hpp"' % key)
    calls = []
    for a, rn in zip(R.args, rec):
        sy = g.tab[a]
        if sy.dims is None:
            calls.append('r.%s("%s")' % ('i4s' if sy.ftype == 'integer' else 'r8s', rn))
        elif g.dummy_kind(sy) == 'ptr':
            calls.append('r.%s("%s")' % ('i4' if sy.ftype == 'integer' else 'r8', rn))
        elif g.dummy_kind(sy) == 'view':
            acc = 'i4' if sy.ftype == 'integer' else 'r8'
            ct, nd = ctype_of(sy), len(sy.dims)
            if nd != 1:
                raise Unsupported('runner: rank-%d pointer argument %s' % (nd, a))
            calls.append('(r.get("%s").count() == 1 ? Fa<%s, 1>() : Fa<%s, 1>(r.%s("%s"), 1, int(r.get("%s").count())))' % (rn, ct, ct, acc, rn, rn))
        else:
            raise Unsupported('runner: argument kind of ' + a)
    ncell = 'r.i4s("ncell_2d_no_halos")'
    runner = '''
namespace {

int& model_call_number() {
  static int n = 0;
  return n;
}

// Fortran: n_cloud_layer etc. come in the record; the mixing ratios of the radiative gases depend on the
// model date, which a capture does not hold. The test takes it from the capture schedule: the %s kernel is
// called every n_radstep steps, calls 1, 2, 3, 36, 72 (LFRIC_KCAP_CALLS) at step (call-1)*n_radstep+1.
double model_seconds_of_call(const lfric::NamelistFile& nml) {
  static int ordinal = 0;
  static const int calls[] = {1, 2, 3, 36, 72};
  const int n = calls[ordinal %% 5];
  ++ordinal;
  model_call_number() = n;
  const int n_radstep = nml.get_int("radiation", "n_radstep");
  const double dt = nml.get_real("timestepping", "dt");
  return dt * ((double(n) - 1.0) * n_radstep);
}

void run(kcap::Record& r, const kcap::Context& ctx) {
  socrates_setup::init(ctx.config, %s);
  socrates_setup::gas_now(ctx.config, model_seconds_of_call(ctx.config));
  %s(
      %s);
}

}  // namespace

LFRIC_KCAP_KERNEL("%s", run);
''' % (key, ncell, R.name, ',\n      '.join(calls), key)
    idx = src.rindex('}  // namespace lfric::physics')
    src = src[:idx] + runner + '\n' + src[idx:]
    src = src.replace('#include <cmath>', '#include <cmath>\n#include <cstdlib>', 1)
    hdr = open(os.path.join(outdir, stem + '.hpp')).read().replace('(SOCRATES)', '(SOCRATES kernel)')
    open(os.path.join(kdir, key + '.cpp'), 'w').write(src)
    open(os.path.join(kdir, key + '.hpp'), 'w').write(hdr)
    os.remove(os.path.join(outdir, stem + '.cpp'))
    os.remove(os.path.join(outdir, stem + '.hpp'))


done_types = set()

if __name__ == '__main__':
    main()
