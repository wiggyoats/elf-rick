# Fortran -> C++ draft translator for the conv_gr port.  See f2c_parse.py.
#
#   python3 f2c.py <outdir> <routine> [<routine> ...]
#
# Translates the named routines and everything they call (in code that the
# BOMEX reference run executes), one .cpp/.hpp pair per Fortran file.
import copy
import re, os, sys, subprocess, collections, tempfile
from f2c_parse import *

CAT = os.environ.get('F2C_CAT') or os.path.join(ROOT, 'reference/kcap/annotate_case.sh')  # per case: set COVCASE
CXX_RESERVED = set('''alignas alignof and and_eq asm auto bitand bitor bool break case catch char class compl const
constexpr continue decltype default delete do double else enum explicit export extern false float for friend goto if
inline int long mutable namespace new noexcept not not_eq nullptr operator or or_eq private protected public register
return short signed sizeof static struct switch template this throw true try typedef typeid typename union unsigned
using virtual void volatile wchar_t while xor xor_eq lg ptr fill abs min max exp log sqrt pow'''.split())

SKIP_CALLS = {'dr_hook', 'log_event'}  # log_event: LFRic logging only (messages are not part of the results)
THROW_CALLS = {'ereport', 'ereport_vector'}
SKIP_STMTS = {'write', 'print', 'format', 'flush', 'continue', 'nullify'}

MODNEED = {}
_cov_cache = {}
_parse_cache = {}


def coverage(path):
    stem = os.path.basename(path)[:-4]
    if stem in _cov_cache:
        return _cov_cache[stem]
    p = subprocess.run([CAT, stem], capture_output=True, text=True)
    cov = {}
    if p.returncode != 0 or not p.stdout:
        _cov_cache[stem] = None
        return None
    n = 0
    for l in p.stdout.split('\n'):
        n += 1
        m = re.match(r'^\s*([^:\s]*):\s*(\d+):', l)
        if m:
            c = m.group(1)
            ln = int(m.group(2))
            if c == '-':
                cov[ln] = '-'
            elif c in ('#####', '====='):
                cov[ln] = 0
            else:
                cov[ln] = int(c.rstrip('*'))
        else:
            cov[n] = 'omp'
    _cov_cache[stem] = cov
    return cov


def parsed(path, bodies=False):
    if bodies:
        if (path, 1) not in _parse_cache:
            _parse_cache[(path, 1)] = parse_file(path, True)
        return _parse_cache[(path, 1)]
    if (path, 1) in _parse_cache:
        return _parse_cache[(path, 1)]
    if path not in _parse_cache:
        _parse_cache[path] = parse_file(path, False)
    return _parse_cache[path]


INDEX = get_index()


# ---------------------------------------------------------------- derived types
_types = {}


def _load_types_from(path):
    mods, _ = parsed(path, True)
    for mn, mi in mods.items():
        for t, comps in mi.get('types', {}).items():
            _types.setdefault(t, (comps, mn, path))


def type_info(tname):
    if tname in LOCAL_TYPES:
        return LOCAL_TYPES[tname]
    if tname not in _types:
        for mod, paths in INDEX['module'].items():
            for p in paths:
                try:
                    _load_types_from(p)
                except Exception:
                    continue
            if tname in _types:
                break
    if tname not in _types:
        raise Unsupported('unknown derived type ' + str(tname))
    return _types[tname]  # (comps, module, path)


def type_comps(tname):
    return type_info(tname)[0]


def ctype_of(s):
    return s.tname if s.ftype == 'type' else s.ctype()


def find_module(name):
    ps = INDEX['module'].get(name)
    if not ps:
        return None
    return ps[0]


def module_sym(modname, name, seen=None):
    """Find declaration of name in module (following its uses).
    Returns (sym, defining module, original name) or None."""
    seen = seen or set()
    if (modname, name) in seen:
        return None
    seen.add((modname, name))
    p = find_module(modname)
    if not p:
        return None
    mods, routines = parsed(p)
    mi = mods.get(modname)
    if mi:
        for s in mi['decls']:
            if s.name == name:
                return s, modname, name
        for u, names in mi['uses']:
            if names is None:
                r = module_sym(u, name, seen)
                if r:
                    return r
            else:
                for local, orig in names:
                    if local == name:
                        r = module_sym(u, orig, seen)
                        if r:
                            return r
    return None


# routines translated under another C++ name (a name two Fortran routines share): alias -> (name, module)
ALIASES = {'um_ukca_init_ukca_init': ('ukca_init', 'um_ukca_init_mod')}


def find_routine(name, prefer_mods=()):
    if name in ALIASES:
        base, mod = ALIASES[name]
        ps = INDEX['routine'].get(base) or []
        for p in ps:
            try:
                mods, routines = parsed(p, True)
            except Exception:
                continue
            for r in routines:
                if r.name == base and r.module == mod:
                    if not hasattr(r, '_alias'):
                        r._alias = copy.copy(r)
                        r._alias.name = name
                        r._alias._path = p
                    return r._alias
        return None
    ps = INDEX['routine'].get(name)
    if not ps:
        return None
    cands = []
    for p in ps:
        try:
            mods, routines = parsed(p, True)
        except Exception:
            continue  # a candidate file that does not parse cannot define a usable routine
        for r in routines:
            if r.name == name:
                cands.append(r)
                r._path = p
            for r2 in getattr(r, 'internal', []):
                # an internal procedure, translated as a routine of the host's module; it sees the host's
                # use-associated names (a host local it reads fails as an unknown name)
                if r2.name == name:
                    if not getattr(r2, '_flat', False):
                        r2.uses = list(r.uses) + list(r2.uses)
                        r2.module = r.module
                        r2._flat = True
                    cands.append(r2)
                    r2._path = p
    if not cands:
        return None
    # name clashes with unrelated UM routines (e.g. flexchem calc_cond_temp): comorph's own wins
    cands.sort(key=lambda r: '/ukca/' not in getattr(r, '_path', ''))
    for r in cands:
        if r.module in prefer_mods:
            return r
    return cands[0]


def _data_names_f(tg, out):
    if tg[0] == 'el':
        out.append(tg[1])
    else:
        for x in tg[1]:
            _data_names_f(x, out)
    return out


class Unsupported(Exception):
    pass


CUR_CONFLICT = set()


def mangle(n):
    if n in CUR_CONFLICT:
        return n + '__'
    return n + '_' if n in CXX_RESERVED else n


def lit_real(v):
    m = re.match(r'^(.*?)(?:_(\w+))?$', v)
    body, kind = m.group(1), m.group(2)
    body = body.replace('d', 'e').replace('D', 'e')
    if re.match(r'^\d+$', body):
        body += '.0'
    body = re.sub(r'\.(e|$)', r'.0\1', body)
    if body.startswith('.'):
        body = '0' + body
    if kind in FLOAT_KINDS:
        return body + 'f'
    return body


def lit_tag(v):
    m = re.match(r'^(.*?)(?:_(\w+))?$', v)
    return 'f' if m.group(2) in FLOAT_KINDS else 'r'


TYPES_NEEDED = collections.OrderedDict()
HAND_CALLS = {'brent_dekker_solve': 'sssaapsssaaaaa'}
# generic interfaces: the specific procedure this port's cases call
GENERIC = {'ukca_step_control': 'ukca_step_control_3d_domain', 'lsp_qclear': 'lsp_qclear_64b',
           'ukca_step': 'ukca_step_3d_domain', 'copy_config_vector': 'copy_config_vector_integer'}
# procedure pointers called in UKCA and the one routine each is associated with in lfric_atm
# (um_ukca_init passes lfric_ukca_callback_mod's bl_tracer_mix to ukca_setup)
PROC_TARGETS = {'bl_tracer_mix': 'lfric_ukca_callback_mod'}
# generics resolved per call from the rank and type of one actual argument: name -> (argument index, prefix)
GENERIC_BY_ARG = {'ukca_set_environment': (1, 'ukca_set_environment_')}
DUMP = set(x.strip() for x in os.environ.get('F2C_DUMP', '').split(',') if x.strip())  # routines with argument dumps
PROBES = {}
if os.path.exists(os.environ.get('F2C_PROBES', '/nonexistent')):
    for _l in open(os.environ.get('F2C_PROBES', '/nonexistent')):
        _p = _l.split(None, 2)
        if len(_p) == 3 and not _l.startswith('#'):
            PROBES.setdefault((_p[0], int(_p[1])), []).extend(x.strip() for x in _p[2].split(';') if x.strip())


class Gen:
    def __init__(self, routine, cov, mode):
        self.R = routine
        self.cov = cov
        self.tab = {}
        self.callees = []
        self.uses_ns = collections.OrderedDict()   # module -> set(names)
        self.used_mods = collections.OrderedDict()
        self.labels_exit = set()
        self.labels_cycle = set()
        self.tmpn = 0
        self.warn = []
        self.hand_used = set()
        CUR_CONFLICT.clear()
        CUR_CONFLICT.update(a + '_p' for a in routine.args)
        R = routine
        for s in R.decls:
            self.tab[s.name] = s
        if R.rtype:
            self.tab[R.result or R.name] = R.rtype
            R.rtype.dims = None
        modlevel = []
        if R.module:
            try:
                mods0, _ = parsed(R.file, True)
                modlevel = list(mods0[R.module]['uses']) if R.module in mods0 else []
            except Exception:
                modlevel = []
        for mod, names in list(R.uses) + modlevel:
            if names is None:
                self.warn.append('use %s without only' % mod)
                continue
            for local, orig in names:
                r = module_sym(mod, orig)
                if r is not None:
                    s2, defmod, dorig = r
                    self.tab.setdefault(local, s2)
                    self.uses_ns.setdefault(defmod, []).append((local, dorig))
                else:
                    # maybe a routine, a type or a kind
                    pass
        self.own = {}
        if R.module:
            mods, _ = parsed(R.file, True)
            mi = mods.get(R.module)
            if mi:
                for s in mi['decls']:
                    if s.name not in self.tab:
                        self.tab[s.name] = s
                        self.uses_ns.setdefault(R.module, []).append((s.name, s.name))
        self.mod_syms = {n for n, s in self.tab.items() if s.module and not s.dummy}

    # ------------------------------------------------------------ helpers
    def tmp(self, p='t'):
        self.tmpn += 1
        return '_%s%d' % (p, self.tmpn)

    def sym(self, name):
        return self.tab.get(name)

    def desig(self, e):
        """resolve a designator (name or component chain x%y) -> (code, Sym)."""
        if e[0] == 'name':
            n = e[1]
            s = self.sym(n)
            if s is None:
                raise Unsupported('unknown name ' + n)
            code = mangle(n)
            if s.ftype == 'type' and s.dummy:
                # derived-type dummy is passed as void* x_p (see signature())
                code = '(*static_cast<%s*>(%s_p))' % (s.tname, mangle(n))
            elif s.optional and s.dummy and s.dims is None:
                code = '(*%s_p)' % mangle(n)
            return code, s
        if e[0] == 'comp':
            bc, bs = self.desig(e[1])
            if bs.ftype != 'type':
                raise Unsupported('component of non-type')
            if bs.dims is not None and bs.rank() > 0:
                raise Unsupported('component of array of types')
            for c in type_comps(bs.tname):
                if c.name == e[2]:
                    return bc + '.' + mangle(e[2]), c
            raise Unsupported('no component %s in %s' % (e[2], bs.tname))
        raise Unsupported('desig ' + str(e[0]))

    def isarr(self, node):
        if node[0] == 'name':
            s = self.sym(node[1])
            return s is not None and s.dims is not None
        return False

    # ------------------------------------------------------------ expressions
    def ex(self, e):
        """returns (code, type) type in r i l c"""
        k = e[0]
        if k == 'num':
            v = e[1]
            if re.match(r'^\d+(_\w+)?$', v):
                body = v.split('_')[0]
                return body, 'i'
            return lit_real(v), 'r'
        if k == 'lit':
            v = e[1]
            if v.startswith('.true'):
                return 'true', 'l'
            return 'false', 'l'
        if k == 'str':
            return '"' + e[1][1:-1].replace('"', '\\"') + '"', 'c'
        if k == 'paren':
            c, t = self.ex(e[1])
            return '(' + c + ')', t
        if k == 'name':
            n = e[1]
            s = self.sym(n)
            if s is None:
                raise Unsupported('unknown name ' + n)
            if s.ftype == 'type':
                code, _ = self.desig(e)
                return code, 't'
            t = {'real': 'r', 'integer': 'i', 'logical': 'l', 'character': 'c'}.get(s.ftype)
            if t is None:
                raise Unsupported('type of ' + n)
            if s.optional and s.dummy and s.dims is None:
                return '(*%s_p)' % mangle(n), t
            return mangle(n), t
        if k == 'comp':
            code, s = self.desig(e)
            t = {'real': 'r', 'integer': 'i', 'logical': 'l', 'character': 'c', 'type': 't'}.get(s.ftype)
            if t is None:
                raise Unsupported('type of component')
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
        raise Unsupported('expr ' + str(e[0]))

    def ex_call(self, e):
        f = e[1]
        args = e[2]
        if f[0] != 'name':
            raise Unsupported('call of non-name')
        n = f[1]
        s = self.sym(n)
        if s is not None and s.dims is not None:
            # array element
            if any(a is not None and a[0] == 'range' for a in args):
                raise Unsupported('array section in expression: ' + n)
            idx = ', '.join(self.ex(a)[0] for a in args)
            t = {'real': 'r', 'integer': 'i', 'logical': 'l', 'character': 'c'}[s.ftype]
            return '%s(%s)' % (mangle(n), idx), t
        r = self.intrinsic(n, args)
        if r is not None:
            return r
        # user function
        callee = find_routine(n, self.prefer())
        if callee is None or callee.kind != 'function':
            raise Unsupported('unknown function ' + n)
        self.callees.append(n)
        t = {'real': 'r', 'integer': 'i', 'logical': 'l'}[callee.rtype.ftype]
        return '%s(%s)' % (n, self.call_args(callee, args)), t

    def prefer(self):
        return [m for m, _ in self.R.uses] + [self.R.module]

    def intrinsic(self, n, args):
        A = lambda: [self.ex(a) for a in args]
        if n in ('abs',):
            (c, t), = A()
            return 'std::abs(%s)' % c, t
        if n in ('sqrt', 'exp', 'log', 'log10', 'sin', 'cos', 'tan', 'asin', 'acos', 'atan', 'sinh', 'cosh', 'tanh', 'erf', 'erfc'):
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
            kind = None
            xs = [a for a in args if a[0] != 'kw']
            for a in args:
                if a[0] == 'kw' and a[1] == 'kind':
                    kind = a[2]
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
            return 'std::numeric_limits<double>::max()', 'r'
        if n == 'associated':
            # associated(x, empty_real_data): an absent optional field is passed as nullptr
            return ('(%s_p == nullptr)' if len(args) == 2 else '(%s_p != nullptr)') % mangle(args[0][1]), 'l'
        if n == 'present':
            a = args[0]
            return '(%s_p != nullptr)' % mangle(a[1]), 'l'
        if n == 'merge':
            (a, ta), (b, tb), (m, tm) = A()
            return '(%s ? %s : %s)' % (m, a, b), ta
        if n in ('any', 'all'):
            secs = []
            self.sections(args[0], secs)
            if not secs:
                raise Unsupported(n + ' without arrays')
            rd, s0 = self.range_dims(secs[0])
            vars_ = [self.tmp('i') for _ in rd]
            lo_c = [self.ex(lo)[0] if lo is not None else '1' for _, lo, _ in rd]
            hi_c = [self.ex(hi)[0] for _, _, hi in rd]
            cond, _ = self.subst_section(args[0], vars_, lo_c)
            loops = ''.join('for (int %s = %s; %s <= %s; ++%s) ' % (vars_[j], lo_c[j], vars_[j], hi_c[j], vars_[j]) for j in range(len(rd)))
            if n == 'any':
                return '[&]() { %sif (%s) return true; return false; }()' % (loops, cond), 'l'
            return '[&]() { %sif (!(%s)) return false; return true; }()' % (loops, cond), 'l'
        if n in ('sum', 'maxval', 'minval'):
            secs = []
            self.sections(args[0], secs)
            if not secs:
                raise Unsupported(n + ' without arrays')
            rd, s0 = self.range_dims(secs[0])
            vars_ = [self.tmp('i') for _ in rd]
            lo_c = [self.ex(lo)[0] if lo is not None else '1' for _, lo, _ in rd]
            hi_c = [self.ex(hi)[0] for _, _, hi in rd]
            elem, _ = self.subst_section(args[0], vars_, lo_c)
            loops = ''.join('for (int %s = %s; %s <= %s; ++%s) ' % (vars_[j], lo_c[j], vars_[j], hi_c[j], vars_[j]) for j in range(len(rd)))
            acc = self.tmp('sum')
            if n == 'sum':
                return '[&]() { double %s = 0.0; %s %s += (%s); return %s; }()' % (acc, loops, acc, elem, acc), 'r'
            if n == 'maxval':
                return '[&]() { double %s = -std::numeric_limits<double>::infinity(); %s %s = fmax2(%s, (%s)); return %s; }()' % (acc, loops, acc, acc, elem, acc), 'r'
            return '[&]() { double %s = std::numeric_limits<double>::infinity(); %s %s = fmin2(%s, (%s)); return %s; }()' % (acc, loops, acc, acc, elem, acc), 'r'
        if n in ('size', 'all', 'any', 'count', 'shape', 'transfer', 'dot_product', 'matmul'):
            raise Unsupported('intrinsic ' + n)
        return None

    # ------------------------------------------------------------ calls
    def call_args(self, callee, args):
        # callee: Routine; match keyword/positional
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
                out.append('nullptr')
                continue
            out.append(self.actual(ds, a, callee))
        return ', '.join(out)

    def actual(self, ds, a, callee):
        if ds.ftype == 'type':
            return 'nullptr'
        if ds.ftype == 'character':
            return 'std::string(%s)' % self.ex(a)[0]
        if ds.dims is not None:
            return self.array_actual(a)
        # scalar dummy
        c, t = self.ex(a)
        if ds.optional:
            return '&' + c if not c.startswith('(*') else c[2:-1]
        return c

    def array_actual(self, a):
        base = a[1] if a[0] == 'name' else (a[1][1] if a[0] == 'call' and a[1][0] == 'name' else None)
        if base is not None and self.sym(base) is not None and self.sym(base).rank() > 3:
            return 'nullptr'
        if a[0] == 'name':
            s = self.sym(a[1])
            if s is None or s.dims is None:
                # scalar passed to array dummy: pass address
                c, t = self.ex(a)
                return '&' + c
            if s.optional and s.dummy:
                return mangle(a[1]) + '_p'
            return 'ptr(%s)' % mangle(a[1])
        if a[0] == 'call' and a[1][0] == 'name':
            s = self.sym(a[1][1])
            if s is not None and s.dims is not None:
                idx = []
                for i, x in enumerate(a[2]):
                    if x is not None and x[0] == 'range':
                        if x[1] is not None:
                            idx.append(self.ex(x[1])[0])
                        else:
                            lo = s.dims[i][0]
                            idx.append(self.ex(lo)[0] if lo is not None else '1')
                    else:
                        idx.append(self.ex(x)[0])
                return '&%s(%s)' % (mangle(a[1][1]), ', '.join(idx))
        raise Unsupported('array actual ' + str(a))

    # ------------------------------------------------------------ statements
    def cov_state(self, st):
        """True executed/unknown, False unexecuted, None neutral"""
        if self.cov is None:
            return True
        vals = [self.cov.get(l) for l in range(st.line, st.end + 1)]
        if any(v == 'omp' or (isinstance(v, int) and v > 0 and not isinstance(v, bool)) for v in vals):
            return True
        if any(v == 0 for v in vals):
            return False
        return None

    def hdr_state(self, st):
        """coverage state of a compound statement's own header lines (condition / loop control)"""
        inner = [x.line for b in self.sub_blocks(st) for x in b]
        if st.kind == 'if':
            inner += [ln for _, _, ln in st.branches if ln]
        if st.kind == 'select':
            inner += [ln for _, _, ln in st.cases if ln]
        last = (min(inner) - 1) if inner else st.end
        if self.cov is None:
            return True
        vals = [self.cov.get(l) for l in range(st.line, max(st.line, last) + 1)]
        if any(v == 'omp' or (isinstance(v, int) and v > 0) for v in vals):
            return True
        if any(v == 0 for v in vals):
            return False
        return None

    def block_unexec(self, stmts):
        any0 = False
        for st in stmts:
            if st.kind in ('if', 'do', 'select'):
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
            else:
                cs = self.cov_state(st)
                if cs is True:
                    return False
                if cs is False:
                    any0 = True
        return True if any0 else None

    def sub_blocks(self, st):
        if st.kind == 'if':
            return [b for _, b, _ in st.branches]
        if st.kind == 'do':
            return [st.body]
        if st.kind == 'select':
            return [b for _, b, _ in st.cases]
        return []

    def small_unexec(self, stmts):
        """small, harmless unexecuted block: translate rather than throw"""
        n = 0
        for st in stmts:
            if st.kind in ('if', 'do', 'select', 'call', 'if1', 'allocate'):
                return False
            n += 1
        return n <= 5

    def emit_block(self, stmts, ind, force=False):
        ok = self.block_unexec(stmts) is True and stmts
        if ok and not self.small_unexec(stmts):
            return [ind + 'throw std::runtime_error("%s: lines %d-%d not ported (not run in the BOMEX reference)");' %
                    (self.R.name, stmts[0].line, stmts[-1].end)]
        out = []
        for st in stmts:
            out += self.emit_stmt(st, ind)
        return out

    def emit_stmt(self, st, ind):
        """emit_stmt0 plus the copy-in / copy-out temporaries that the statement's calls ask for (non-contiguous array
        sections passed to explicit-shape / assumed-size / assumed-shape dummies: self.cpre / self.cpost, f2c_ext.pack_section)"""
        saved = (getattr(self, 'cpre', []), getattr(self, 'cpost', []), getattr(self, 'in_stmt', 0))
        self.cpre, self.cpost, self.in_stmt = [], [], saved[2] + 1
        try:
            lines = self.emit_stmt0(st, ind)
            cpre, cpost = self.cpre, self.cpost
        finally:
            self.cpre, self.cpost, self.in_stmt = saved
        if not cpre:
            return lines
        if st.kind in ('do', 'if', 'select', 'where', 'where1', 'forall'):
            msg = 'section actual in a %s header' % st.kind
            self.warn.append('line %d: %s' % (st.line, msg))
            return [ind + '/* F2C-UNSUPPORTED (line %d): %s */' % (st.line, msg),
                    ind + 'throw std::runtime_error("%s: line %d not ported (%s)");' % (self.R.name, st.line, msg)]
        return self.wrap_temps(ind, lines, cpre, cpost)

    def wrap_temps(self, ind, lines, cpre, cpost):
        """the statement's lines inside a block that holds the temporaries (a GO TO label stays outside the block)"""
        lead = []
        if lines and re.match(r'^\s*lbl_\w+:;$', lines[0]):
            lead, lines = lines[:1], lines[1:]
        return lead + [ind + '{'] + [ind + '  ' + x for x in cpre] + ['  ' + x for x in lines] + \
            [ind + '  ' + x for x in cpost] + [ind + '}']

    def emit_stmt0(self, st, ind):
        try:
            pre = []
            if DUMP and (self.R.name, st.line) in PROBES:
                for sp in PROBES[(self.R.name, st.line)]:
                    kind, ex = sp.split(':', 1)
                    if kind in ('a', 'ai'):
                        # a whole (allocated, contiguous) array
                        c = self.ex(('name', ex.strip()))[0]
                        pre.append(ind + '{ auto&& _pa = %s; dbg::%s("probe:%s", ptr(_pa), long(_pa.size())); }'
                                   % (c, 'd' if kind == 'a' else 'i', ex.strip()))
                        continue
                    c, t = self.ex(parse_expr(ex.strip()))
                    pre.append(ind + '{ double _pv = double(%s); dbg::d("probe:%s", &_pv, 1); }' % (c, ex.strip().replace('"', '')))
            return pre + self._emit_stmt(st, ind)
        except Unsupported as e:
            self.warn.append('line %d: %s' % (st.line, e))
            return [ind + '/* F2C-UNSUPPORTED (line %d): %s */' % (st.line, e),
                    ind + 'throw std::runtime_error("%s: line %d not ported (%s)");' % (self.R.name, st.line, str(e).replace('"', "'"))]

    def cond(self, e):
        return self.ex(e)[0]

    def _emit_stmt(self, st, ind):
        if getattr(st, 'nlabel', None) is not None:
            # a numbered statement (a GO TO target): the label, then the statement
            st2 = copy.copy(st)
            st2.nlabel = None
            return [ind + 'lbl_%s:;' % st.nlabel] + self._emit_stmt(st2, ind)
        k = st.kind
        out = []
        if k == 'goto':
            if not re.match(r'^\d+$', st.arg):
                raise Unsupported('computed or assigned GO TO')
            return [ind + 'goto lbl_%s;' % st.arg]
        if k == 'assign':
            return self.emit_assign(st, ind)
        if k == 'call':
            n = GENERIC.get(st.name, st.name)
            if n in GENERIC_BY_ARG:
                ia, pre = GENERIC_BY_ARG[n]
                a = st.args[ia]
                r = self.arr_ref(a)
                if r is None:
                    rk, sym = 0, self.resolve(a)[1]
                else:
                    sym = r[1]
                    rk = len(self.range_dims(r)[0]) if r[2] is not None else len(sym.dims)
                ty = {'real': 'real', 'integer': 'integer', 'logical': 'logical'}[sym.ftype]
                n = '%s%dd_%s' % (pre, rk, ty)
                st = copy.copy(st); st.name = n
            if n in SKIP_CALLS:
                return []
            if n.startswith('wtrac_alloc') or n.startswith('wtrac_dealloc'):
                self.used_mods.setdefault('wtrac_conv_mod', []).append('l_wtrac_conv')
                return [ind + 'if (wtrac_conv_mod::l_wtrac_conv) throw std::runtime_error("%s: water tracers not ported");' % self.R.name]
            if n in THROW_CALLS or n.startswith('wtrac_'):
                return [ind + 'throw std::runtime_error("%s: error exit (%s)");' % (self.R.name, n)]
            if n in ('qsat', 'qsat_mix', 'qsat_wat', 'qsat_wat_mix'):
                self.uses_qsat = True
                a = st.args
                if len(a) >= 4:
                    return [ind + '%s(%s, %s, %s, %s);' % (n, self.array_actual(a[0]), self.array_actual(a[1]), self.array_actual(a[2]), self.ex(a[3])[0])]
                return [ind + '%s(%s, %s, %s, 1);' % (n, self.array_actual(a[0]), self.array_actual(a[1]), self.array_actual(a[2]))]
            if n in HAND_CALLS:
                kinds = HAND_CALLS[n]
                outa = []
                for kd, a in zip(kinds, st.args):
                    if kd == 's':
                        outa.append(self.ex(a)[0])
                    elif kd == 'a':
                        outa.append(self.array_actual(a))
                    else:
                        outa.append(a[1]); self.callees.append(a[1])
                self.hand_used.add(n)
                return [ind + '%s(%s);' % (n, ', '.join(outa))]
            callee = find_routine(n, self.prefer())
            if callee is None:
                raise Unsupported('unknown routine ' + n)
            self.callees.append(n)
            ps = self.sym(n)
            if ps is not None and ps.pointer and ps.dims is None:
                # a call through a procedure pointer: the one routine of that name (the target the model
                # associates it with); calling it unassociated is an error
                if n not in PROC_TARGETS:
                    raise Unsupported('call through procedure pointer ' + n)
                return [ind + 'if (%s == nullptr) throw std::runtime_error("%s: procedure pointer %s not associated");' % (mangle(n), self.R.name, n),
                        ind + '::lfric::physics::uk::%s(%s);' % (n, self.call_args(callee, st.args))]
            return [ind + '%s(%s);' % (n, self.call_args(callee, st.args))]
        if k == 'if':
            first = True
            for cnd, body, ln in st.branches:
                if cnd is not None:
                    c = self.cond(cnd)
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
            if s.kind in ('write', 'print'):
                return []
            c = self.cond(st.cond)
            saved = (getattr(self, 'cpre', []), getattr(self, 'cpost', []))
            self.cpre, self.cpost = [], []
            try:
                inner = self._emit_stmt(s, '')
                ipre, ipost = self.cpre, self.cpost
            finally:
                self.cpre, self.cpost = saved
            if ipre:  # the section temporaries belong inside the condition
                inner = self.wrap_temps('', inner, ipre, ipost)
            if len(inner) == 1:
                return [ind + 'if (%s) %s' % (c, inner[0])]
            return [ind + 'if (%s) {' % c] + [ind + '  ' + x for x in inner] + [ind + '}']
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
        if k in SKIP_STMTS:
            return []
        if k == 'allocate':
            return self.emit_allocate(st, ind)
        if k == 'deallocate':
            return self.emit_deallocate(st, ind)
        if k in ('where', 'where1'):
            return self.emit_where(st, ind)
        raise Unsupported('statement kind ' + k)

    def emit_where(self, st, ind):
        """where (mask) a(...) = e [elsewhere (mask2) ...] end where, elementwise over each assignment's section.
        A mask that names an array assigned earlier in the construct would need the mask saved first: refused."""
        branches = st.branches if st.kind == 'where' else [(st.cond, [st.stmt], None)]
        names = lambda e: set(re.findall(r"'name', '([a-z_][a-z0-9_]*)'", repr(e)))
        fused = self.emit_where_fused(branches, ind)
        if fused is not None:
            return fused
        saved = self.emit_where_saved(branches, ind, names)
        if saved is not None:
            return saved
        assigned = set()
        out = []
        prev = []
        for cnd, body, _ in branches:
            for b in body:
                if b.kind != 'assign':
                    raise Unsupported('non-assignment in where')
                masks = ([cnd] if cnd is not None else []) + prev
                for m in masks:
                    if names(m) & assigned:
                        raise Unsupported('where mask depends on an array assigned in the construct')
                ref = self.arr_ref(b.lhs)
                if ref is None:
                    raise Unsupported('scalar assignment in where')
                rd, _s = self.range_dims(ref)
                vars_ = [self.tmp('i') for _ in rd]
                lo_c = [lo for _, lo, _ in rd]
                hi_c = [hi for _, _, hi in rd]
                lc, _ = self.subst_section(b.lhs, vars_, lo_c)
                rc, _ = self.subst_section(b.rhs, vars_, lo_c)
                conds = []
                if cnd is not None:
                    conds.append('(%s)' % self.subst_section(cnd, vars_, lo_c)[0])
                conds += ['!(%s)' % self.subst_section(p_, vars_, lo_c)[0] for p_ in prev]
                pad = ind
                for j in range(len(rd) - 1, -1, -1):
                    out.append(pad + 'for (int %s = %s; %s <= %s; ++%s)' % (vars_[j], lo_c[j], vars_[j], hi_c[j], vars_[j]))
                    pad += '  '
                out.append(pad + ('if (%s) ' % ' && '.join(conds) if conds else '') + '%s = %s;' % (lc, rc))
                m0 = re.search(r"'name', '([a-z_][a-z0-9_]*)'", repr(b.lhs))
                assigned.add(m0.group(1))  # the array assigned (not its subscripts)
            if cnd is not None:
                prev.append(cnd)
        return out

    def emit_where_saved(self, branches, ind, names):
        """where (mask) a1 = e1; a2 = e2; ... end where (no elsewhere) whose mask reads an array the construct
        assigns: the mask is evaluated once into a temporary first, as Fortran does, then each assignment runs
        under it (conformable sections: the same element counts, matched by column-major position)."""
        if len(branches) != 1:
            return None
        cnd, body, _ = branches[0]
        if cnd is None or any(b.kind != 'assign' for b in body):
            return None
        tgts = set()
        for b in body:
            m0 = re.search(r"'name', '([a-z_][a-z0-9_]*)'", repr(b.lhs))
            tgts.add(m0.group(1))
        if not (names(cnd) & tgts):
            return None
        refs = []
        for b in body:
            ref = self.arr_ref(b.lhs)
            if ref is None:
                return None
            refs.append(self.range_dims(ref)[0])
        rd0 = refs[0]
        out = []
        mv = self.tmp('mask')
        ext = ['((%s) - (%s) + 1)' % (hi, lo) for _, lo, hi in rd0]
        out.append(ind + 'std::vector<char> %s(std::size_t(%s));' % (mv, ' * '.join(ext) if ext else '1'))
        def lin(vars_, rd):
            e = '(%s - (%s))' % (vars_[0], rd[0][1])
            stride = ''
            for j in range(1, len(rd)):
                stride = (stride + ' * ' if stride else '') + ext[j - 1]
                e += ' + (%s - (%s)) * %s' % (vars_[j], rd[j][1], stride)
            return e
        vars_ = [self.tmp('i') for _ in rd0]
        lo_c = [lo for _, lo, _ in rd0]
        pad = ind
        for j in range(len(rd0) - 1, -1, -1):
            out.append(pad + 'for (int %s = %s; %s <= %s; ++%s)' % (vars_[j], rd0[j][1], vars_[j], rd0[j][2], vars_[j]))
            pad += '  '
        out.append(pad + '%s[std::size_t(%s)] = (%s);' % (mv, lin(vars_, rd0), self.subst_section(cnd, vars_, lo_c)[0]))
        for b, rd in zip(body, refs):
            if len(rd) != len(rd0):
                return None
            vars_ = [self.tmp('i') for _ in rd]
            lo_c = [lo for _, lo, _ in rd]
            lc, _ = self.subst_section(b.lhs, vars_, lo_c)
            rc, _ = self.subst_section(b.rhs, vars_, lo_c)
            pad = ind
            for j in range(len(rd) - 1, -1, -1):
                out.append(pad + 'for (int %s = %s; %s <= %s; ++%s)' % (vars_[j], rd[j][1], vars_[j], rd[j][2], vars_[j]))
                pad += '  '
            out.append(pad + 'if (%s[std::size_t(%s)]) %s = %s;' % (mv, lin(vars_, rd), lc, rc))
        return out

    def emit_where_fused(self, branches, ind):
        """where (m1) a = e1 elsewhere (m2) a = e2 ... with one rank-1 array a, whole or (:), assigned in every
        branch and read only whole or as (:): one loop that evaluates the masks for an element before assigning it.
        Elementwise, that is the Fortran semantics (masks first, then assignments), since nothing reads another
        element. Returns None when the construct is not of that form."""
        def full(e):
            # ('name', a) or a(:) -> a, else None
            if e[0] == 'name':
                return e[1]
            if e[0] == 'call' and e[1][0] == 'name' and len(e[2]) == 1 and e[2][0] is not None and \
                    e[2][0][0] == 'range' and e[2][0][1] is None and e[2][0][2] is None:
                return e[1][1]
            return None
        if any(len(body) != 1 or body[0].kind != 'assign' for _, body, _ in branches):
            return None
        tgt = {full(body[0].lhs) for _, body, _ in branches}
        if len(tgt) != 1 or None in tgt:
            return None
        a = tgt.pop()
        sa = self.sym(a)
        if sa is None or sa.dims is None or len(sa.dims) != 1:
            return None
        # every other use of a must be whole or (:)
        def uses_ok(e):
            if isinstance(e, tuple):
                if full(e) == a:
                    return True
                if e and e[0] == 'name' and e[1] == a:
                    return True
                if e and e[0] == 'call' and e[1] == ('name', a):
                    return False
                return all(uses_ok(x) for x in e[1:])
            if isinstance(e, list):
                return all(uses_ok(x) for x in e)
            return True
        for cnd, body, _ in branches:
            if (cnd is not None and not uses_ok(cnd)) or not uses_ok(body[0].rhs):
                return None
        if not any(cnd is not None and a in set(re.findall(r"'name', '([a-z_][a-z0-9_]*)'", repr(cnd)))
                   for cnd, _, _ in branches):
            return None  # the ordinary path handles it
        ref = self.arr_ref(('name', a))
        rd, _s = self.range_dims(self.sec_ref(('call', ('name', a), [('range', None, None, None)])))
        v = self.tmp('i')
        lo, hi = rd[0][1], rd[0][2]
        out = [ind + 'for (int %s = %s; %s <= %s; ++%s) {' % (v, lo, v, hi, v)]
        ms = []
        for j, (cnd, _, _) in enumerate(branches):
            if cnd is not None:
                mv = self.tmp('m')
                out.append(ind + '  const bool %s = %s;' % (mv, self.subst_section(cnd, [v], [lo])[0]))
                ms.append(mv)
            else:
                ms.append(None)
        for j, (cnd, body, _) in enumerate(branches):
            lc, _ = self.subst_section(body[0].lhs, [v], [lo])
            rc, _ = self.subst_section(body[0].rhs, [v], [lo])
            kw = 'if' if j == 0 else 'else if'
            if ms[j] is None:
                out.append(ind + '  %s%s = %s;' % ('else ' if j else '', lc, rc))
            else:
                out.append(ind + '  %s (%s) %s = %s;' % (kw, ms[j], lc, rc))
        out.append(ind + '}')
        return out

    def array_ctor(self, s, dimexprs):
        """C++ constructor expression for array s with the given dim expressions"""
        t = s.ctype()
        rk = len(dimexprs)
        parts = []
        for i, d in enumerate(dimexprs):
            if d[0] == 'range':
                parts.append((self.ex(d[1])[0], self.ex(d[2])[0]))
            else:
                parts.append(('1', self.ex(d)[0]))
        flat = ', '.join('%s, %s' % p for p in parts)
        return 'A%d<%s>(%s)' % (rk, t, flat)

    def emit_do(self, st, ind):
        out = []
        pre = ''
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
            out.append(ind + '{ while (%s) {' % self.cond(st.cond))
        else:
            out.append(ind + '{ for (;;) {')
        body = self.emit_block(st.body, ind + '  ')
        out += body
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
                    if it[0] == 'val' and t == 'c':
                        # character selector: Fortran compares as if the shorter were blank-padded
                        conds.append('fstreq(std::string(%s), std::string(%s))' % (tv, self.ex(it[1])[0]))
                    elif it[0] == 'val':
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

    # array assignments / element assignment
    def emit_assign(self, st, ind):
        lhs, rhs = st.lhs, st.rhs
        if st.ptr:
            raise Unsupported('pointer assignment')
        if lhs[0] == 'name' and self.sym(lhs[1]) is not None and self.sym(lhs[1]).dims is not None:
            return self.emit_array_assign(lhs, rhs, ind)
        if lhs[0] == 'call' and lhs[1][0] == 'name' and any(a is not None and a[0] == 'range' for a in lhs[2]):
            return self.emit_array_assign(lhs, rhs, ind)
        lc, lt = self.ex(lhs)
        rc, rt = self.ex(rhs)
        if lt == 'l':
            rc = rc
        return [ind + '%s = %s;' % (lc, rc)]

    def sections(self, e, out):
        """collect range-bearing array refs in expression e"""
        if e is None:
            return
        k = e[0]
        if k == 'name':
            s = self.sym(e[1])
            if s is not None and s.dims is not None:
                out.append(e)
        elif k == 'call':
            f = e[1]
            s = self.sym(f[1]) if f[0] == 'name' else None
            if s is not None and s.dims is not None:
                if any(a is not None and a[0] == 'range' for a in e[2]):
                    out.append(e)
                for a in e[2]:
                    if a is not None and a[0] != 'range':
                        self.sections(a, out)
            else:
                for a in e[2]:
                    if a is not None and a[0] != 'range':
                        self.sections(a, out)
        elif k in ('bin',):
            self.sections(e[2], out)
            self.sections(e[3], out)
        elif k in ('un', 'paren'):
            self.sections(e[-1] if k == 'un' else e[1], out)

    def range_dims(self, e):
        """list of (dim index, lo_ast, hi_ast) of the range dims of array ref e"""
        s = self.sym(e[1]) if e[0] == 'name' else self.sym(e[1][1])
        res = []
        if e[0] == 'name':
            for i, d in enumerate(s.dims):
                res.append((i, d[0], d[1]))
            return res, s
        for i, a in enumerate(e[2]):
            if a is not None and a[0] == 'range':
                lo = a[1] if a[1] is not None else s.dims[i][0]
                hi = a[2] if a[2] is not None else s.dims[i][1]
                res.append((i, lo, hi))
        return res, s

    def subst_section(self, e, vars_, lhs_lo):
        """emit element expression of expression e with k-th range replaced by loop var"""
        k = e[0]
        if k == 'name':
            s = self.sym(e[1])
            if s is not None and s.dims is not None:
                rd, _ = self.range_dims(e)
                idx = []
                for j, (di, lo, hi) in enumerate(rd):
                    lo_c = self.ex(lo)[0] if lo is not None else '1'
                    idx.append('%s' % self.off(vars_[j], lhs_lo[j], lo_c))
                return '%s(%s)' % (mangle(e[1]), ', '.join(idx)), {'real': 'r', 'integer': 'i', 'logical': 'l'}[s.ftype]
            return self.ex(e)
        if k == 'comp':
            return self.ex(e)  # scalar component (array components not handled here)
        if k == 'call' and e[1][0] == 'name':
            s = self.sym(e[1][1])
            if s is not None and s.dims is not None and any(a is not None and a[0] == 'range' for a in e[2]):
                rd, _ = self.range_dims(e)
                idx = []
                j = 0
                for i, a in enumerate(e[2]):
                    if a is not None and a[0] == 'range':
                        lo = rd[j][1]
                        lo_c = self.ex(lo)[0] if lo is not None else '1'
                        idx.append(self.off(vars_[j], lhs_lo[j], lo_c))
                        j += 1
                    else:
                        idx.append(self.ex(a)[0])
                return '%s(%s)' % (mangle(e[1][1]), ', '.join(idx)), {'real': 'r', 'integer': 'i', 'logical': 'l'}[s.ftype]
            if s is not None:
                return self.ex(e)  # array element (scalar) in an array expression
            # intrinsic / user elemental function over array arguments: expand elementwise
            nm = e[1][1]
            simple = {'abs': 'std::abs', 'sqrt': 'std::sqrt', 'exp': 'std::exp', 'log': 'std::log',
                      'log10': 'std::log10', 'sin': 'std::sin', 'cos': 'std::cos', 'tan': 'std::tan',
                      'tanh': 'std::tanh', 'sinh': 'std::sinh', 'cosh': 'std::cosh', 'asin': 'std::asin',
                      'acos': 'std::acos', 'atan': 'std::atan', 'erf': 'std::erf', 'erfc': 'std::erfc'}
            if nm in simple:
                ac, _ = self.subst_section(e[2][0], vars_, lhs_lo)
                return '%s(%s)' % (simple[nm], ac), 'r'
            if nm in ('max', 'min') and len(e[2]) == 2:
                a, _ = self.subst_section(e[2][0], vars_, lhs_lo)
                b, _ = self.subst_section(e[2][1], vars_, lhs_lo)
                return 'f%s2(%s, %s)' % (nm, a, b), 'r'
            codes = [self.subst_section(a, vars_, lhs_lo)[0] if a is not None else '' for a in e[2]]
            return '%s(%s)' % (mangle(nm), ', '.join(codes)), 'r'
        if k == 'bin':
            lc, lt = self.subst_section(e[2], vars_, lhs_lo)
            rc, rt = self.subst_section(e[3], vars_, lhs_lo)
            op = e[1]
            if op == '**':
                if rt == 'i':
                    return 'fipow(%s, %s)' % (lc, rc), lt
                return 'frpow(%s, %s)' % (lc, rc), 'r'
            t = 'r' if 'r' in (lt, rt) else 'i'
            cop = {'.and.': '&&', '.or.': '||'}.get(op, op)
            return '(%s %s %s)' % (lc, cop, rc), 'l' if op in ('==', '!=', '<', '<=', '>', '>=', '.and.', '.or.') else t
        if k == 'paren':
            c, t = self.subst_section(e[1], vars_, lhs_lo)
            return '(' + c + ')', t
        if k == 'un':
            c, t = self.subst_section(e[2], vars_, lhs_lo)
            return '(%s%s)' % ('-' if e[1] == '-' else '!', c), t
        return self.ex(e)

    def off(self, var, lhs_lo, my_lo):
        if lhs_lo == my_lo:
            return var
        return '(%s - (%s) + (%s))' % (var, lhs_lo, my_lo)

    def emit_array_assign(self, lhs, rhs, ind):
        rd, s = self.range_dims(lhs)
        vars_ = [self.tmp('i') for _ in rd]
        lo_c = [self.ex(lo)[0] if lo is not None else '1' for _, lo, _ in rd]
        hi_c = [self.ex(hi)[0] for _, _, hi in rd]
        lc, _ = self.subst_section(lhs, vars_, lo_c)
        rc, _ = self.subst_section(rhs, vars_, lo_c)
        out = []
        pad = ind
        for j in range(len(rd) - 1, -1, -1):
            out.append(pad + 'for (int %s = %s; %s <= %s; ++%s)' % (vars_[j], lo_c[j], vars_[j], hi_c[j], vars_[j]))
            pad += '  '
        out.append(pad + '%s = %s;' % (lc, rc))
        return out

    # ------------------------------------------------------------ routine
    def signature(self, header_only=False):
        R = self.R
        ps = []
        for a in R.args:
            s = self.tab.get(a)
            if s is None:
                raise Unsupported('dummy %s undeclared in %s' % (a, R.name))
            if s.ftype == 'type' and s.dims is None:
                if s.optional or s.pointer:
                    ps.append('%s* %s_p' % (s.tname, mangle(a)))
                else:
                    ps.append('%s& %s' % (s.tname, mangle(a)))
                self.need_type(s.tname)
                continue
            if s.ftype == 'type':
                self.need_type(s.tname)
            ct = ctype_of(s)
            nm = mangle(a)
            if s.ftype == 'character' and s.dims is None:
                if s.optional:
                    ps.append('std::string* %s_p' % nm)  # optional character: present when non-null
                else:
                    ps.append('std::string %s' % nm)
                continue
            if s.dims is None and s.pointer:
                ps.append('%s* %s' % (ct, nm))  # scalar pointer dummy (dereferenced on use)
                continue
            if s.dims is not None and any(d[2] == 'a' for d in s.dims):
                rk = len(s.dims)
                if s.optional and (s.pointer or s.alloc):
                    ps.append('%s%d<%s>* %s_p' % ('V' if s.pointer else 'A', rk, ct, nm))
                elif s.pointer:
                    ps.append('V%d<%s>& %s' % (rk, ct, nm))
                elif s.alloc:
                    ps.append('A%d<%s>& %s' % (rk, ct, nm))
                elif s.optional:
                    ps.append('V%d<%s>* %s_p' % (rk, ct, nm))
                else:
                    ps.append('V%d<%s> %s_v' % (rk, ct, nm))
            elif s.dims is not None:
                ps.append('%s* %s_p' % (ct, nm))
            elif s.optional:
                ps.append('%s* %s_p' % (ct, nm))
            elif s.intent == 'in' or s.param:
                ps.append('%s %s' % (ct, nm))
            else:
                ps.append('%s& %s' % (ct, nm))
        if R.kind == 'function':
            rt = self.tab[R.result or R.name].ctype()
        else:
            rt = 'void'
        return '%s %s(%s)' % (rt, R.name, ', '.join(ps))

    def view_decl(self, s, name, ptr):
        rk = len(s.dims)
        ct = ctype_of(s)
        los = []
        ns = []
        for d in s.dims:
            if d[2] == 'e':
                lo = self.ex(d[0])[0] if d[0] is not None else '1'
                hi = self.ex(d[1])[0]
                los.append(lo)
                ns.append('(%s) - (%s) + 1' % (hi, lo) if d[0] is not None else '(%s)' % hi)
            elif d[2] == '*':
                los.append('1')
                ns.append('1')
            elif d[2] == 'a' and len(s.dims) == 1:
                los.append('1')
                ns.append('1')
            else:
                raise Unsupported('assumed-shape dummy ' + name)
        if rk == 1:
            return 'V1<%s> %s{%s, %s};' % (ct, mangle(name), ptr, los[0])
        if rk == 2:
            return 'V2<%s> %s{%s, %s, %s, %s, %s};' % (ct, mangle(name), ptr, los[0], ns[0], los[1], ns[1])
        if rk == 3:
            return 'V3<%s> %s{%s, %s, %s, %s, %s, %s, %s};' % (ct, mangle(name), ptr, los[0], ns[0], los[1], ns[1], los[2], ns[2])
        if rk == 4:
            return 'V4<%s> %s{%s, %s, %s, %s, %s, %s, %s, %s, %s};' % (ct, mangle(name), ptr, los[0], ns[0], los[1], ns[1], los[2], ns[2], los[3], ns[3])
        raise Unsupported('rank %d dummy %s' % (rk, name))

    def local_decl(self, s):
        ct = ctype_of(s)
        nm = mangle(s.name)
        if s.ftype == 'character':
            if s.dims is not None:
                rk = len(s.dims)
                if s.pointer:
                    return '[[maybe_unused]] V%d<std::string> %s;' % (rk, nm)
                if s.alloc:
                    return '[[maybe_unused]] A%d<std::string> %s;' % (rk, nm)
                if s.init and rk == 1:
                    e = parse_expr(s.init)
                    if e[0] == 'ctor':
                        lo = self.ex(s.dims[0][0])[0] if s.dims[0][0] is not None else '1'
                        items = ', '.join('std::string(%s)' % self.ex(x)[0] for x in e[1])
                        return 'A1<std::string> %s = mk1<std::string>(%s, {%s});' % (nm, lo, items)
                vals = getattr(s, 'data', None)
                if vals and rk == 1:
                    lo = self.ex(s.dims[0][0])[0] if s.dims[0][0] is not None else '1'
                    items = ', '.join('std::string(%s)' % self.ex(parse_expr(x))[0] for x in vals)
                    return 'static A1<std::string> %s = mk1<std::string>(%s, {%s});' % (nm, lo, items)
                if all(d[2] == 'e' for d in s.dims) and s.init and parse_expr(s.init)[0] != 'ctor':
                    # an initialised local is SAVEd
                    parts = ', '.join('%s, %s' % (self.ex(d[0])[0] if d[0] is not None else '1', self.ex(d[1])[0])
                                      for d in s.dims)
                    return 'static A%d<std::string> %s(%s, std::string(%s));' % (rk, nm, parts, self.ex(parse_expr(s.init))[0])
                if all(d[2] == 'e' for d in s.dims) and not s.init and getattr(s, 'data_secs', None):
                    # data x(i, :) /.../ statements: a SAVEd array filled once, section by section
                    parts = ', '.join('%s, %s' % (self.ex(d[0])[0] if d[0] is not None else '1', self.ex(d[1])[0])
                                      for d in s.dims)
                    fills = []
                    for subs, vals in s.data_secs:
                        if len(subs) != rk or sum(1 for x in subs if x == ':') > 1:
                            raise Unsupported('data statement for ' + s.name)
                        idx = [None if x == ':' else self.ex(parse_expr(x))[0] for x in subs]
                        if None in idx:
                            j = idx.index(None)
                            lo = self.ex(s.dims[j][0])[0] if s.dims[j][0] is not None else '1'
                            for n_, v in enumerate(vals):
                                ii = list(idx)
                                ii[j] = '(%s) + %d' % (lo, n_)
                                fills.append('%s(%s) = std::string(%s);' % (nm, ', '.join(ii), self.ex(parse_expr(v))[0]))
                        else:
                            if len(vals) != 1:
                                raise Unsupported('data statement for ' + s.name)
                            fills.append('%s(%s) = std::string(%s);' % (nm, ', '.join(idx), self.ex(parse_expr(vals[0]))[0]))
                    return ('static A%d<std::string> %s(%s, std::string()); static const bool %s_data = [&]() { %s return true; }(); '
                            '(void)%s_data;' % (rk, nm, parts, nm, ' '.join(fills), nm))
                if all(d[2] == 'e' for d in s.dims) and not s.init:
                    parts = ', '.join('%s, %s' % (self.ex(d[0])[0] if d[0] is not None else '1', self.ex(d[1])[0])
                                      for d in s.dims)
                    return '[[maybe_unused]] A%d<std::string> %s(%s, std::string());' % (rk, nm, parts)
                raise Unsupported('character array local ' + s.name)
            if s.param:
                return 'const std::string %s = %s;' % (nm, self.ex(parse_expr(s.init))[0])
            return 'std::string %s;' % nm
        if s.ftype == 'type':
            self.need_type(s.tname)
            if s.dims is None:
                if s.pointer:
                    return '%s* %s = nullptr;' % (ct, nm)
                return '%s %s;' % (ct, nm)
        if s.dims is None:
            if s.param:
                init = self.ex(parse_expr(s.init))[0]
                return 'const %s %s = %s;' % (ct, nm, init)
            if s.init is not None:
                init = self.ex(parse_expr(s.init))[0]
                return 'static %s %s = %s;' % (ct, nm, init)
            if getattr(s, 'data_grp', False):
                return 'static thread_local %s %s = %s();' % (ct, nm, ct)
            if s.pointer and not s.dummy:
                return '[[maybe_unused]] %s* %s = nullptr;' % (ct, nm)
            if s.ftype == 'logical':
                return '[[maybe_unused]] lg %s = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)' % nm
            return '[[maybe_unused]] %s %s = uninit_value<%s>();' % (ct, nm, ct)
        rk = len(s.dims)
        if rk > 5:
            return '// rank-%d array %s not supported (unused)' % (rk, nm)
        if s.pointer:
            return '[[maybe_unused]] V%d<%s> %s;' % (rk, ct, nm)
        if s.alloc:
            return '[[maybe_unused]] A%d<%s> %s;' % (rk, ct, nm)
        if s.param:
            return self.param_array_decl(s)
        if s.init is not None and not s.alloc and not s.pointer:
            # an initialised local array is SAVEd (implicitly): a static, set once
            parts = ', '.join('%s, %s' % (self.ex(d[0])[0] if d[0] is not None else '1', self.ex(d[1])[0])
                              for d in s.dims)
            e = parse_expr(s.init)
            if e[0] == 'ctor':
                if rk != 1:
                    raise Unsupported('initialised rank-%d local %s' % (rk, s.name))
                lo = self.ex(s.dims[0][0])[0] if s.dims[0][0] is not None else '1'
                items = ', '.join(self.ex(x)[0] for x in e[1])
                return 'static A1<%s> %s = mk1<%s>(%s, {%s});' % (ct, nm, ct, lo, items)
            def _arr(x):
                if isinstance(x, (tuple, list)):
                    if len(x) >= 2 and x[0] == 'name' and isinstance(x[1], str):
                        sy = self.sym(x[1])
                        return sy is not None and sy.dims is not None
                    return any(_arr(y) for y in x)
                return False
            if _arr(e) or e[0] in ('call', 'ctor'):
                raise Unsupported('initialised local array ' + s.name)
            return 'static A%d<%s> %s(%s, %s);' % (rk, ct, nm, parts, self.ex(e)[0])
        if getattr(s, 'data_grp', False):
            # DATA-initialised: static storage (zero where no value is given), filled once (data_fill)
            parts = ', '.join('%s, %s' % (self.ex(d[0])[0] if d[0] is not None else '1', self.ex(d[1])[0])
                              for d in s.dims)
            return 'static thread_local A%d<%s> %s(%s, %s());' % (rk, ct, nm, parts, ct)
        parts = []
        for d in s.dims:
            if d[2] != 'e':
                raise Unsupported('bad local dims ' + s.name)
            lo = self.ex(d[0])[0] if d[0] is not None else '1'
            parts.append('%s, %s' % (lo, self.ex(d[1])[0]))
        return '[[maybe_unused]] A%d<%s> %s(%s);' % (rk, ct, nm, ', '.join(parts))

    def data_fill(self, gi, tg, vals, ind):
        """one DATA group: the values in order into the targets, once per thread (DATA is static storage)"""
        names = []
        for x in tg:
            _data_names_f(x, names)
        syms = [self.tab[n] for n in names]
        cts = sorted(set(ctype_of(s) for s in syms))
        vt = cts[0] if len(cts) == 1 else 'double'
        if len(cts) > 1 and any(c not in ('double', 'int') for c in cts):
            raise Unsupported('data statement mixing types ' + ', '.join(names))
        code = []

        def gen(t):
            if t[0] == 'do':
                v = mangle(t[2])
                lo, hi, st = (self.ex(parse_expr(x))[0] for x in t[3:6])
                code.append('for (int %s = %s; (%s) > 0 ? %s <= %s : %s >= %s; %s += %s) {' % (v, lo, st, v, hi, v, hi, v, st))
                for x in t[1]:
                    gen(x)
                code.append('}')
                return
            s = self.tab[t[1]]
            nm = mangle(t[1])
            ct = ctype_of(s)
            if s.dims is None:
                if t[2] is not None:
                    raise Unsupported('data target ' + t[1])
                code.append('%s = static_cast<%s>(_v[_p++]);' % (nm, ct))
                return
            subs = t[2] if t[2] is not None else [':'] * len(s.dims)
            if len(subs) != len(s.dims) or any(x != ':' and ':' in x for x in subs):
                raise Unsupported('data target ' + t[1])
            idx, loops = [], []
            for j, x in enumerate(subs):
                if x == ':':
                    lo = self.ex(s.dims[j][0])[0] if s.dims[j][0] is not None else '1'
                    hi = self.ex(s.dims[j][1])[0]
                    iv = '_d%d' % j
                    loops.append('for (int %s = %s; %s <= %s; ++%s)' % (iv, lo, iv, hi, iv))
                    idx.append(iv)
                else:
                    idx.append(self.ex(parse_expr(x))[0])
            code.append(' '.join(reversed(loops)) + (' ' if loops else '') +
                        '%s(%s) = static_cast<%s>(_v[_p++]);' % (nm, ', '.join(idx), ct))

        for x in tg:
            gen(x)
        vv = ', '.join(self.ex(parse_expr(v))[0] for v in vals)
        return [ind + 'static thread_local const bool _data%d = [&]() {' % gi,
                ind + '  static const %s _v[] = {%s};' % (vt, vv),
                ind + '  std::size_t _p = 0;'] + [ind + '  ' + c for c in code] + [
                ind + '  if (_p != std::size(_v)) throw std::runtime_error("%s: DATA value count");' % self.R.name,
                ind + '  return true;',
                ind + '}();',
                ind + '(void)_data%d;' % gi]

    def param_array_decl(self, s):
        ct = ctype_of(s)
        nm = mangle(s.name)
        rk = len(s.dims)
        e = parse_expr(s.init)
        if rk == 1 and e[0] == 'ctor':
            lo = self.ex(s.dims[0][0])[0] if s.dims[0][0] is not None else '1'
            items = ', '.join(self.ex(x)[0] for x in e[1])
            return 'A1<%s> %s = mk1<%s>(%s, {%s});' % (ct, nm, ct, lo, items)
        if (e[0] == 'call' and e[1] == ('name', 'reshape') and len(e[2]) == 2 and e[2][0][0] == 'ctor'
                and e[2][1][0] == 'ctor' and len(e[2][1][1]) == rk and all(d[2] == 'e' for d in s.dims)):
            # reshape([x1, x2, ...], [n1, n2, ...]): the values in column-major order (a SAVEd constant table)
            parts = ', '.join('%s, %s' % (self.ex(d[0])[0] if d[0] is not None else '1', self.ex(d[1])[0]) for d in s.dims)
            items = ', '.join(self.ex(x)[0] for x in e[2][0][1])
            return ('static A%d<%s> %s = []() { A%d<%s> a(%s); const %s xs[] = {%s}; '
                    'for (std::size_t i = 0; i < a.v.size() && i < sizeof(xs) / sizeof(xs[0]); ++i) a.v[i] = xs[i]; '
                    'return a; }();' % (rk, ct, nm, rk, ct, parts, ct, items))
        raise Unsupported('parameter array ' + s.name)

    def dump_stmts(self, ind):
        R = self.R
        ent, ext = [], []
        for a in R.args:
            s = self.tab[a]
            if s.ftype not in ('real', 'integer', 'logical') or s.optional:
                continue
            if s.dims is not None:
                if any(d[2] != 'e' for d in s.dims):
                    continue
                cnt = '*'.join('((%s) - (%s) + 1)' % (self.ex(d[1])[0], self.ex(d[0])[0] if d[0] is not None else '1') for d in s.dims)
                ptr = '%s_p' % mangle(a)
            else:
                cnt = '1'
                ptr = '&%s' % mangle(a)
            fn = {'real': 'd', 'integer': 'i', 'logical': 'l'}[s.ftype]
            tag = '%s:%%s:%s' % (R.name, a)
            if s.ftype == 'real' and s.ctype() != 'double':
                continue
            inn = s.intent in ('in', 'inout', None)
            out = s.intent in ('out', 'inout')
            if inn:
                ent.append(ind + 'dbg::%s("%s:IN:%s", %s, %s);' % (fn, R.name, a, ptr, cnt))
            if out:
                ext.append(ind + '  dbg::%s("%s:OUT:%s", %s, %s);' % (fn, R.name, a, ptr, cnt))
        return ent, ext

    def emit(self):
        R = self.R
        lines = []
        sig = self.signature()
        lines.append('// %s (%s lines %d-%d)' % (R.name, os.path.basename(R.file), R.first, R.last))
        lines.append(sig + ' {')
        ind = '  '
        # using declarations for module symbols (collected after body emission)
        body = []
        # dummy views
        for a in R.args:
            s = self.tab[a]
            if s.dims is not None and any(d[2] == 'a' for d in s.dims) and s.optional and (s.pointer or s.alloc):
                body.append(ind + '%s%d<%s>& %s = cm_opt(%s_p);' % ('V' if s.pointer else 'A', len(s.dims), ctype_of(s), mangle(a), mangle(a)))
            elif s.dims is not None and any(d[2] == 'a' for d in s.dims):
                if not s.alloc:
                    los = ', '.join((self.ex(d[0])[0] if d[0] is not None else '1') for d in s.dims)
                    if s.optional:
                        body.append(ind + 'V%d<%s> %s = %s_p ? rebase(*%s_p, %s) : V%d<%s>{};' % (len(s.dims), ctype_of(s), mangle(a), mangle(a), mangle(a), los, len(s.dims), ctype_of(s)))
                    else:
                        body.append(ind + 'V%d<%s> %s = rebase(%s_v, %s);' % (len(s.dims), ctype_of(s), mangle(a), mangle(a), los))
            elif s.dims is not None:
                try:
                    body.append(ind + self.view_decl(s, a, mangle(a) + '_p'))
                except Unsupported as e:
                    body.append(ind + '/* F2C-UNSUPPORTED: %s */' % e)
                    self.warn.append(str(e))
        # locals: params first then others in order
        locs = [s for s in R.decls if not s.dummy and s.name != (R.result or R.name) and s.module is None]
        for s in [x for x in locs if x.param] + [x for x in locs if not x.param]:
            try:
                d = self.local_decl(s)
                if getattr(s, 'save', False) and not s.param and not re.search(r'^(\[\[maybe_unused\]\] )?(static|const) ', d):
                    # SAVE: the value (and an allocation a pointer may still refer to) outlives the call
                    d = ('[[maybe_unused]] static ' + d[len('[[maybe_unused]] '):]) if d.startswith('[[maybe_unused]] ') else 'static ' + d
            except Unsupported as e:
                body.append(ind + '/* F2C-UNSUPPORTED: %s */' % e)
                self.warn.append(str(e))
                continue
            if d:
                body.append(ind + d)
        for gi, (tg, vals) in enumerate(getattr(R, 'data_groups', [])):
            try:
                body += self.data_fill(gi, tg, vals, ind)
            except Unsupported as e:
                body.append(ind + '/* F2C-UNSUPPORTED: %s */' % e)
                self.warn.append(str(e))
        if R.kind == 'function':
            s = self.tab[R.result or R.name]
            body.append(ind + '%s %s = uninit_value<%s>();' % (s.ctype(), mangle(R.result or R.name), s.ctype()))
        bl = self.emit_block(R.body, ind)
        if R.name in DUMP and R.kind == 'subroutine':
            ent, ext = self.dump_stmts(ind)
            bl = ent + [ind + 'auto _dbg_guard = dbg::guard([&]() {'] + ext + [ind + '});'] + bl
        # collect used module names from emitted text
        text = '\n'.join(bl)
        usings = []
        for mod, names in self.uses_ns.items():
            used = [n for n in dict.fromkeys(names) if re.search(r'(?<![\w.])%s(?!\w)' % re.escape(mangle(n[0])), text + '\n'.join(body))]
            for local, orig in used:
                if local == orig:
                    usings.append(ind + 'using %s::%s;' % (mod, mangle(orig)))
                else:
                    usings.append(ind + 'const auto& %s = %s::%s;' % (mangle(local), mod, mangle(orig)))
                self.used_mods.setdefault(mod, []).append(orig)
        lines += usings + body + bl
        if R.kind == 'function':
            lines.append(ind + 'return %s;' % mangle(R.result or R.name))
        lines.append('}')
        return lines


INIT_TEXT = '''
// Module state the conv_gr kernel reads (um_physics_init_mod, jules init, um_sizes_init, ...).
void init_conv_gr(const lfric::NamelistFile& nml, int ncells) {
  using namespace lfric::physics;
  planet_constants_mod::init(nml);
  planet_constants_mod::init_radius(nml);
  cv_run_mod::init_gr(nml);
  cv_dependent_switch_mod::init(cv_run_mod::adapt, cv_run_mod::termconv, cv_run_mod::icvdiag,
                                cv_run_mod::l_cv_conserve_check);
  jules_control_init_mod::init(nml);
  jules_surface_mod::init_srf_ex_cnv_gust(nml);
  mixing_config_mod::init(nml);
  timestepping_config_mod::init(nml);
  microphysics_config_mod::init(nml);
  timestep_mod::init(nml);
  nlsizes_namelist_mod::init_bl_levels(nml);
  nlsizes_namelist_mod::init_n_cca_lev(nml);
  tuning_segments_mod::init_conv_gr_segment(nml, ncells);
  if (nml.get_string("cloud", "scheme") != "pc2") throw std::runtime_error("conv_gr: cloud scheme /= pc2 not ported");
  cloud_inputs_mod::i_cld_vn = cloud_inputs_mod::i_cld_pc2;
  cloud_inputs_mod::allicetdegc = -20.0;
  cloud_inputs_mod::starticetkelvin = 263.15;
  cloud_inputs_mod::i_pc2_conv_coupling = 3;
}
'''


def write_kernel(outdir, byfile, g):
    R = g.R
    kdir = os.environ.get('F2C_KERNEL_DIR') or os.path.join(tempfile.gettempdir(), 'f2c_kernel_draft')  # (not used by this translator)
    os.makedirs(kdir, exist_ok=True)
    rec = [l.strip().split('|')[1] for l in open(os.path.join(ROOT, 'reference/atm/scm-bomex/kcap/conv_gr.args'))]
    src = open(os.path.join(outdir, 'conv_gr_kernel_mod.cpp')).read()
    extra = ''.join('#include "%s"\n' % inc('physics/um/modules/%s.hpp' % m) for m in ('planet_constants_mod', 'cv_run_mod', 'cv_dependent_switch_mod',
                    'jules_control_init_mod', 'jules_surface_mod', 'mixing_config_mod', 'timestepping_config_mod',
                    'microphysics_config_mod', 'timestep_mod', 'nlsizes_namelist_mod', 'tuning_segments_mod', 'cloud_inputs_mod'))
    src = src.replace('#include "%s"' % inc('physics/um/conv_gr_kernel_mod.hpp'), '#include "interfaces/physics_schemes_interface/kernel/conv_gr.hpp"\n#include "support/kcap.hpp"\n' + extra)
    src = src.replace('conv_gr_code(', 'conv_gr_code(', 1)
    calls = []
    for a, rn in zip(R.args, rec):
        s = g.tab[a]
        if s.dims is None:
            calls.append('r.%s("%s")' % ('i4s' if s.ftype == 'integer' else 'r8s', rn))
        else:
            acc = 'i4' if s.ftype == 'integer' else 'r8'
            if s.pointer:
                calls.append('r.get("%s").count() == 1 ? nullptr : r.%s("%s")' % (rn, acc, rn))
            else:
                calls.append('r.%s("%s")' % (acc, rn))
    runner = (INIT_TEXT + '\nnamespace {\n\nvoid run(kcap::Record& r, const kcap::Context& ctx) {\n  init_conv_gr(ctx.config, r.i4s("ncell_2d_no_halos"));\n  conv_gr_code(\n      ' +
              ',\n      '.join(calls) + ');\n}\n\n}  // namespace\n\nLFRIC_KCAP_KERNEL("conv_gr", run);\n')
    idx = src.rindex('}  // namespace lfric::physics')
    src = src[:idx] + runner + '\n' + src[idx:]
    hdr = open(os.path.join(outdir, 'conv_gr_kernel_mod.hpp')).read()
    hdr = hdr.replace('support/f2c_rt.hpp', 'support/f2c_rt.hpp')
    with open(os.path.join(kdir, 'conv_gr.cpp'), 'w') as f:
        f.write(src)
    with open(os.path.join(kdir, 'conv_gr.hpp'), 'w') as f:
        f.write(hdr)
    os.remove(os.path.join(outdir, 'conv_gr_kernel_mod.cpp'))
    os.remove(os.path.join(outdir, 'conv_gr_kernel_mod.hpp'))


def translate(rname, cov_mode=True):
    R = find_routine(rname)
    if R is None:
        raise SystemExit('no routine ' + rname)
    cov = coverage(R.file) if cov_mode else None
    g = Gen(R, cov, None)
    lines = g.emit()
    return g, lines


GEN_STEM_HDR = 'physics/ukca/gen/%s.hpp'


def hand_names(outroot):
    p = os.path.join(outroot, 'skip.txt')
    return set(open(p).read().split()) if os.path.exists(p) else set()


def main():
    outroot = os.path.abspath(sys.argv[1])
    roots = sys.argv[2:]
    gendir = os.path.join(outroot, 'gen')
    moddir = os.path.join(outroot, 'modules')
    os.makedirs(gendir, exist_ok=True)
    done = {}
    work = list(roots)
    byfile = collections.OrderedDict()
    skip = hand_names(outroot)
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
            print('FAILED', n, type(ex).__name__, ex)
            continue
        done[n] = g
        stem = os.path.basename(R.file)[:-4]
        byfile.setdefault(stem, []).append((n, g, lines))
        for c in g.callees:
            if c not in done and c not in work:
                work.append(c)
        for w in g.warn:
            print('WARN %s: %s' % (n, w))
    for stem, items in byfile.items():
        with open(os.path.join(gendir, stem + '.cpp'), 'w') as f:
            f.write('// %s (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py\n' % stem)
            f.write('#include "%s"\n\n#include <cmath>\n#include <limits>\n#include <stdexcept>\n#include <string>\n\n#include "support/cm_rt.hpp"\n#include "ukca/types.hpp"\n#include "ukca/host/qsat_mod.hpp"\n%s' % (inc(GEN_STEM_HDR % stem), '#include "science/physics_schemes/um/dbg.hpp"\n' if DUMP else ''))
            mods = collections.OrderedDict()
            for n, g, lines in items:
                for m, nm in g.used_mods.items():
                    mods.setdefault(m, []).extend(nm)
            for m in mods:
                f.write('#include "%s"\n' % f2c_ext.mod_include(sys.modules[__name__], m))
                MODNEED.setdefault(m, set()).update(mods[m])
            callee_hdrs = collections.OrderedDict()
            for n, g, lines in items:
                for c in g.callees:
                    cr = find_routine(c)
                    if cr is not None:
                        cs = os.path.basename(cr.file)[:-4]
                        if c in skip:
                            callee_hdrs['physics/ukca/hand/%s.hpp' % c] = 1
                        elif cs != stem:
                            callee_hdrs[GEN_STEM_HDR % cs] = 1
            for n, g, lines in items:
                for hn in g.hand_used:
                    callee_hdrs['physics/ukca/hand/%s.hpp' % hn] = 1
            for cs in callee_hdrs:
                f.write('#include "%s"\n' % inc(cs))
            f.write('\nnamespace lfric::physics::uk {\n\n')
            for n, g, lines in items:
                f.write('\n'.join(lines) + '\n\n')
            f.write('}  // namespace lfric::physics::uk\n')
        with open(os.path.join(gendir, stem + '.hpp'), 'w') as f:
            f.write('// %s (UKCA)\n#pragma once\n\n#include <string>\n\n#include "support/cm_rt.hpp"\n#include "ukca/types.hpp"\n\nnamespace lfric::physics::uk {\n\n' % stem)
            for n, g, lines in items:
                f.write(g.signature() + ';\n')
            f.write('\n}  // namespace lfric::physics::uk\n')
    report = []
    f2c_ext.modgen2(sys.modules[__name__], MODNEED, moddir, report)
    print('\n'.join(report))
    f2c_ext.write_types(sys.modules[__name__], os.path.join(outroot, 'types.hpp'))
    with open(os.path.join(outroot, 'gen_files.txt'), 'w') as f:
        f.write(' '.join(repo_rel(os.path.join(gendir, st + '.cpp')) for st in byfile))
    print('translated', ' '.join(done))


# ---------------------------------------------------------------- module headers
def modgen(need, moddir, apply=False):
    """need: {module: set(names)}; appends missing entities to moddir/<module>.hpp"""
    byfile = collections.OrderedDict()
    for mod, names in need.items():
        for n in sorted(names):
            r = module_sym(mod, n)
            if r is None:
                byfile.setdefault(mod, {}).setdefault('?', []).append(n)
                continue
            s, defmod, orig = r
            byfile.setdefault(defmod, {}).setdefault('syms', {})[orig] = s
    report = []

    def ast_names(e, out):
        if isinstance(e, tuple):
            if e and e[0] == 'name':
                out.add(e[1])
            for x in e[1:]:
                ast_names(x, out)
        elif isinstance(e, list):
            for x in e:
                ast_names(x, out)

    def dep_names(s):
        out = set(re.findall(r'[a-z_][a-z0-9_]*', s.init)) if s.init else set()
        for dd in (s.dims or []):
            ast_names(dd, out)
        return out
    # closure: names an init expression or dimension needs, in the defining module or imported by it
    changed = True
    while changed:
        changed = False
        for defmod in list(byfile):
            syms = byfile[defmod].setdefault('syms', {})
            mi = parsed(find_module(defmod))[0][defmod]
            for n in list(syms):
                for m in dep_names(syms[n]):
                    if m in syms or m == n:
                        continue
                    s2 = next((x for x in mi['decls'] if x.name == m), None)
                    if s2 is not None:
                        syms[m] = s2
                        changed = True
                        continue
                    r = module_sym(defmod, m)
                    if r is not None:
                        s3, dm3, o3 = r
                        d3 = byfile.setdefault(dm3, {}).setdefault('syms', {})
                        if o3 not in d3:
                            d3[o3] = s3
                            changed = True
    for defmod, d in byfile.items():
        path = find_header('um/modules', defmod + '.hpp') or os.path.join(moddir, defmod + '.hpp')
        existing = open(path).read() if os.path.exists(path) else ''
        missing = []
        mi = parsed(find_module(defmod))[0][defmod]
        order = {s.name: i for i, s in enumerate(mi['decls'])}
        syms = d.get('syms', {})
        # closure over init-expression dependencies
        todo = []
        while todo:
            n = todo.pop()
            s = syms[n]
            if s.init:
                for m in re.findall(r'[a-z_][a-z0-9_]*', s.init):
                    for s2 in mi['decls']:
                        if s2.name == m and m not in syms:
                            syms[m] = s2
                            todo.append(m)
        names = sorted(syms, key=lambda n: order.get(n, 0))
        missing = [n for n in names if not re.search(r'\b%s\b' % re.escape(n), existing)]
        R = Routine()
        R.name = defmod
        R.module = None
        R.file = find_module(defmod)
        R.decls = []
        R.uses = [(u, nm) for u, nm in mi['uses']]
        g = Gen(R, None, None)
        for s in mi['decls']:
            g.tab[s.name] = s
        out = []
        for n in missing:
            s = syms[n]
            ct = s.ctype()
            try:
                if s.ftype == 'type' or s.dims is not None:
                    out.append('// F2C-TODO: %s (%s, rank %d)' % (n, s.ftype, s.rank()))
                    continue
                if s.ftype == 'character':
                    continue
                nm = mangle(n)
                if s.param:
                    out.append('constexpr %s %s = %s;' % ('bool' if ct == 'lg' else ct, nm, g.ex(parse_expr(s.init))[0]))
                elif s.init:
                    out.append('inline %s %s = %s;' % ('bool' if ct == 'lg' else ct, nm, g.ex(parse_expr(s.init))[0]))
                else:
                    zero = 'false' if s.ftype == 'logical' else '0'
                    ty = 'bool' if s.ftype == 'logical' else ct
                    out.append('inline %s %s = %s;  // set in init' % (ty, nm, zero if s.ftype in ('logical', 'real', 'integer') else zero))
            except Unsupported as e:
                out.append('// F2C-TODO: %s: %s' % (n, e))
        if d.get('?'):
            report.append('%s: not found: %s' % (defmod, d['?']))
        if existing and 'constexpr int imdi' not in existing:
            out = [x.replace('= imdi;', '= -2147483647;  // imdi').replace('= rmdi;', '= -32768.0 * 32768.0;  // rmdi') for x in out]
        if out:
            if existing:
                idx = existing.rindex('}  // namespace')
                new = existing[:idx] + '\n// (added for conv_gr)\n' + '\n'.join(out) + '\n\n' + existing[idx:]
            else:
                pre = ''
                if 'imdi' in '\n'.join(out):
                    pre += 'constexpr int imdi = -2147483647;\n'
                if 'rmdi' in '\n'.join(out):
                    pre += 'constexpr double rmdi = -32768.0 * 32768.0;\n'
                out = ([pre] if pre else []) + out
                new = ('// Mirror of %s (UM): the items used by the conv_gr port (generated by f2c.py;\n// values set at run time are assigned in init functions below).\n#pragma once\n\n'
                       '#include <stdexcept>\n#include <string>\n\n#include "infrastructure/namelist.hpp"\n\nnamespace lfric::physics::%s {\n\n' % (defmod, defmod)
                       + '\n'.join(out) + '\n\n}  // namespace lfric::physics::%s\n' % defmod)
            report.append('%s: %s %d new' % (defmod, 'append' if existing else 'create', len(out)))
            if apply:
                with open(path, 'w') as f:
                    f.write(new)
            else:
                print('=====', path)
                print('\n'.join(out))
    return report

import f2c_ext
f2c_ext.install(sys.modules[__name__])

if __name__ == '__main__':
    main()
