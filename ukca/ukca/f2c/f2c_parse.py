# Fortran (free form) reader for the conv_gr port: logical lines, declarations,
# statement tree, expression AST.  Used by f2c.py.
import re, os, sys, pickle, tempfile, hashlib

def _find_apps():
    """The lfric_apps clone: LFRIC_APPS_DIR, else an ancestor of this file, else a clone beside this repository."""
    d = os.environ.get('LFRIC_APPS_DIR')
    if d:
        return os.path.abspath(os.path.expanduser(d))
    p = os.path.dirname(os.path.abspath(__file__))
    while p != os.path.dirname(p):
        if os.path.basename(p) in ('lfric_apps', 'elf-rick-apps'):
            return p
        p = os.path.dirname(p)
    p = os.path.dirname(os.path.abspath(__file__))
    while p != os.path.dirname(p):
        for n in ('lfric_apps', 'elf-rick-apps'):
            if os.path.isdir(os.path.join(os.path.dirname(p), n, 'reference')):
                return os.path.join(os.path.dirname(p), n)
        p = os.path.dirname(p)
    raise SystemExit('lfric_apps not found: set LFRIC_APPS_DIR')


ROOT = _find_apps()  # the lfric_apps clone (reference/ lives here)
WORK = os.path.join(ROOT, 'reference/src/lfric_apps/applications/lfric_atm/working')


# ---------------------------------------------------------------- where headers live
# The generated code names headers by their place in the six repositories (lfric_apps, lfric_core, jules, socrates,
# ukca, casim; each also exists as a separate elf-rick-<name> clone).  An include path is relative to the root of the
# repository that holds the header, e.g. "science/physics_schemes/um/x.hpp" (lfric_apps), "support/x.hpp"
# (lfric_core), "ukca/host/x.hpp" (ukca).  The old monorepo names the translators were written for ("physics/um/x.hpp")
# are still what they ask for; inc() and header_dirs() turn them into the layout.
_REPOS = (('apps', 'lfric_apps'), ('core', 'lfric_core'), ('jules', 'jules'), ('socrates', 'socrates'), ('ukca', 'ukca'), ('casim', 'casim'))
_REPO_OF_TOP = {'science': 'apps', 'interfaces': 'apps', 'support': 'core', 'jules': 'jules', 'socrates': 'socrates', 'ukca': 'ukca', 'casim': 'casim'}


def _clone_dirs():
    base = os.path.dirname(ROOT)
    d = {}
    for short, name in _REPOS:
        p = os.environ.get('LFRIC_%s_DIR' % name.upper())
        if short == 'apps':
            p = ROOT
        for c in ([os.path.expanduser(p)] if p else []) + [os.path.join(base, name), os.path.join(base, 'elf-rick-' + short)]:
            if os.path.isdir(c):
                d[short] = os.path.abspath(c)
                break
    return d


CLONES = _clone_dirs()


def _home():
    """The repository this copy of the translator lives in (decides which host/ shims it prefers)."""
    p = os.path.dirname(os.path.abspath(__file__))
    while p != os.path.dirname(p):
        b = os.path.basename(p)
        for short, name in _REPOS:
            if b in (name, 'elf-rick-' + short):
                return short
        p = os.path.dirname(p)
    return 'apps'


HOME = _home()


def repo_dir(subdir):
    """(repository root, path) for an include directory such as 'science/physics_schemes/um'"""
    r = CLONES.get(_REPO_OF_TOP.get(subdir.split('/')[0], 'apps'))
    return (r, os.path.join(r, subdir)) if r else (None, None)


def _old_dir_candidates(d):
    """Include directories, best first, for the old monorepo directory physics/<d> (d relative to physics/)."""
    first, _, rest = d.partition('/')
    tail = ('/' + rest) if rest else ''
    if first == 'um':
        host = {'jules': ['jules/host'], 'ukca': ['ukca/host'], 'casim': ['casim/host']}.get(HOME, [])
        if host:  # jules, ukca and casim build on their own: they see the UM only through their host/ shims
            return [h + tail.replace('/modules', '') for h in host]
        return ['science/physics_schemes/um' + tail, 'jules/host' + tail.replace('/modules', '')]
    if first in ('comorph', 'hoc', 'stph'):
        return ['science/physics_schemes/' + d]
    if first == 'ukca':
        return ['ukca' + tail, 'interfaces/physics_schemes_interface/ukca' + tail, 'science/physics_schemes/ukca' + tail]
    if first == 'socrates':
        return ['socrates' + tail, 'interfaces/socrates_interface' + tail]
    if first == 'jules':
        return ['jules' + tail, 'interfaces/jules_interface' + tail] + ([] if tail else ['science/physics_schemes/um'])
    if first == 'casim':
        return ['casim' + tail, 'interfaces/physics_schemes_interface/casim' + tail, 'science/physics_schemes/casim' + tail]
    if first == 'kernels':
        return ['interfaces/%s_interface/kernel' % x for x in ('physics_schemes', 'socrates', 'jules')]
    return [d]


def header_dirs(d):
    """[(absolute directory, include directory)] where the old physics/<d> headers can be, best first (only existing repos)"""
    out = []
    for c in _old_dir_candidates(d):
        r, p = repo_dir(c)
        if r:
            out.append((p, c))
    return out


def find_header(old_dir, name):
    """Absolute path of header <name> (e.g. 'cv_run_mod.hpp') that used to be in physics/<old_dir>, or None."""
    for p, c in header_dirs(old_dir):
        if os.path.isfile(os.path.join(p, name)):
            return os.path.join(p, name)
    return None


def inc(old):
    """'physics/um/modules/cv_run_mod.hpp' (old name) -> the include path in the repository layout."""
    assert old.startswith('physics/'), old
    d, _, b = old[len('physics/'):].rpartition('/')
    if d in ('', 'um', 'comorph') and 'core' in CLONES and os.path.isfile(os.path.join(CLONES['core'], 'support', b)):
        return 'support/' + b
    for p, c in header_dirs(d):
        if os.path.isfile(os.path.join(p, b)):
            return c + '/' + b
    return _old_dir_candidates(d)[0] + '/' + b


def inc_of_path(path):
    """include path of an existing header found with find_header()"""
    for short, name in _REPOS:
        r = CLONES.get(short)
        if r and path.startswith(r + os.sep):
            rel = os.path.relpath(path, r)
            if short in ('jules', 'ukca', 'casim', 'socrates') and rel.split(os.sep)[0] == name:
                return rel.replace(os.sep, '/')
            if short in ('apps', 'core'):
                return rel.replace(os.sep, '/')
    raise ValueError(path)


def repo_rel(path):
    """path of a generated file relative to the repository clone that holds it (for the *_files.txt lists)"""
    path = os.path.abspath(path)
    for short, name in _REPOS:
        r = CLONES.get(short)
        if r and path.startswith(r + os.sep):
            return os.path.relpath(path, r).replace(os.sep, '/')
    return path


def logical_lines(path):
    """Returns [(first_line, last_line, text_lowercased_outside_strings)]"""
    out = []
    cur = None
    start = None
    with open(path, errors='replace') as f:
        lines = f.read().split('\n')
    n = 0
    for raw in lines:
        n += 1
        # strip comment (not in string)
        s = strip_comment(raw)
        if cur is None:
            if not s.strip():
                continue
            if s.strip().startswith('#'):
                continue
            start = n
            cur = ''
        elif not s.strip():
            continue
        t = s.strip()
        if cur and t.startswith('&'):
            t = t[1:].strip()
        if t.endswith('&'):
            cur += t[:-1].rstrip() + ' '
            continue
        cur += t
        out.append((start, n, cur))
        cur = None
    if cur is not None:
        out.append((start, n, cur))
    # split on ';' at top level, lowercase outside strings
    res = []
    for a, b, t in out:
        for part in split_top(t, ';'):
            part = part.strip()
            if part:
                part = lower_nostr(part)
                # polymorphic dummies (class(t)) are declared like type(t); class(*) and select type are not used
                part = re.sub(r'^class\s*\(', 'type(', part)
                # procedure dummies / pointers: only their presence / association is modelled (an int pointer,
                # non-null when a routine is given); calling one is not supported
                part = re.sub(r'^procedure\s*\(\s*[a-z_][a-z0-9_]*\s*\)', 'integer', part)
                res.append((a, b, part))
    return res


def strip_comment(s):
    q = None
    for i, ch in enumerate(s):
        if q:
            if ch == q:
                q = None
        else:
            if ch in '\'"':
                q = ch
            elif ch == '!':
                return s[:i]
    return s


def lower_nostr(s):
    out = []
    q = None
    for ch in s:
        if q:
            out.append(ch)
            if ch == q:
                q = None
        else:
            if ch in '\'"':
                q = ch
                out.append(ch)
            else:
                out.append(ch.lower())
    return ''.join(out)


def split_top(s, sep=','):
    parts = []
    depth = 0
    q = None
    cur = []
    i = 0
    while i < len(s):
        ch = s[i]
        if q:
            cur.append(ch)
            if ch == q:
                q = None
        elif ch in '\'"':
            q = ch
            cur.append(ch)
        elif ch in '([':
            depth += 1
            cur.append(ch)
        elif ch in ')]':
            depth -= 1
            cur.append(ch)
        elif ch == sep and depth == 0:
            parts.append(''.join(cur))
            cur = []
        else:
            cur.append(ch)
        i += 1
    parts.append(''.join(cur))
    return parts


# ---------------------------------------------------------------- expressions
TOK = re.compile(r'''\s*(?:
  (?P<dotop>\.(?:and|or|not|eqv|neqv|eq|ne|lt|le|gt|ge|true|false)\.(?:_\w+)?)
 |(?P<num>(?:\d+\.(?!(?:and|or|not|eqv|neqv|eq|ne|lt|le|gt|ge)\.)\d*(?:[edED][+-]?\d+)?|\.\d+(?:[edED][+-]?\d+)?|\d+[edED][+-]?\d+|\d+)(?:_\w+)?)
 |(?P<name>[a-z_][a-z0-9_]*)
 |(?P<str>'(?:[^']|'')*'|"(?:[^"]|"")*")
 |(?P<op>\*\*|//|==|/=|<=|>=|\(/|/\)|=>|[-+*/()<>,:=%\[\]])
)''', re.X | re.I)


def tokenize(s):
    toks = []
    pos = 0
    s = s.rstrip()
    while pos < len(s):
        m = TOK.match(s, pos)
        if not m or m.end() == pos:
            raise SyntaxError('cannot tokenize %r at %d' % (s, pos))
        pos = m.end()
        k = m.lastgroup
        v = m.group(k)
        if k == 'name':
            v = v.lower()
        toks.append((k, v))
    return toks


def _mentions(e, var):
    if isinstance(e, tuple):
        if len(e) == 2 and e[0] == 'name' and e[1] == var:
            return True
        return any(_mentions(x, var) for x in e[1:])
    if isinstance(e, list):
        return any(_mentions(x, var) for x in e)
    return False


def _expand_implied(items):
    """array constructor items: an implied do (value, i=lo, hi[, step]) whose value does not depend on i and whose
    bounds are integer literals (e.g. (0.0,i=1,54) in a PARAMETER table) becomes the repeated value"""
    out = []
    for it in items:
        if (isinstance(it, tuple) and it[0] == 'implied' and len(it[1]) in (3, 4) and it[1][1][0] == 'kw'
                and not _mentions(it[1][0], it[1][1][1])):
            try:
                assert it[1][1][2][0] == 'num' and it[1][2][0] == 'num'
                lo = int(it[1][1][2][1])
                hi = int(it[1][2][1])
                st = int(it[1][3][1]) if len(it[1]) == 4 else 1
                assert st != 0
            except (ValueError, TypeError, AssertionError, IndexError):
                out.append(it)
                continue
            out.extend([it[1][0]] * len(range(lo, hi + (1 if st > 0 else -1), st)))
        else:
            out.append(it)
    return out


class Parser:
    def __init__(self, text):
        self.t = tokenize(text)
        self.i = 0

    def peek(self):
        return self.t[self.i] if self.i < len(self.t) else (None, None)

    def next(self):
        x = self.peek()
        self.i += 1
        return x

    def accept(self, kind, val=None):
        k, v = self.peek()
        if k == kind and (val is None or v == val):
            self.i += 1
            return True
        return False

    def expect(self, kind, val=None):
        if not self.accept(kind, val):
            raise SyntaxError('expected %s %s got %s in %s' % (kind, val, self.peek(), self.t))

    # precedence: .eqv. .neqv. < .or. < .and. < .not. < relational < // < +- < */ < unary < **
    def parse(self):
        e = self.p_eqv()
        if self.i != len(self.t):
            raise SyntaxError('trailing tokens %s' % (self.t[self.i:],))
        return e

    def p_eqv(self):
        l = self.p_or()
        while True:
            k, v = self.peek()
            if k == 'dotop' and v in ('.eqv.', '.neqv.'):
                self.next()
                r = self.p_or()
                l = ('bin', v, l, r)
            else:
                return l

    def p_or(self):
        l = self.p_and()
        while self.peek() == ('dotop', '.or.'):
            self.next()
            l = ('bin', '.or.', l, self.p_and())
        return l

    def p_and(self):
        l = self.p_not()
        while self.peek() == ('dotop', '.and.'):
            self.next()
            l = ('bin', '.and.', l, self.p_not())
        return l

    def p_not(self):
        if self.peek() == ('dotop', '.not.'):
            self.next()
            return ('un', '.not.', self.p_not())
        return self.p_rel()

    RELS = {'==': '==', '/=': '!=', '<': '<', '<=': '<=', '>': '>', '>=': '>=',
            '.eq.': '==', '.ne.': '!=', '.lt.': '<', '.le.': '<=', '.gt.': '>', '.ge.': '>='}

    def p_rel(self):
        l = self.p_concat()
        k, v = self.peek()
        if v in self.RELS and k in ('op', 'dotop'):
            self.next()
            r = self.p_concat()
            return ('bin', self.RELS[v], l, r)
        return l

    def p_concat(self):
        l = self.p_add()
        while self.peek() == ('op', '//'):
            self.next()
            l = ('bin', '//', l, self.p_add())
        return l

    def p_add(self):
        k, v = self.peek()
        if k == 'op' and v in '+-' and len(v) == 1:
            self.next()
            operand = self.p_mul()
            l = ('un', v, operand) if v == '-' else operand
        else:
            l = self.p_mul()
        while True:
            k, v = self.peek()
            if k == 'op' and v in ('+', '-'):
                self.next()
                l = ('bin', v, l, self.p_mul())
            else:
                return l

    def p_mul(self):
        l = self.p_pow()
        while True:
            k, v = self.peek()
            if k == 'op' and v in ('*', '/'):
                self.next()
                l = ('bin', v, l, self.p_pow())
            else:
                return l

    def p_pow(self):
        l = self.p_prim()
        if self.peek() == ('op', '**'):
            self.next()
            # right associative; exponent may have unary sign
            k, v = self.peek()
            if k == 'op' and v in ('+', '-'):
                self.next()
                r = self.p_pow()
                r = ('un', '-', r) if v == '-' else r
            else:
                r = self.p_pow()
            return ('bin', '**', l, r)
        return l

    def p_prim(self):
        k, v = self.next()
        if k == 'num':
            return ('num', v)
        if k == 'str':
            return ('str', v)
        if k == 'dotop':
            return ('lit', v)
        if k == 'op' and v == '(':
            e = self.p_eqv()
            if self.peek() == ('op', ','):
                rest = []
                while self.accept('op', ','):
                    rest.append(self.p_arg())
                self.expect('op', ')')
                return ('implied', [e] + rest)
            self.expect('op', ')')
            return ('paren', e)
        if k == 'op' and v in ('(/', '['):
            items = []
            close = '/)' if v == '(/' else ']'
            if not self.accept('op', close):
                while True:
                    items.append(self.p_eqv())
                    if self.accept('op', ','):
                        continue
                    self.expect('op', close)
                    break
            return ('ctor', _expand_implied(items))
        if k == 'name':
            node = ('name', v)
            while True:
                if self.peek() == ('op', '('):
                    self.next()
                    args = []
                    if not self.accept('op', ')'):
                        while True:
                            args.append(self.p_arg())
                            if self.accept('op', ','):
                                continue
                            self.expect('op', ')')
                            break
                    node = ('call', node, args)
                elif self.peek() == ('op', '%'):
                    self.next()
                    _, f = self.next()
                    node = ('comp', node, f)
                else:
                    return node
        raise SyntaxError('bad primary %s %s' % (k, v))

    def p_arg(self):
        # keyword argument, or section lo:hi:stride, or expression
        if self.peek()[0] == 'name' and self.i + 1 < len(self.t) and self.t[self.i + 1] == ('op', '=') \
                and not (self.i + 2 < len(self.t) and self.t[self.i + 2] == ('op', '=')):
            _, nm = self.next()
            self.next()
            return ('kw', nm, self.p_eqv())
        lo = None
        if self.peek() != ('op', ':'):
            lo = self.p_eqv()
        if self.accept('op', ':'):
            hi = None
            k, v = self.peek()
            if not (k == 'op' and v in (',', ')', ':')):
                hi = self.p_eqv()
            st = None
            if self.accept('op', ':'):
                st = self.p_eqv()
            return ('range', lo, hi, st)
        return lo


def parse_expr(text):
    return Parser(text).parse()


# ---------------------------------------------------------------- declarations
LOCAL_TYPES = {}
FLOAT_KINDS = ('real32', 'r_single', '4', 'r4', 'real_cvprec', 'real32_kind')


class Sym:
    def __init__(self, name):
        self.name = name
        self.ftype = None      # real integer logical character type
        self.kind = None
        self.dims = None       # list of (lo_ast or None, hi_ast or None, kind) ; kind 'e' explicit,'a' assumed shape ':', '*'
        self.intent = None
        self.optional = False
        self.param = False
        self.init = None
        self.alloc = False
        self.pointer = False
        self.dummy = False
        self.save = False
        self.module = None     # module name if imported
        self.tname = None      # derived type name
        self.charlen = None

    def ctype(self):
        if self.ftype == 'real':
            return 'float' if self.kind in FLOAT_KINDS else 'double'
        if self.ftype == 'integer':
            if self.kind in ('int64', 'i_long', 'integer64', '8', 'i8', 'i_um64'):
                return 'long long'
            return 'int'
        if self.ftype == 'logical':
            return 'lg'
        if self.ftype == 'character':
            return 'std::string'
        return 'UNKNOWN_' + str(self.tname)

    def rank(self):
        return 0 if self.dims is None else len(self.dims)


def parse_dims(text):
    dims = []
    for d in split_top(text, ','):
        d = d.strip()
        if d == ':':
            dims.append((None, None, 'a'))
        elif d == '*':
            dims.append((None, None, '*'))
        elif len(split_top(d, ':')) == 2:
            lo, hi = split_top(d, ':')
            lo = lo.strip(); hi = hi.strip()
            if hi == '':
                dims.append((parse_expr(lo), None, 'a'))
            else:
                dims.append((parse_expr(lo), parse_expr(hi), 'e'))
        else:
            if d.endswith('*'):
                dims.append((None, None, '*'))
            else:
                dims.append((None, parse_expr(d), 'e'))
    return dims


TYPE_RE = re.compile(r'^(real|integer|logical|character|double precision|complex|type)\b\s*(.*)$')


def parse_decl(text):
    """Returns list of Sym or None if not a declaration."""
    m = TYPE_RE.match(text)
    if not m:
        return None
    base, rest = m.group(1), m.group(2)
    if base == 'double precision':
        base = 'real'
    # a function header: "real function f(...)"; not a decl
    if re.match(r'^(\(.*?\))?\s*(recursive\s+)?(pure\s+)?function\b', rest):
        return None
    kind = None
    tname = None
    charlen = None
    rest = rest.strip()
    if rest.startswith('('):
        # find matching paren
        depth = 0
        for i, ch in enumerate(rest):
            if ch == '(':
                depth += 1
            elif ch == ')':
                depth -= 1
                if depth == 0:
                    break
        sel = rest[1:i].strip()
        rest = rest[i + 1:].strip()
        if base == 'type':
            tname = sel
        elif base == 'character':
            charlen = sel
        else:
            sel = re.sub(r'^kind\s*=\s*', '', sel)
            kind = sel
    elif base == 'real' and rest.startswith('*'):
        pass
    attrs = []
    if '::' in rest:
        a, ents = rest.split('::', 1)
        a = a.strip().lstrip(',').strip()
        attrs = [x.strip() for x in split_top(a, ',')] if a else []
    else:
        ents = rest
    syms = []
    shared_dims = None
    sattrs = {'intent': None, 'optional': False, 'param': False, 'alloc': False, 'pointer': False, 'save': False}
    for a in attrs:
        if a.startswith('intent'):
            v = a[a.index('(') + 1:a.rindex(')')].replace(' ', '')
            sattrs['intent'] = v
        elif a.startswith('dimension'):
            shared_dims = parse_dims(a[a.index('(') + 1:a.rindex(')')])
        elif a == 'optional':
            sattrs['optional'] = True
        elif a == 'parameter':
            sattrs['param'] = True
        elif a == 'allocatable':
            sattrs['alloc'] = True
        elif a == 'pointer':
            sattrs['pointer'] = True
        elif a == 'save':
            sattrs['save'] = True
    for e in split_top(ents, ','):
        e = e.strip()
        if not e:
            continue
        init = None
        if '=' in e and not e.startswith('='):
            # careful: '=>' for pointer init
            depth = 0
            for i, ch in enumerate(e):
                if ch in '([':
                    depth += 1
                elif ch in ')]':
                    depth -= 1
                elif ch == '=' and depth == 0:
                    break
            nm = e[:i].strip()
            init = e[i + 1:].strip()
            if init.startswith('>'):
                init = init[1:].strip()
        else:
            nm = e
        dims = None
        mm = re.match(r'^([a-z_][a-z0-9_]*)\s*(\((.*)\))?\s*(\*\s*(\w+))?$', nm)
        if not mm:
            raise SyntaxError('bad entity %r in %r' % (nm, text))
        name = mm.group(1)
        if mm.group(3) is not None:
            dims = parse_dims(mm.group(3))
        elif shared_dims is not None:
            dims = shared_dims
        s = Sym(name)
        s.ftype = base
        s.kind = kind
        s.tname = tname
        s.charlen = charlen
        s.dims = dims
        s.intent = sattrs['intent']
        s.optional = sattrs['optional']
        s.param = sattrs['param']
        s.alloc = sattrs['alloc'] or sattrs['pointer']
        s.pointer = sattrs['pointer']
        s.save = sattrs['save']
        s.init = init
        syms.append(s)
    return syms


# ---------------------------------------------------------------- statement tree
class Stmt:
    def __init__(self, kind, line, end=None, **kw):
        self.kind = kind
        self.line = line
        self.end = end if end is not None else line
        self.__dict__.update(kw)


class Routine:
    def __init__(self):
        self.name = None
        self.kind = 'subroutine'
        self.args = []
        self.result = None
        self.rtype = None     # Sym for function result
        self.decls = []       # Sym list in order
        self.uses = []        # (module, [names] or None, {rename})
        self.body = []
        self.file = None
        self.first = 0
        self.last = 0
        self.module = None
        self.sym = {}
        self.internal = []
        self.host = None


IF_RE = re.compile(r'^if\s*\(')


def match_paren(s, i):
    depth = 0
    q = None
    for j in range(i, len(s)):
        ch = s[j]
        if q:
            if ch == q:
                q = None
            continue
        if ch in '\'"':
            q = ch
        elif ch == '(':
            depth += 1
        elif ch == ')':
            depth -= 1
            if depth == 0:
                return j
    raise SyntaxError('unmatched paren in ' + s)


def parse_statement_simple(text, a, b):
    """Parses a non-block statement."""
    t = text.strip()
    # labels (kept for GO TO targets)
    m = re.match(r'^(\d+)\s+(.*)$', t)
    nlabel = None
    if m:
        nlabel, t = m.group(1), m.group(2)
    st = _parse_statement_simple(t, a, b)
    if nlabel is not None:
        st.nlabel = nlabel
    return st


def _parse_statement_simple(t, a, b):
    if re.match(r'^where\s*\(', t):
        # one-line where, e.g. the body of a logical if
        j = match_paren(t, t.index('('))
        rest = t[j + 1:].strip()
        if rest:
            return Stmt('where1', a, b, cond=parse_expr(t[t.index('(') + 1:j]), stmt=parse_statement_simple(rest, a, b))
    if t.startswith('call '):
        mm = re.match(r'^call\s+([a-z_][a-z0-9_]*(?:%[a-z_0-9]+)*)\s*(\((.*)\))?\s*$', t)
        if not mm:
            raise SyntaxError('bad call: ' + t)
        args = []
        if mm.group(3) is not None and mm.group(3).strip():
            P = Parser(mm.group(3))
            while True:
                args.append(P.p_arg())
                if P.accept('op', ','):
                    continue
                break
            if P.i != len(P.t):
                raise SyntaxError('call args: ' + t)
        return Stmt('call', a, b, name=mm.group(1), args=args, text=t)
    w = t.split()[0] if t.split() else ''
    if re.match(r'^(return|exit|cycle|continue|stop|go\s*to|write|print|read|open|close|nullify|format|flush|rewind|inquire|backspace)\b', t):
        mm = re.match(r'^(return|exit|cycle|continue|stop|goto|go\s*to|write|print|read|open|close|nullify|format|flush|rewind|inquire|backspace)\b\s*(.*)$', t)
        k = mm.group(1).replace(' ', '')
        return Stmt(k, a, b, arg=mm.group(2).strip(), text=t)
    if re.match(r'^(allocate|deallocate)\s*\(', t):
        k = 'allocate' if t.startswith('allocate') else 'deallocate'
        inner = t[t.index('(') + 1:t.rindex(')')]
        items = split_top(inner, ',')
        return Stmt(k, a, b, items=[x.strip() for x in items], text=t)
    # assignment
    depth = 0
    q = None
    eq = None
    for i, ch in enumerate(t):
        if q:
            if ch == q:
                q = None
            continue
        if ch in '\'"':
            q = ch
        elif ch in '([':
            depth += 1
        elif ch in ')]':
            depth -= 1
        elif ch == '=' and depth == 0:
            if t[i + 1:i + 2] == '=' or t[i - 1:i] in ('=', '/', '<', '>'):
                continue
            eq = i
            break
    if eq is None:
        raise SyntaxError('unrecognised statement: ' + t)
    lhs = t[:eq].strip()
    rhs = t[eq + 1:].strip()
    ptr = False
    if rhs.startswith('>'):
        ptr = True
        rhs = rhs[1:].strip()
    return Stmt('assign', a, b, lhs=parse_expr(lhs), rhs=parse_expr(rhs), ptr=ptr, text=t)


def parse_body(lls, pos, stop):
    """lls: list of (a,b,text); parse statements from pos until a terminator in stop.
    returns (stmts, pos, terminator_text)"""
    out = []
    while pos < len(lls):
        a, b, t = lls[pos]
        tt = t.strip()
        ml = re.match(r'^(\d+)\s+((?:if|do|select)\b.*)$', tt)
        if ml:
            tt = ml.group(2)
        # named construct
        label = None
        m = re.match(r'^([a-z_][a-z0-9_]*)\s*:\s*(do|if|select)\b(.*)$', tt)
        if m and not tt.startswith('case'):
            label = m.group(1)
            tt = (m.group(2) + m.group(3)).strip()
        for s in stop:
            if re.match(s, tt):
                return out, pos, tt
        if re.match(r'^if\s*\(', tt):
            j = match_paren(tt, tt.index('('))
            cond = tt[tt.index('(') + 1:j]
            rest = tt[j + 1:].strip()
            if rest == 'then':
                node = Stmt('if', a, b, branches=[], label=label)
                cur_cond = parse_expr(cond)
                pos += 1
                while True:
                    body, pos, term = parse_body(lls, pos, [r'^else\s*if\b', r'^elseif\b', r'^else\b', r'^end\s*if\b', r'^endif\b'])
                    node.branches.append((cur_cond, body, lls[pos - 1][0] if False else None))
                    ta, tb, _ = lls[pos]
                    node.branches[-1] = (cur_cond, body, ta)
                    if re.match(r'^else\s*if|^elseif', term):
                        mm = re.match(r'^else\s*if\s*\(', term) or re.match(r'^elseif\s*\(', term)
                        j2 = match_paren(term, term.index('('))
                        cur_cond = parse_expr(term[term.index('(') + 1:j2])
                        pos += 1
                        continue
                    elif re.match(r'^else\b', term):
                        cur_cond = None
                        pos += 1
                        continue
                    else:
                        node.end = lls[pos][1]
                        pos += 1
                        break
                out.append(node)
                continue
            else:
                inner = parse_statement_simple(rest, a, b)
                out.append(Stmt('if1', a, b, cond=parse_expr(cond), stmt=inner))
                pos += 1
                continue
        m = re.match(r'^do\b\s*(.*)$', tt)
        if m and not re.match(r'^do[a-z_0-9]+\s*=', tt):
            rest = m.group(1).strip()
            node = Stmt('do', a, b, label=label)
            if rest == '':
                node.var = None
                node.mode = 'inf'
            elif rest.startswith('while'):
                j = match_paren(rest, rest.index('('))
                node.mode = 'while'
                node.cond = parse_expr(rest[rest.index('(') + 1:j])
            else:
                mm = re.match(r'^([a-z_][a-z0-9_]*)\s*=\s*(.*)$', rest)
                if not mm:
                    raise SyntaxError('bad do: ' + tt)
                node.mode = 'for'
                node.var = mm.group(1)
                parts = split_top(mm.group(2), ',')
                node.lo = parse_expr(parts[0])
                node.hi = parse_expr(parts[1])
                node.step = parse_expr(parts[2]) if len(parts) > 2 else None
            pos += 1
            body, pos, term = parse_body(lls, pos, [r'^end\s*do\b', r'^enddo\b'])
            node.body = body
            node.end = lls[pos][1]
            pos += 1
            out.append(node)
            continue
        m = re.match(r'^select\s*case\s*\((.*)\)$', tt)
        if m:
            node = Stmt('select', a, b, expr=parse_expr(m.group(1)), cases=[], label=label)
            pos += 1
            while True:
                if re.match(r'^end\s*select', lls[pos][2].strip()):
                    node.end = lls[pos][1]
                    pos += 1
                    break
                ct = lls[pos][2].strip()
                ca = lls[pos][0]
                mm = re.match(r'^case\s*\((.*)\)$', ct)
                if mm:
                    sel = []
                    for item in split_top(mm.group(1), ','):
                        item = item.strip()
                        parts = split_top(item, ':')
                        if len(parts) == 2:
                            sel.append(('range', parse_expr(parts[0]) if parts[0].strip() else None,
                                        parse_expr(parts[1]) if parts[1].strip() else None))
                        else:
                            sel.append(('val', parse_expr(item)))
                elif re.match(r'^case\s+default', ct):
                    sel = None
                else:
                    raise SyntaxError('bad case ' + ct)
                pos += 1
                body, pos, term = parse_body(lls, pos, [r'^case\b', r'^end\s*select'])
                node.cases.append((sel, body, ca))
            out.append(node)
            continue
        m = re.match(r'^where\s*\(', tt)
        if m:
            j = match_paren(tt, tt.index('('))
            rest = tt[j + 1:].strip()
            if rest:
                out.append(Stmt('where1', a, b, cond=parse_expr(tt[tt.index('(') + 1:j]), stmt=parse_statement_simple(rest, a, b)))
                pos += 1
                continue
            node = Stmt('where', a, b, cond=parse_expr(tt[tt.index('(') + 1:j]), branches=[])
            pos += 1
            cur = node.cond
            while True:
                body, pos, term = parse_body(lls, pos, [r'^else\s*where\b', r'^elsewhere\b', r'^end\s*where\b', r'^endwhere\b'])
                node.branches.append((cur, body, lls[pos][0]))
                if re.match(r'^else\s*where|^elsewhere', term):
                    rest2 = re.sub(r'^else\s*where\s*', '', term)
                    cur = parse_expr(rest2[1:rest2.rindex(')')]) if rest2.startswith('(') else None
                    pos += 1
                    continue
                node.end = lls[pos][1]
                pos += 1
                break
            out.append(node)
            continue
        if re.match(r'^(associate|interface|block)\b', tt):
            raise SyntaxError('unsupported construct: ' + tt)
        out.append(parse_statement_simple(tt, a, b))
        pos += 1
    return out, pos, None


ROUTINE_RE = re.compile(r'^(?:(?:pure|elemental|recursive|impure)\s+)*(?:(real|integer|logical|character|double precision|type)\s*(\(.*?\))?\s*)?(?:(?:pure|elemental|recursive)\s+)*(subroutine|function)\s+([a-z_][a-z0-9_]*)\s*(\((.*?)\))?\s*(result\s*\(\s*([a-z0-9_]+)\s*\))?\s*$')



def apply_parameter_stmt(t, decls):
    """parameter(a=1, b=2): marks already-declared symbols as named constants"""
    inner = t[t.index('(') + 1:t.rindex(')')]
    for item in split_top(inner, ','):
        nm, val = item.split('=', 1)
        nm = nm.strip()
        for s in decls:
            if s.name == nm:
                s.param = True
                s.init = val.strip()
                break
        else:
            raise SyntaxError('parameter for undeclared ' + nm)


def _split_top(s, seps=','):
    """splits s at the separators that are outside parentheses and quotes"""
    out, cur, depth, q = [], '', 0, None
    for ch in s:
        if q:
            cur += ch
            if ch == q:
                q = None
            continue
        if ch in '\'"':
            q = ch
        elif ch == '(':
            depth += 1
        elif ch == ')':
            depth -= 1
        elif ch in seps and depth == 0:
            out.append(cur.strip())
            cur = ''
            continue
        cur += ch
    out.append(cur.strip())
    return out


def _data_target(t):
    """one DATA target: ('el', name, [subscripts] or None) or ('do', [targets], var, lo, hi, step)"""
    t = t.strip()
    if t.startswith('(') and t.endswith(')'):
        items = _split_top(t[1:-1])
        k = next(i for i, x in enumerate(items) if re.match(r'^[a-z_][a-z0-9_]*\s*=', x))
        var, lo = [x.strip() for x in items[k].split('=', 1)]
        hi = items[k + 1]
        step = items[k + 2] if len(items) > k + 2 else '1'
        return ('do', [_data_target(x) for x in items[:k]], var, lo, hi, step)
    m = re.match(r'^([a-z_][a-z0-9_]*)\s*(?:\((.*)\))?$', t, re.S)
    if not m:
        raise SyntaxError('data target ' + t)
    return ('el', m.group(1), _split_top(m.group(2)) if m.group(2) is not None else None)


def _data_names(tg, out):
    if tg[0] == 'el':
        out.append(tg[1])
    else:
        for x in tg[1]:
            _data_names(x, out)
    return out


def parse_data_groups(body):
    """DATA body -> [(targets, values)]: values expanded for literal repeat counts (r*v)"""
    parts, cur, depth, q = [], '', 0, None
    for ch in body:
        if q:
            cur += ch
            if ch == q:
                q = None
            continue
        if ch in '\'"':
            q = ch
        elif ch == '(':
            depth += 1
        elif ch == ')':
            depth -= 1
        elif ch == '/' and depth == 0:
            parts.append(cur)
            cur = ''
            continue
        cur += ch
    parts.append(cur)
    groups = []
    for i in range(0, len(parts) - 1, 2):
        tl = parts[i].strip().lstrip(',').strip()
        vals = []
        for v in _split_top(parts[i + 1]):
            if not v:
                continue
            mr = re.match(r'^(\d+)\s*\*\s*(.+)$', v)
            if mr:
                vals += [mr.group(2).strip()] * int(mr.group(1))
            elif re.match(r'^[a-z_][a-z0-9_]*\s*\*', v):
                raise SyntaxError('data repeat by a named constant: ' + v)
            else:
                vals.append(v)
        groups.append(([_data_target(x) for x in _split_top(tl)], vals))
    return groups


def apply_data_stmt(t, decls, r=None):
    """data x /v1, v2, .../ : attaches an initial value list to the declared symbol"""
    body = t[4:].strip()
    # non-character targets (any form: elements, sections, whole arrays, implied do): kept as groups on the
    # routine, filled once at first entry (f2c.py)
    try:
        groups = parse_data_groups(body)
    except (SyntaxError, StopIteration):
        groups = None
    if groups is None:
        names = re.findall(r'^\(?\s*([a-z_][a-z0-9_]*)', body)
        if any(sd.name in names and sd.ftype != 'character' for sd in decls):
            raise SyntaxError('unsupported data statement ' + t)
        groups = []
    names = []
    for tg, _ in groups:
        for x in tg:
            _data_names(x, names)
    syms = {}
    for nm in names:
        for sd in decls:
            if sd.name == nm:
                syms[nm] = sd
                break
        else:
            raise SyntaxError('data for undeclared ' + nm)
    if any(sd.ftype != 'character' for sd in syms.values()):
        if r is None or any(sd.ftype == 'character' for sd in syms.values()):
            raise SyntaxError('unsupported data statement ' + t)
        for sd in syms.values():
            sd.data_grp = True
            sd.save = True
        if not hasattr(r, 'data_groups'):
            r.data_groups = []
        r.data_groups += groups
        return
    # data x(i, :) /v1, v2/ : values for a section of an array (one ':' at most), kept as (subscripts, values)
    ms = re.match(r"^([a-z_][a-z0-9_]*)\s*\(([^()]*)\)\s*/(.*)/\s*$", body)
    if ms:
        nm, sub, vals = ms.group(1), ms.group(2), ms.group(3)
        items, cur, q = [], '', None
        for ch in vals:
            if q:
                cur += ch
                if ch == q:
                    q = None
                continue
            if ch in '\'"':
                q = ch
                cur += ch
            elif ch == ',':
                items.append(cur.strip())
                cur = ''
            else:
                cur += ch
        if cur.strip():
            items.append(cur.strip())
        for sd in decls:
            if sd.name == nm:
                if not hasattr(sd, 'data_secs'):
                    sd.data_secs = []
                sd.data_secs.append(([x.strip() for x in sub.split(',')], items))
                sd.save = True
                return
        raise SyntaxError('data for undeclared ' + nm)
    for m in re.finditer(r'([a-z_][a-z0-9_]*)\s*/([^/]*)/', body):
        nm, vals = m.group(1), m.group(2)
        for s in decls:
            if s.name == nm:
                if s.ftype != 'character':
                    raise SyntaxError('unsupported data statement ' + t)
                s.data = [v.strip() for v in vals.split(',') if v.strip()]
                s.save = True
                break
        else:
            raise SyntaxError('data for undeclared ' + nm)


def _parse_routine(lls, pos, cur_mod, path, want_bodies, rm, a):
    r = Routine()
    r.file = path
    r.first = a
    r.module = cur_mod
    r.kind = rm.group(3)
    r.name = rm.group(4)
    r.args = [x.strip() for x in rm.group(6).split(',')] if rm.group(6) and rm.group(6).strip() else []
    r.result = rm.group(8)
    rtype = rm.group(1)
    if rtype:
        s = Sym(r.result or r.name)
        s.ftype = 'real' if rtype == 'double precision' else rtype
        sel = rm.group(2)
        if sel:
            sel = sel.strip()[1:-1]
            sel = re.sub(r'^kind\s*=\s*', '', sel)
            if rtype == 'type':
                s.tname = sel
            elif rtype == 'character':
                s.charlen = sel
            else:
                s.kind = sel
        r.rtype = s
    pos += 1
    # spec part
    while pos < len(lls):
        a2, b2, t2 = lls[pos]
        t2s = t2.strip()
        um = re.match(r'^use\s+([a-z_][a-z0-9_]*)\s*(,\s*only\s*:\s*(.*))?$', t2s)
        if um:
            names = None
            if um.group(3) is not None:
                names = []
                for n in split_top(um.group(3), ','):
                    n = n.strip()
                    if n:
                        if '=>' in n:
                            l, rr = n.split('=>')
                            names.append((l.strip(), rr.strip()))
                        else:
                            names.append((n, n))
            r.uses.append((um.group(1), names))
            pos += 1
            continue
        if re.match(r'^(implicit|save|private|public)\b', t2s) or re.match(r'^(external|intrinsic)\b', t2s):
            pos += 1
            continue
        if re.match(r'^(interface)\b', t2s):
            # skip interface block
            while not re.match(r'^end\s*interface', lls[pos][2].strip()):
                pos += 1
            pos += 1
            continue
        if re.match(r'^type\s*[,:a-z]', t2s) and not re.match(r'^type\s*\(', t2s):
            # derived type definition local to the routine: record its components
            tm = re.match(r'^type\s*(?:,[^:]*)?(?:::)?\s*([a-z_][a-z0-9_]*)\s*$', t2s)
            comps = []
            pos += 1
            while not re.match(r'^end\s*type', lls[pos][2].strip()):
                ct = lls[pos][2].strip()
                if TYPE_RE.match(ct):
                    comps += parse_decl(ct)
                pos += 1
            if tm:
                LOCAL_TYPES[tm.group(1)] = (comps, None, path)
            pos += 1
            continue
        d = None
        if TYPE_RE.match(t2s):
            d = parse_decl(t2s)
        if d is not None:
            for s in d:
                s.dummy = s.name in r.args
                r.decls.append(s)
            pos += 1
            continue
        if re.match(r'^parameter\s*\(', t2s):
            apply_parameter_stmt(t2s, r.decls)
            pos += 1
            continue
        if re.match(r'^data\b', t2s):
            apply_data_stmt(t2s, r.decls, r)
            pos += 1
            continue
        if re.match(r'^(dimension)\b', t2s):
            raise SyntaxError('unsupported spec stmt ' + t2s)
        break
    # A function may declare its result type in the body (`real :: f`) instead of a
    # type prefix on the header; use that declaration as the result type.
    if r.kind == 'function' and r.rtype is None:
        for s in r.decls:
            if s.name == r.name:
                r.rtype = s
                break
    # body
    endre = r'^end\s*(subroutine|function)\b'
    if not want_bodies:
        depth = 0
        while True:
            tl = lls[pos][2].strip()
            if re.match(endre, tl):
                if depth == 0:
                    break
                depth -= 1
            elif ROUTINE_RE.match(tl):
                depth += 1
            pos += 1
        r.last = lls[pos][1]
        pos += 1
        return r, pos
    body, pos, term = parse_body(lls, pos, [endre, r'^contains$'])
    r.body = body
    if term == 'contains':
        pos += 1
        while not re.match(endre, lls[pos][2].strip()):
            rm2 = ROUTINE_RE.match(lls[pos][2].strip())
            if not rm2:
                raise SyntaxError('bad internal procedure line: ' + lls[pos][2])
            r2, pos = _parse_routine(lls, pos, cur_mod, path, want_bodies, rm2, lls[pos][0])
            r2.host = r
            r.internal.append(r2)
    r.last = lls[pos][1]
    pos += 1
    return r, pos


def parse_file(path, want_bodies=True):
    """Returns (modules{name:modinfo}, routines[list]) where each Routine has decls/body."""
    lls = logical_lines(path)
    routines = []
    mods = {}
    pos = 0
    cur_mod = None
    modinfo = None
    stack = []
    in_spec = True
    while pos < len(lls):
        a, b, t = lls[pos]
        tt = t.strip()
        m = re.match(r'^module\s+([a-z_][a-z0-9_]*)$', tt)
        if m and not tt.startswith('module procedure'):
            cur_mod = m.group(1)
            modinfo = {'name': cur_mod, 'decls': [], 'uses': [], 'file': path}
            mods[cur_mod] = modinfo
            pos += 1
            in_spec = True
            continue
        if re.match(r'^end\s*module', tt):
            cur_mod = None
            pos += 1
            continue
        if tt == 'contains' and cur_mod:
            in_spec = False
            pos += 1
            continue
        rm = ROUTINE_RE.match(tt)
        if rm:
            r, pos = _parse_routine(lls, pos, cur_mod, path, want_bodies, rm, a)
            routines.append(r)
            continue
        # module specification part
        if cur_mod and in_spec:
            um = re.match(r'^use\s+([a-z_][a-z0-9_]*)\s*(,\s*only\s*:\s*(.*))?$', tt)
            if um:
                names = None
                if um.group(3) is not None:
                    names = []
                    for n in split_top(um.group(3), ','):
                        n = n.strip()
                        if n:
                            if '=>' in n:
                                l, rr = n.split('=>')
                                names.append((l.strip(), rr.strip()))
                            else:
                                names.append((n, n))
                modinfo['uses'].append((um.group(1), names))
            elif TYPE_RE.match(tt) and not re.match(r'^type\s*[,:a-z]', tt) or re.match(r'^type\s*\(', tt):
                try:
                    d = parse_decl(tt)
                except SyntaxError:
                    d = None
                if d:
                    for s in d:
                        s.module = cur_mod
                        s.line = a
                        modinfo['decls'].append(s)
            elif re.match(r'^type\s*[,:a-z]', tt) and not re.match(r'^type\s*\(', tt):
                tm = re.match(r'^type\s*(?:,[^:]*)?(?:::)?\s*([a-z_][a-z0-9_]*)\s*$', tt)
                comps = []
                pos += 1
                while not re.match(r'^end\s*type', lls[pos][2].strip()):
                    ct = lls[pos][2].strip()
                    if TYPE_RE.match(ct):
                        comps += parse_decl(ct)
                    pos += 1
                if tm:
                    modinfo.setdefault('types', {})[tm.group(1)] = comps
            elif re.match(r'^interface\b', tt):
                while not re.match(r'^end\s*interface', lls[pos][2].strip()):
                    pos += 1
        pos += 1
    return mods, routines


# ---------------------------------------------------------------- index
IDX = os.path.join(os.environ.get('F2C_CACHE') or tempfile.gettempdir(), 'f2c_index_%s_%s.pkl' % (os.path.basename(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), hashlib.md5(os.path.realpath(WORK).encode()).hexdigest()[:8]))  # one cache per f2c copy


def build_index():
    idx = {'routine': {}, 'module': {}}
    for root, _, files in os.walk(WORK):
        for fn in files:
            if not fn.endswith('.f90'):
                continue
            p = os.path.join(root, fn)
            with open(p, errors='replace') as f:
                txt = f.read()
            low = txt.lower()
            for m in re.finditer(r'^\s*(?:(?:pure|elemental|recursive)\s+)*(?:(?:real|integer|logical|character|double precision)\s*(?:\([^)]*\))?\s*)?(?:(?:pure|elemental|recursive)\s+)*(subroutine|function)\s+([a-z_][a-z0-9_]*)', low, re.M):
                idx['routine'].setdefault(m.group(2), []).append(p)
            for m in re.finditer(r'^\s*module\s+([a-z_][a-z0-9_]*)\s*$', low, re.M):
                if m.group(1) != 'procedure':
                    idx['module'].setdefault(m.group(1), []).append(p)
    with open(IDX, 'wb') as f:
        pickle.dump(idx, f)
    return idx


def get_index():
    if os.path.exists(IDX):
        with open(IDX, 'rb') as f:
            return pickle.load(f)
    return build_index()
