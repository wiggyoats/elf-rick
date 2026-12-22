#!/usr/bin/env python3
"""Compares the radiation device kernels with the host routines they replace, symbolically: nothing is compiled or run.

The host's solve_band_k_eqv_scl (and all it calls: mcica_sample or mix_column, the solvers, augment_radiance, ...) and the kernels of
socrates/socrates/rad_device_kernels.hpp are read from their sources by a small interpreter of the C++ they use. Every
input is a symbol, so every output is an expression of the inputs; the two sides agree when the expressions are the
same. Integers (loops, layer indices, lists) have their values, so an index that is off by one changes the expression.

What counts as the same is what gives the same bits: a + b = b + a, a * b = b * a, a - b = a + (-b), and signs taken out of
products and quotients. Nothing is reassociated or distributed. One simplification needs finite numbers: 0 * x is a zero (whose sign is
forgotten), and 1 + zero = 1; the host multiplies by such factors for the k-terms without scattering. A test on real numbers
goes either way by a rule that depends only on its expression, varied over several runs.

What this does not show: the staging of the arrays in rad_device.cpp (the arrays are laid out here by hand), the interpreter's own
reading of C++, compilers, exp, and CUDA. tests/test_rad_device.cpp covers those.

usage: check_rad_kernels.py [-v]      exit status 0 when every case agrees
"""
import math
import os
import re
import sys
import zlib

APPS = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SOC = os.path.join(os.environ.get("LFRIC_SOCRATES_DIR", os.path.join(APPS, "..", "socrates")), "socrates")


def die(msg):
    sys.exit("check_rad_kernels: " + msg)


# ---------------------------------------------------------------------------------------------------------------------
# Expressions: interned, so that equal ones are the same object

class E:
    __slots__ = ("op", "args", "key")


POOL = {}


def node(op, *args):
    k = (op,) + tuple(id(a) if isinstance(a, E) else a for a in args)
    e = POOL.get(k)
    if e is None:
        e = E()
        e.op, e.args = op, args
        # a name that does not depend on the order of creation
        e.key = zlib.crc32(repr((op,) + tuple(a.key if isinstance(a, E) else a for a in args)).encode())
        POOL[k] = e
    return e


def const(x):
    return node("const", float(x).hex())


def is_const(e):
    return e.op == "const"


def val(e):
    return float.fromhex(e.args[0])


ZERO = node("zero")  # +0 or -0


def sym(name):
    return node("sym", name)


def D(x):
    """x as a real expression."""
    if isinstance(x, E):
        return x
    if isinstance(x, (bool, int, float)):
        return const(x)
    raise TypeError("not a number: %r" % (x,))


def neg(a):
    if a.op == "neg":
        return a.args[0]
    if a is ZERO:
        return a
    if is_const(a):
        return const(-val(a))
    return node("neg", a)


def pair(op, a, b):
    if (b.key, b.op) < (a.key, a.op):
        a, b = b, a
    return node(op, a, b)


def add(a, b):
    if is_const(a) and is_const(b):
        return const(val(a) + val(b))
    for x, y in ((a, b), (b, a)):
        if y is ZERO and is_const(x) and val(x) != 0.0:
            return x
    if a is ZERO and b is ZERO:
        return ZERO
    return pair("add", a, b)


def signs(a, b):
    s = False
    if a.op == "neg":
        a, s = a.args[0], not s
    if b.op == "neg":
        b, s = b.args[0], not s
    return a, b, s


def mul(a, b):
    if is_const(a) and is_const(b):
        return const(val(a) * val(b))
    for x in (a, b):
        if x is ZERO or (is_const(x) and val(x) == 0.0):
            return ZERO
    for x, y in ((a, b), (b, a)):
        if is_const(x) and val(x) == 1.0:
            return y
    a, b, s = signs(a, b)
    e = pair("mul", a, b)
    return neg(e) if s else e


def div(a, b):
    if is_const(a) and is_const(b) and val(b) != 0.0:
        return const(val(a) / val(b))
    if a is ZERO:
        return ZERO
    if is_const(b) and val(b) == 1.0:
        return a
    a, b, s = signs(a, b)
    e = node("div", a, b)
    return neg(e) if s else e


def func(name, a):
    a = D(a)
    if is_const(a):
        return const({"exp": math.exp, "sqrt": math.sqrt, "log": math.log, "abs": abs}[name](val(a)))
    if a is ZERO and name == "exp":
        return const(1.0)
    if name == "abs" and a.op == "neg":
        a = a.args[0]
    return node(name, a)


def minmax(name, a, b):
    a, b = D(a), D(b)
    if is_const(a) and is_const(b):
        return const((min if name == "fmin2" else max)(val(a), val(b)))
    return node(name, a, b)


SEED = 0
RUNS = 3


def greater(a, b):
    a, b = D(a), D(b)
    if is_const(a) and is_const(b):
        return val(a) > val(b)
    if a is ZERO and is_const(b):
        return 0.0 > val(b)
    return bool(zlib.crc32(b"%d %d %d" % (a.key, b.key, SEED)) & 4)


def show(e, depth=4):
    if not isinstance(e, E):
        return repr(e)
    if e.op == "const":
        return repr(val(e))
    if e.op in ("sym", "uninit"):
        return str(e.args[0])
    if depth == 0:
        return "..."
    return e.op + "(" + ", ".join(show(a, depth - 1) for a in e.args) + ")"


# ---------------------------------------------------------------------------------------------------------------------
# Memory

class Obj:
    """A derived type or functor. A flag that was not set reads as false."""

    def __init__(self, **kw):
        self.__dict__.update(kw)


class Ptr:
    def __init__(self, mem, off=0):
        self.mem, self.off = mem, off


COUNT = [0]


def fresh(n, what="uninit"):
    COUNT[0] += 1
    return [node("uninit", "%s%d[%d]" % (what, COUNT[0], i)) for i in range(n)]


class Arr:
    """Fa / Fal: bounds lo, extents ext, strides st."""

    def __init__(self, mem=None, off=0, lo=(), ext=(), st=()):
        self.mem, self.off, self.lo, self.ext, self.st = mem, off, list(lo), list(ext), list(st)
        self.integer = False

    def bounds(self, b):
        self.lo = b[0::2]
        self.ext = [max(0, h - l + 1) for l, h in zip(b[0::2], b[1::2])]
        self.st, s = [], 1
        for e in self.ext:
            self.st.append(s)
            s *= e
        return s

    def at(self, idx, base=None):
        o = self.off
        lo = self.lo if base is None else [1] * len(idx)
        if len(idx) != len(self.ext):
            die("rank mismatch")
        for i, l, e, s in zip(idx, lo, self.ext, self.st):
            if not (l <= i < l + e):
                raise IndexError("subscript %s outside %s" % (idx, list(zip(self.lo, self.ext))))
            o += (i - l) * s
        return o


class KArr:
    """Arr<T> of the kernels: (column, i, k) from 0. The extents are checked."""

    def __init__(self, nc, n2, n3, name=None):
        self.nc, self.n2, self.n3 = nc, n2, n3
        self.mem = fresh(nc * n2 * n3, name or "work")

    def at(self, idx):
        c, i, k = (list(idx) + [0, 0])[:3]
        if not (0 <= c < self.nc and 0 <= i < self.n2 and 0 <= k < self.n3):
            raise IndexError("kernel subscript %s outside %s" % ((c, i, k), (self.nc, self.n2, self.n3)))
        return c + self.nc * (i + self.n2 * k)


# ---------------------------------------------------------------------------------------------------------------------
# Reading C++

TOKEN = re.compile(r'\s*(?:(0x[0-9a-fA-F.]+p[-+]?\d+|\d+\.?\d*(?:[eE][-+]?\d+)?|\.\d+(?:[eE][-+]?\d+)?)|((?:\w+::)*[A-Za-z_]\w*)|("(?:[^"\\]|\\.)*"|\'[^\']*\')|'
                   r'(\+\+|--|\+=|-=|\*=|/=|==|!=|<=|>=|&&|\|\||->|[-+*/%<>=!&|?:;,.(){}\[\]]))')


def simplify(t):
    t = re.sub(r"/\*.*?\*/", " ", t, flags=re.S)
    t = re.sub(r"//[^\n]*", "", t)
    t = re.sub(r"\[\[\w+\]\]", "", t)
    t = re.sub(r"static_cast<(\w+)>", r"cast_\1", t)
    t = re.sub(r"std::(max|min)<int>", r"\1_int", t)
    t = re.sub(r"std::numeric_limits<double>::(\w+)\(\)", r"lim_\1", t)
    t = re.sub(r"uninit_value<\w+>\(\)", "uninit", t)
    t = re.sub(r"\.sec<\d>", ".sec", t)
    t = re.sub(r"\bFal<(?:int|lg)[^<>]*>", "FalI_", t)
    t = re.sub(r"\bFal<[^<>]*>", "Fal_", t)
    t = re.sub(r"\bFa<[^<>]*>", "Fa_", t)
    t = re.sub(r"\bArr<[^<>]*>", "D", t)
    t = re.sub(r"\bstd::vector<[^<>]*>", "Vec_", t)
    return re.sub(r"^#.*$", "", t, flags=re.M)


def tokenize(t):
    out, p = [], 0
    t = t.rstrip()
    while p < len(t):
        m = TOKEN.match(t, p)
        if not m:
            die("cannot read: " + t[p:p + 60])
        k = m.lastindex
        out.append(("nisp"[k - 1], m.group(k)))
        p = m.end()
    return out


TYPES = {"int", "double", "bool", "lg", "auto", "long", "Fa_", "Fal_", "FalI_", "Vec_", "std::string", "std::size_t", "Coef", "D", "Band", "Sums", "Gas"}


class Parser:
    def __init__(self, text):
        self.t, self.p = tokenize(simplify(text)) + [("e", "")], 0

    def peek(self, k=0):
        return self.t[self.p + k][1] if self.t[self.p + k][0] != "s" else None

    def next(self):
        self.p += 1
        return self.t[self.p - 1]

    def accept(self, s):
        if self.peek() == s:
            self.p += 1
            return True
        return False

    def expect(self, s):
        if not self.accept(s):
            die("expected %r at %s" % (s, " ".join(x[1] for x in self.t[max(0, self.p - 8):self.p + 8])))

    # statements
    def block(self):
        self.expect("{")
        out = []
        while not self.accept("}"):
            out.append(self.stmt())
        return ("block", out)

    def stmt(self):
        s = self.peek()
        if s == "{":
            return self.block()
        if s == ";":
            self.next()
            return ("block", [])
        if s == "if":
            self.next()
            self.expect("(")
            c = self.expr()
            self.expect(")")
            a = self.stmt()
            b = self.stmt() if self.accept("else") else None
            return ("if", c, a, b)
        if s == "while":
            self.next()
            self.expect("(")
            c = self.expr()
            self.expect(")")
            return ("for", None, c, None, self.stmt())
        if s == "for":
            self.next()
            self.expect("(")
            init = self.simple()
            self.expect(";")
            c = self.expr()
            self.expect(";")
            inc = self.expr()
            self.expect(")")
            return ("for", init, c, inc, self.stmt())
        if s == "switch":
            self.next()
            self.expect("(")
            e = self.expr()
            self.expect(")")
            self.expect("{")
            cases = []
            while not self.accept("}"):
                if self.accept("default"):
                    c = None
                else:
                    self.expect("case")
                    c = self.ternary()
                self.expect(":")
                body = []
                while self.peek() not in ("case", "default", "}"):
                    body.append(self.stmt())
                cases.append((c, body))
            return ("switch", e, cases)
        if s in ("break", "continue"):
            self.next()
            self.expect(";")
            return (s,)
        if s == "return":
            self.next()
            e = None if self.peek() == ";" else self.expr()
            self.expect(";")
            return ("return", e)
        if s in ("throw", "using"):
            while self.next()[1] != ";":
                pass
            return (s,)
        e = self.simple()
        self.expect(";")
        return e

    def simple(self):
        """A declaration or an expression."""
        p = self.p
        while self.peek() in ("const", "constexpr", "static"):
            self.next()
        k, s = self.t[self.p]
        if k == "i" and (s in TYPES or s.startswith("str")) and (self.t[self.p + 1][0] == "i" or self.peek(1) in ("&", "*")):
            self.next()
            out = []
            while True:
                ref = False
                while self.peek() in ("&", "*"):
                    ref = self.next()[1] == "&" or ref
                name = self.next()[1]
                init = None
                if self.accept("="):
                    init = ("=", self.ternary())
                elif self.accept("("):
                    init = ("(", self.args(")"))
                elif self.accept("{"):
                    init = ("{", self.args("}"))
                out.append((s, ref, name, init))
                if not self.accept(","):
                    return ("decl", out)
        self.p = p
        return ("expr", self.expr())

    def args(self, end):
        out = []
        if self.accept(end):
            return out
        while True:
            out.append(self.ternary())
            if self.accept(end):
                return out
            self.expect(",")

    # expressions
    def expr(self):
        a = self.ternary()
        if self.peek() in ("=", "+=", "-=", "*=", "/="):
            op = self.next()[1]
            return ("assign", op, a, self.expr())
        return a

    def ternary(self):
        c = self.binary(0)
        if self.accept("?"):
            a = self.ternary()
            self.expect(":")
            return ("cond", c, a, self.ternary())
        return c

    LEVELS = [("||",), ("&&",), ("==", "!="), ("<", ">", "<=", ">="), ("+", "-"), ("*", "/", "%")]

    def binary(self, n):
        if n == len(self.LEVELS):
            return self.unary()
        a = self.binary(n + 1)
        while self.peek() in self.LEVELS[n]:
            op = self.next()[1]
            a = ("bin", op, a, self.binary(n + 1))
        return a

    def unary(self):
        s = self.peek()
        if s in ("-", "!", "&", "++", "--", "*", "+"):
            self.next()
            return ("un", s, self.unary())
        return self.postfix(self.primary())

    def primary(self):
        k, s = self.next()
        if k == "n":
            if re.fullmatch(r"\d+", s):
                return ("int", int(s))
            return ("real", float.fromhex(s) if s.startswith("0x") else float(s))
        if k == "s":
            return ("str", s)
        if s == "(":
            e = self.expr()
            self.expect(")")
            return e
        if s == "[":  # [&]() { ... }
            self.expect("&")
            self.expect("]")
            self.expect("(")
            self.expect(")")
            if self.accept("->"):
                self.next()
            return ("lambda", self.block())
        if k == "i":
            return ("name", s)
        die("unexpected %r near %s" % (s, " ".join(x[1] for x in self.t[max(0, self.p - 8):self.p + 8])))

    def postfix(self, e):
        while True:
            if self.accept("("):
                e = ("call", e, self.args(")"))
            elif self.accept("["):
                i = self.expr()
                self.expect("]")
                e = ("index", e, i)
            elif self.accept(".") or self.accept("->"):
                e = ("member", e, self.next()[1])
            elif self.peek() in ("++", "--"):
                e = ("un", self.next()[1], e)
            else:
                return e


def cut_braces(t, p):
    """The text from the '{' at p to its '}'."""
    depth = 0
    for q in range(p, len(t)):
        if t[q] == "{":
            depth += 1
        elif t[q] == "}":
            depth -= 1
            if depth == 0:
                return t[p:q + 1]
    die("unbalanced braces")


class Function:
    def __init__(self, text, m_end):
        """m_end: just after the '(' of the parameter list."""
        depth, p = 1, m_end
        while depth:
            depth += {"(": 1, ")": -1}.get(text[p], 0)
            p += 1
        ps = re.sub(r"<[^<>]*>", "", text[m_end:p - 1])
        self.params = []
        for x in filter(None, (y.strip() for y in ps.split(","))):
            self.params.append((re.search(r"(\w+)$", x).group(1), "&" in x))
        b = text.index("{", p)
        self.text = cut_braces(text, b)
        self.body = None

    def parsed(self):
        if self.body is None:
            self.body = Parser(self.text).block()
        return self.body


CONST = {}


def load_constants():
    d = os.path.join(SOC, "modules")
    for f in ("rad_pcf.hpp", "diffusivity_factor.hpp"):
        for typ, name, v in re.findall(r"^(?:inline )?constexpr (int|double) (\w+) = ([^;]*);", open(os.path.join(d, f)).read(), re.M):
            CONST[name] = int(v.strip("()")) if typ == "int" else const(float(v))
    CONST.update(lim_epsilon=const(sys.float_info.epsilon), lim_min=const(sys.float_info.min), lim_max=const(sys.float_info.max),
                 true=True, false=False, nullptr=None, errormessagelength=8)


HOST = {}


def load_host():
    for f in sorted(os.listdir(SOC)):
        if f.endswith(".cpp") and not f.startswith("rad_device"):
            t = open(os.path.join(SOC, f)).read()
            for m in re.finditer(r"^(?:void|int) (\w+)\(", t, re.M):
                HOST[m.group(1)] = Function(t, m.end())


KERNEL, METHOD = {}, {}


def load_kernels():
    t = re.sub(r"//[^\n]*", "", open(os.path.join(SOC, "rad_device_kernels.hpp")).read())
    for name, v in re.findall(r"^inline constexpr double (\w+) = ([^;]*);", t, re.M):
        CONST[name] = Machine().expr(Parser(v).expr(), {})
    for body in re.findall(r"^enum \w+ : int \{([^}]*)\};", t, re.M):
        n = 0
        for x in filter(None, (y.strip() for y in body.split(","))):
            m = re.fullmatch(r"(\w+)(?: = (\d+))?", x)
            n = int(m.group(2)) if m.group(2) else n
            CONST[m.group(1)] = n
            n += 1
    head = r"KOKKOS_INLINE_FUNCTION [\w:]+ (operator\(\)|\w+)\("
    spans = []
    for m in re.finditer(r"^struct (\w+) \{", t, re.M):
        s = cut_braces(t, m.end() - 1)
        spans.append((m.start(), m.end() - 1 + len(s)))
        for c, v in re.findall(r"static constexpr int (\w+) = (\d+);", s):
            CONST[c] = int(v)
            CONST[m.group(1) + "::" + c] = int(v)
        METHOD[m.group(1)] = {x.group(1): Function(s, x.end()) for x in re.finditer(head, s)}
    for m in re.finditer("^" + head, t, re.M):
        if not any(a <= m.start() < b for a, b in spans):
            KERNEL[m.group(1)] = Function(t, m.end())


# ---------------------------------------------------------------------------------------------------------------------
# Running it

class Break(Exception):
    pass


class Continue(Exception):
    pass


class Return(Exception):
    def __init__(self, v):
        self.v = v


class Cell:
    __slots__ = ("v",)

    def __init__(self, v=None):
        self.v = v


class Closure:
    def __init__(self, body, env):
        self.body, self.env = body, env


REACHED = set()


class Machine:
    """this: the functor whose method runs (its members are in scope)."""

    def __init__(self, this=None, kind=None):
        self.this, self.kind = this, kind

    def call(self, f, args, name=""):
        """args: values, or Cells for references."""
        env = {}
        if len(args) != len(f.params):
            die("%s: %d arguments for %d" % (name, len(args), len(f.params)))
        for (p, ref), a in zip(f.params, args):
            env[p] = a if ref and isinstance(a, Cell) else Cell(a.v if isinstance(a, Cell) else a)
        REACHED.add(name)
        try:
            self.run(f.parsed(), env)
        except Return as r:
            return r.v
        except IndexError as x:
            raise IndexError(name + ": " + str(x)) from None
        return None

    def run(self, s, env):
        k = s[0]
        if k == "block":
            env = dict(env)
            for x in s[1]:
                self.run(x, env)
        elif k == "expr":
            self.expr(s[1], env)
        elif k == "decl":
            for typ, ref, name, init in s[1]:
                env[name] = self.declare(typ, ref, name, init, env)
        elif k == "if":
            if self.truth(s[1], env):
                self.run(s[2], env)
            elif s[3]:
                self.run(s[3], env)
        elif k == "for":
            env = dict(env)
            if s[1]:
                self.run(s[1], env)
            while self.truth(s[2], env):
                try:
                    self.run(s[4], env)
                except Break:
                    break
                except Continue:
                    pass
                if s[3]:
                    self.expr(s[3], env)
        elif k == "switch":
            v = self.expr(s[1], env)
            go = False
            try:
                for c, body in s[2]:
                    go = go or c is None or self.expr(c, env) == v
                    if go:
                        self.run(("block", body), env)
            except Break:
                pass
        elif k == "return":
            raise Return(self.expr(s[1], env) if s[1] else None)
        elif k == "break":
            raise Break()
        elif k == "continue":
            raise Continue()
        elif k == "throw":
            raise RuntimeError("the host code stops here (throw)")

    def declare(self, typ, ref, name, init, env):
        if typ in ("Fal_", "FalI_"):
            a = Arr()
            a.integer = typ == "FalI_"
            return Cell(a)
        if typ == "Fa_":
            if init[0] == "=":
                return Cell(self.expr(init[1], env))
            a = [self.expr(x, env) for x in init[1]]
            r = Arr(a[0].mem if a[0] else None, a[0].off if a[0] else 0)
            r.bounds(a[1:])
            return Cell(r)
        if typ == "std::string":
            return Cell("")
        if init is None:
            return Cell(Obj() if typ in ("Coef",) else fresh(1, name)[0] if typ == "double" else None)
        if init[0] == "{":
            v = [D(self.expr(x, env)) for x in init[1]]
            return Cell(Obj(**dict(zip(("trans", "reflect", "trans_0", "sc1", "sc2"), v))))
        v = self.expr(init[1], env)
        if typ == "double":
            v = D(v) if v is not None else fresh(1, name)[0]
        return Cell(v)

    def truth(self, e, env):
        v = self.expr(e, env)
        return bool(v)

    def lookup(self, name, env):
        if name in env:
            return env[name]
        if self.this is not None and hasattr(self.this, name):
            return Cell(getattr(self.this, name))
        short = name if name in CONST else name.split("::")[-1]
        if short in CONST:
            return Cell(CONST[short])
        if name == "uninit":
            return Cell(None)
        die("unknown name " + name)

    def place(self, e, env):
        """(container, key) of an lvalue."""
        k = e[0]
        if k == "name":
            return self.lookup(e[1], env), None
        if k == "member":
            return self.expr(e[1], env), e[2]
        if k == "call":
            if e[1][0] == "member" and e[1][2] == "at":
                a = self.expr(e[1][1], env)
                return a.mem, a.at([self.expr(x, env) for x in e[2]], 1)
            a = self.expr(e[1], env)
            return a.mem, a.at([self.expr(x, env) for x in e[2]]) if isinstance(a, (Arr, KArr)) else die("not an array")
        if k == "index":
            a = self.expr(e[1], env)
            return a, self.expr(e[2], env)
        die("not an lvalue: " + str(e)[:80])

    def store(self, where, v):
        c, key = where
        if key is None:
            c.v = D(v) if isinstance(c.v, E) else v
        elif isinstance(key, str):
            setattr(c, key, v)
        else:
            c[key] = D(v) if isinstance(c[key], E) else v

    def expr(self, e, env):
        k = e[0]
        if k == "int":
            return e[1]
        if k == "real":
            return const(e[1])
        if k == "str":
            return e[1]
        if k == "name":
            return self.lookup(e[1], env).v
        if k == "member":
            o = self.expr(e[1], env)
            if isinstance(o, (Arr, KArr)):
                if e[2] == "p":
                    return Ptr(o.mem, o.off) if o.mem is not None else None
                return getattr(o, e[2])
            if not hasattr(o, e[2]):
                if e[2].startswith("l_"):
                    return False
                die("no member " + e[2] + " in " + str(e)[:200])
            return getattr(o, e[2])
        if k == "bin":
            return self.binary(e[1], e[2], e[3], env)
        if k == "cond":
            return self.expr(e[2] if self.truth(e[1], env) else e[3], env)
        if k == "assign":
            v = self.expr(e[3], env)
            where = self.place(e[2], env)
            if e[1] != "=":
                v = self.arith(e[1][0], self.expr(e[2], env), v)
            self.store(where, v)
            return v
        if k == "un":
            return self.unary(e[1], e[2], env)
        if k == "index":
            c, key = self.place(e, env)
            return c[key]
        if k == "call":
            return self.invoke(e, env)
        if k == "lambda":
            return Closure(e[1], env)
        die("expression " + k)

    def unary(self, op, a, env):
        if op == "&":
            if a[0] == "name":
                return self.lookup(a[1], env)
            c, key = self.place(a, env)
            return Ptr(c, key)
        if op in ("++", "--"):
            v = self.expr(a, env) + (1 if op == "++" else -1)
            self.store(self.place(a, env), v)
            return v
        v = self.expr(a, env)
        if op == "!":
            return not v
        if op == "-":
            return neg(v) if isinstance(v, E) else -v
        return v

    def binary(self, op, a, b, env):
        if op == "||":
            return self.truth(a, env) or self.truth(b, env)
        if op == "&&":
            return self.truth(a, env) and self.truth(b, env)
        return self.arith(op, self.expr(a, env), self.expr(b, env))

    def arith(self, op, x, y):
        real = isinstance(x, E) or isinstance(y, E)
        if op in ("==", "!="):
            if real:
                die("reals compared for equality")
            return (x == y) if op == "==" else (x != y)
        if op in ("<", ">", "<=", ">="):
            if not real:
                return {"<": x < y, ">": x > y, "<=": x <= y, ">=": x >= y}[op]
            if op == ">":
                return greater(x, y)
            if op == "<":
                return greater(y, x)
            die("comparison %s of reals" % op)
        if not real:
            if op == "/":
                q = abs(x) // abs(y)
                return q if (x < 0) == (y < 0) else -q
            if op == "%":
                return int(math.fmod(x, y))
            return {"+": x + y, "-": x - y, "*": x * y}[op]
        x, y = D(x), D(y)
        if op == "+":
            return add(x, y)
        if op == "-":
            return add(x, neg(y))
        return mul(x, y) if op == "*" else div(x, y)

    def invoke(self, e, env):
        f, args = e[1], e[2]
        if f[0] == "lambda":
            try:
                self.run(f[1], env)
            except Return as r:
                return r.v
            return None
        if f[0] == "member":
            return self.method(f, args, env)
        if f[0] == "name":
            n = f[1].split("::")[-1]
            if f[1] in env and isinstance(env[f[1]].v, Closure):
                self.run(env[f[1]].v.body, env[f[1]].v.env)
                return None
            if f[1] in env or (self.this is not None and hasattr(self.this, n) and "::" not in f[1]):
                c, key = self.place(e, env)
                return c[key]
            if n == "cast_double":
                return D(self.expr(args[0], env))
            if n in ("cast_int", "int", "long", "cast_lg"):
                return int(self.expr(args[0], env))
            if n == "bool":
                return bool(self.expr(args[0], env))
            if n in ("exp", "sqrt", "log", "abs", "fabs"):
                return func("abs" if n == "fabs" else n, self.expr(args[0], env))
            if n in ("fmin2", "fmax2"):
                return minmax(n, self.expr(args[0], env), self.expr(args[1], env))
            if n in ("max_int", "min_int"):
                return (max if n == "max_int" else min)(self.expr(args[0], env), self.expr(args[1], env))
            if n == "fview":
                return self.expr(args[0], env)
            if n in ("RG", "IX", "ftrim"):
                return (n,) + tuple(self.expr(x, env) for x in args)
            if self.kind and n in METHOD[self.kind]:
                return self.call(METHOD[self.kind][n], [self.expr(x, env) for x in args], n)
            table = KERNEL if self.this is not None else HOST
            if n in table:
                g = table[n]
                a = []
                for (p, ref), x in zip(g.params, args):
                    a.append(self.lookup(x[1], env) if ref and x[0] == "name" else self.expr(x, env))
                return (Machine() if table is HOST else self).call(g, a, n)
            die("call of " + f[1])
        c, key = self.place(e, env)
        return c[key]

    def method(self, f, args, env):
        o, name = f[1], f[2]
        a = [self.expr(x, env) for x in args]
        v = self.expr(o, env)
        if isinstance(v, Arr):
            if name == "allocate":
                n = v.bounds(a)
                v.mem, v.off = [None] * n if v.integer else fresh(n), 0
                return None
            if name == "deallocate":
                v.mem = None
                return None
            if name == "lbound":
                return v.lo[a[0] - 1]
            if name == "ubound":
                return v.lo[a[0] - 1] + v.ext[a[0] - 1] - 1
            if name == "at":
                return v.mem[v.at(a, 1)]
            if name == "sec":
                off, ext, st = v.off, [], []
                for x, lo, s in zip(a, v.lo, v.st):
                    if x[0] == "IX":
                        off += (x[1] - lo) * s
                    else:
                        step = x[3] if len(x) > 3 else 1
                        n = max(0, (x[2] - x[1]) // step + 1)
                        if n > 0:
                            off += (x[1] - lo) * s
                        ext.append(n)
                        st.append(s * step)
                return Arr(v.mem, off, [1] * len(ext), ext, st)
            if name == "allocated":
                return v.mem is not None
        # a member that is an array: obj.name(indices)
        m = getattr(v, name)
        return m.mem[m.at(a)]


# ---------------------------------------------------------------------------------------------------------------------
# A band of made-up columns: the same symbols for both sides

def symbols(name, *bounds):
    a = Arr()
    n = a.bounds(list(bounds))
    a.mem = []
    for q in range(n):
        idx, r = [], q
        for lo, e in zip(a.lo, a.ext):
            idx.append(lo + r % e)
            r //= e
        a.mem.append(sym(name + str(tuple(idx))))
    return a


def filled(v, *bounds):
    a = Arr()
    a.mem = [v] * a.bounds(list(bounds))
    return a


def ints(values, lo=1):
    a = Arr()
    a.bounds([lo, lo + len(values) - 1])
    a.mem = list(values)
    return a


class Problem:
    """solar; mode: clear, mcica, hogan or app; ct: first cloudy layer (from 1; nl + 1: none); scatter: i_scatter_method of the
    major gas's k-terms; minor: k-terms of the other gases; holes: some points of the cloudy layers have no cloud."""

    def __init__(self, solar=False, mode="mcica", nl=4, np=2, ct=2, scatter=(1, 3), minor=(2, 1), grey_single=True, rescale=True, quad=True,
                 orog=False, orog_fix=False, holes=True, l_clear=True, n_tile=2, first=True, blue=True, div=True, bands=True, sub_bands=False):
        self.__dict__.update({k: v for k, v in locals().items() if k != "self"})
        if mode == "clear":
            self.ct = nl + 1


def host_objects(q):
    C = CONST
    nl, np, ct = q.nl, q.np, q.ct
    cloudy = q.mode != "clear"
    id_ct = ct if cloudy else nl
    n_type = 2
    nk = max([len(q.scatter)] + list(q.minor) + [1])
    n_abs = 1 + len(q.minor)
    o = Obj()
    i_cloud = {"clear": C["ip_cloud_clear"], "mcica": C["ip_cloud_mcica"], "hogan": C["ip_cloud_mix_max"], "app": C["ip_cloud_mix_max"]}[q.mode]
    solver = {"clear": "ip_solver_homogen_direct", "mcica": "ip_solver_homogen_direct", "hogan": "ip_solver_mix_direct_hogan",
              "app": "ip_solver_mix_app_scat"}[q.mode]
    isolir = C["ip_solar"] if q.solar else C["ip_infra_red"]
    two = C["ip_pifm80"] if q.solar else C["ip_elsasser"]
    bands = q.bands
    o.control = Obj(isolir=isolir, i_2stream=two, i_angular_integration=C["ip_two_stream"], i_cloud=i_cloud, i_direct_tau=-32768, i_sph_mode=0,
                    l_ir_source_quad=q.quad, l_orog=q.orog, l_orog_fix=q.orog_fix, l_grey_single=q.grey_single, l_flux_div=q.div,
                    l_blue_flux_surf=q.solar and q.blue, l_flux_direct_band=q.solar and bands, l_flux_down_band=bands, l_flux_up_band=bands,
                    l_flux_div_band=bands, l_flux_direct_clear_band=q.solar and bands, l_flux_down_clear_band=bands,
                    l_flux_up_clear_band=bands, l_flux_div_clear_band=bands, l_tile=q.n_tile > 0,
                    weight_band=symbols("weight_band", 1, 1), map_channel=ints([1]))
    sub = 2 if q.sub_bands else 1
    o.spectrum = Obj(dim=Obj(nd_band=1, nd_k_term=nk, nd_pathway=0, nd_sub_band=1), photol=Obj(n_pathway=0),
                     gas=Obj(n_band_absorb=ints([n_abs]), index_absorb=symbols("unused", 1, n_abs, 1, 1)),
                     solar=Obj(weight_blue=symbols("weight_blue", 1, 1)), var=Obj(wavelength_sub_band=symbols("wavelength", 0, 2, 1, 1)),
                     map=Obj(n_sub_band_k=filled(sub, 1, nk, 1, 1), list_sub_band_k=filled(1, 1, sub, 1, nk, 1, 1),
                             weight_sub_band_k=symbols("weight_sub_band", 1, sub, 1, nk, 1, 1)))
    o.bound = Obj(orog_corr=symbols("orog_corr", 1, np), zen_0=symbols("sec_0", 1, np), n_point_tile=np, n_tile=q.n_tile)
    o.atm = Obj(n_profile=np, n_layer=nl)
    # clouds: the points listed, and the sub-columns
    listed = {(l, i): cloudy and i >= ct and not (q.holes and (l + i) % 3 == 0) for l in range(1, np + 1) for i in range(1, nl + 1)}
    frac = symbols("frac", 1, np, id_ct, nl, 1, n_type)
    for l in range(1, np + 1):
        for i in range(id_ct, nl + 1):
            if not listed[l, i]:
                for k in (1, 2):
                    frac.mem[frac.at([l, i, k])] = const(0.0)
    n_gen, n_req = 3, 5
    first, m = [], 1
    counts = [1 + (t % 3) for t in range(len(q.scatter))]
    for n in counts + [0] * (nk + 1 - len(counts)):
        first.append(m)
        m += n
    fs = Arr()
    fs.bounds([1, 1, 1, nk + 1])
    fs.mem = (first + [m] * (nk + 1))[:nk + 1]
    sk = Arr()
    sk.bounds([1, 1, 1, nk])
    sk.mem = (counts + [1] * nk)[:nk]
    o.cld = Obj(n_cloud_type=n_type, n_condensed=2, c_sub=symbols("c_sub", 1, np, id_ct, nl, 1, n_gen, 1, n_type), frac_cloud=frac,
                frac_cloudy=symbols("frac_cloudy", 1, np), w_cloud=symbols("w_cloud", 1, np, id_ct, nl), first_subcol_k=fs, subcol_k=sk,
                subcol_reorder=ints([2, 3, 1, 3, 2]))
    o.dimen = Obj(nd_subcol_req=n_req, nd_channel=1)
    ncp, icp = [], Arr()
    icp.bounds([1, np, id_ct, nl])
    icp.mem = [0] * (np * (nl - id_ct + 1))
    for i in range(id_ct, nl + 1):
        ls = [l for l in range(1, np + 1) if listed[l, i]]
        ncp.append(len(ls))
        for n, l in enumerate(ls, 1):
            icp.mem[icp.at([n, i])] = l
    o.n_cloud_profile, o.i_cloud_profile = ints(ncp, id_ct), icp
    clr = max(ct - 1, 1) if cloudy else nl
    o.nd_layer_clr = clr
    two_d = {n: symbols(n, 1, np, 1, clr) for n in ("k_grey_tot_clr", "k_ext_scat_clr", "forward_scatter_clr", "tau_clr", "tau_clr_dir", "omega_clr")}
    three = {n: symbols(n, 1, np, id_ct, nl, 0, n_type) for n in ("k_grey_tot", "k_ext_scat", "forward_scatter", "tau", "tau_dir", "omega")}
    comp = {n: symbols(n, 1, np, id_ct, nl, 0, 2) for n in ("k_ext_tot_cloud_comp", "k_ext_scat_cloud_comp", "forward_scatter_cloud_comp")}
    o.ss_prop = Obj(phase_fnc_clr=symbols("phase_fnc_clr", 1, np, 1, clr, 1, 1), phase_fnc=symbols("phase_fnc", 1, np, id_ct, nl, 1, 1, 0, n_type),
                    phase_fnc_cloud_comp=symbols("phase_fnc_cloud_comp", 1, np, id_ct, nl, 1, 1, 0, 2),
                    phase_fnc_no_cloud=symbols("phase_fnc_no_cloud", 1, np, id_ct, nl, 1, 1),
                    forward_scatter_no_cloud=symbols("forward_scatter_no_cloud", 1, np, id_ct, nl), **two_d, **three, **comp)
    o.planck = Obj(flux=symbols("planck", 1, np, 0, nl), diff=symbols("diff_planck", 1, np, 1, nl), diff_2=symbols("diff_planck_2", 1, np, 1, nl),
                   flux_ground=symbols("planck_ground", 1, np), flux_tile=symbols("planck_tile", 1, np, 1, max(q.n_tile, 1)))
    empty = Arr()
    o.sph = Obj(common=Obj(path_div=symbols("path_div", 1, np, 1, nl), adjust_solar_ke=empty, path=empty, path_base=empty, trans_0_cloud=empty),
                clear=Obj(flux_direct=empty, flux_direct_div=empty, trans_0=empty), allsky=Obj(flux_direct=empty, flux_direct_div=empty, trans_0=empty))
    r = {}
    for n in ("flux_direct", "flux_down", "flux_up", "flux_direct_clear", "flux_down_clear", "flux_up_clear"):
        r[n] = symbols("total_" + n, 1, np, 0, nl, 1, 1)
        r[n + "_band"] = symbols("total_" + n + "_band", 1, np, 0, nl, 1, 1)
    for n in ("flux_div", "flux_div_clear"):
        r[n] = symbols("total_" + n, 1, np, 1, nl, 1, 1)
    r["flux_div_band"] = symbols("total_flux_div_band", 1, np, 1, nl, 1, 1)
    r["flux_div_clear_band"] = symbols("total_flux_div_clear_band", 1, np, 1, nl, 1, 1)
    for n in ("flux_up_tile", "flux_up_blue_tile"):
        r[n] = symbols("total_" + n, 1, np, 1, max(q.n_tile, 1), 1, 1)
    for n in ("flux_direct_blue_surf", "flux_up_blue_surf", "flux_down_blue_surf"):
        r[n] = symbols("total_" + n, 1, np)
    o.radout = Obj(**r)
    o.flags = Obj(any=Cell(q.first), band=ints([q.first]), channel=ints([q.first]), tile=ints([q.first]))
    # arguments of solve_band_k_eqv_scl
    dim = dict(nd_profile=np, nd_layer=nl, nd_layer_clr=clr, id_ct=id_ct, nd_column=1, nd_flux_profile=np, nd_radiance_profile=1, nd_j_profile=1,
               nd_abs=n_abs, nd_esft_term=nk, nd_cloud_type=n_type, nd_region=2, nd_overlap_coeff=8, nd_max_order=1, nd_sph_coeff=1,
               nd_brdf_basis_fnc=2, nd_brdf_trunc=1, nd_viewing_level=1, nd_direction=1, nd_source_coeff=2, nd_point_tile=np,
               nd_tile=max(q.n_tile, 1), nd_cloud_component=2)
    o.k_abs = symbols("k_abs", 1, np, 1, nl, 1, nk, 1, n_abs)
    o.w_abs = symbols("w_abs", 1, nk, 1, n_abs)
    o.rho_alb = symbols("rho_alb", 1, np, 1, 2)
    o.rho_tile = symbols("rho_alb_tile", 1, np, 1, 2, 1, max(q.n_tile, 1))
    o.solar_irrad = symbols("solar_irrad", 1, np)
    o.mass = symbols("mass", 1, np, 1, nl)
    o.w_free = symbols("w_free", 1, np, id_ct, nl)
    o.overlap = symbols("overlap", 1, np, id_ct - 1, nl, 1, 8)
    method = Arr()
    method.bounds([1, nk, 1, n_abs])
    method.mem = (list(q.scatter) + [1] * nk)[:nk] + [1] * (nk * (n_abs - 1))
    p = lambda a: Ptr(a.mem, a.off)
    dummy = lambda: Ptr(fresh(64, "dummy"))
    # the major gas is the second in k_abs_layer, so that index_abs matters
    order = [2, 1] + list(range(3, n_abs + 1)) if n_abs > 1 else [1]
    n_esft = [0] * n_abs
    for a, n in zip(order, [len(q.scatter)] + list(q.minor)):
        n_esft[a - 1] = n
    method_all = Arr()
    method_all.bounds([1, nk, 1, n_abs])
    method_all.mem = [1] * (nk * n_abs)
    for t, m_ in enumerate(q.scatter, 1):
        method_all.mem[method_all.at([t, order[0]])] = m_
    o.order, o.n_esft, o.counts = order, n_esft, counts
    o.args = dict(dim, ierr=0, control=o.control, dimen=o.dimen, spectrum=o.spectrum, atm=o.atm, cld=o.cld, bound=o.bound, radout=o.radout, n_profile=np,
                  n_layer=nl, d_mass_p=p(o.mass), i_angular_integration=C["ip_two_stream"], i_2stream=two, n_order_phase=1, l_rescale=q.rescale,
                  i_scatter_method_band=C["ip_scatter_hybrid"], i_scatter_method_term_p=p(method_all), i_solver=C[solver], i_band=1, n_abs=n_abs,
                  index_abs_p=Ptr(list(order)), n_abs_esft_p=Ptr(list(n_esft)), k_abs_layer_p=p(o.k_abs), w_abs_esft_p=p(o.w_abs), isolir=isolir,
                  zen_0_p=p(o.bound.zen_0), solar_irrad_p=p(o.solar_irrad), sph=o.sph, planck=o.planck, rho_alb_p=p(o.rho_alb), l_tile=q.n_tile > 0,
                  n_point_tile=np, n_tile=q.n_tile, list_tile_p=Ptr(list(range(1, np + 1))), rho_alb_tile_p=p(o.rho_tile), ss_prop=o.ss_prop,
                  photol_p=None, l_photol_only_p=Ptr([False] * n_abs), l_cloud=cloudy, i_cloud=i_cloud, n_cloud_top=ct, n_region=2, k_clr=1,
                  w_free_p=p(o.w_free), cloud_overlap_p=p(o.overlap), l_cloud_cmp_p=Ptr([True, True]), n_cloud_profile_p=p(o.n_cloud_profile),
                  i_cloud_profile_p=p(o.i_cloud_profile), i_cloud_type_p=Ptr([1, 2]), i_cloud_representation=C["ip_cloud_combine_ice_water"],
                  l_initial=o.flags.any, l_initial_band_p=p(o.flags.band), l_initial_channel_p=p(o.flags.channel),
                  l_initial_channel_tile_p=p(o.flags.tile), l_actinic=False, l_clear=q.l_clear, i_solver_clear=C["ip_solver_homogen_direct"])
    f = HOST["solve_band_k_eqv_scl"]
    for name, ref in f.params:
        if name not in o.args:
            o.args[name] = dummy() if name.endswith("_p") else 0
    return o


def run_host(q):
    o = host_objects(q)
    f = HOST["solve_band_k_eqv_scl"]
    Machine().call(f, [o.args[n] for n, _ in f.params], "solve_band_k_eqv_scl")
    return o


def launch(kind, n, **members):
    m = Machine(Obj(**members), kind)
    f = METHOD[kind]["operator()"]
    for i in range(n):
        m.call(f, [i], kind)


def run_kernels(q):
    """What Engine::kernels and sum_terms of rad_device.cpp do, on the arrays of host_objects."""
    o = host_objects(q)
    C = CONST
    nl, nc, ct = q.nl, q.np, q.ct
    cloudy = q.mode != "clear"
    mix = q.mode in ("hogan", "app")
    n_term, minor = len(q.scatter), list(q.minor)
    n_mt = sum(minor)
    b = Obj(nc=nc, nl=nl, n_term=n_term, n_minor=len(minor), n_minor_term=n_mt, n_type=2 if cloudy else 0,
            mode=C[{"hogan": "cloud_mix_hogan", "app": "cloud_mix_app"}.get(q.mode, "cloud_mcica")], solar=q.solar, rescale=q.rescale, quad=q.quad and not q.solar,
            orog=q.orog and q.solar, orog_fix=q.orog_fix, pifm80=q.solar, temp_max=const(math.log(1.0 / sys.float_info.epsilon)))
    b.term_scatter = list(q.scatter)
    first, sub_term, sub_index = [0], [], []
    for t, n in enumerate(o.counts):
        if mix:
            sub_term.append(t)
            sub_index.append(0)
        elif cloudy:
            for m in range(o.cld.first_subcol_k.mem[t], o.cld.first_subcol_k.mem[t + 1]):
                s = m % o.dimen.nd_subcol_req or o.dimen.nd_subcol_req
                sub_term.append(t)
                sub_index.append(o.cld.subcol_reorder.mem[s - 1] - 1)
        first.append(len(sub_term))
    n_sub = len(sub_term)
    b.n_sub, b.term_first_sub, b.sub_term, b.sub_index = n_sub, first, sub_term, sub_index
    b.term_sub_inv = [const(1.0) if mix or not cloudy else div(const(1.0), const(n)) for n in o.counts]
    b.minor_first = [sum(minor[:j]) for j in range(len(minor) + 1)]
    b.minor_grey = [int(not q.solar and n == 1 and q.grey_single) for n in minor]
    b.type_comp, b.cloud_top, b.cloudy, b.n_subcol = [0, 1], [ct - 1] * nc, [int(cloudy)] * nc, 3

    def fill(n2, n3, f):
        a = KArr(nc, n2, n3)
        for c in range(nc):
            for i in range(n2):
                for k in range(n3):
                    x = f(c + 1, i, k)
                    if x is not None:
                        a.mem[a.at([c, i, k])] = x
        return a

    def g(a, *idx):
        return a.mem[a.at(list(idx))]

    ss = o.ss_prop
    major, others = o.order[0], o.order[1:]
    b.minor_weight = [g(o.w_abs, k + 1, a) for a, n in zip(others, minor) for k in range(n)]
    terms = [(a, k + 1) for a, n in zip(others, minor) for k in range(n)]
    b.mass = fill(nl, 1, lambda l, i, k: g(o.mass, l, i + 1))
    b.sec_0 = fill(1, 1, lambda l, i, k: g(o.bound.zen_0, l))
    b.orog_corr = fill(1, 1, lambda l, i, k: g(o.bound.orog_corr, l))
    b.k_major = fill(nl, n_term, lambda l, i, t: g(o.k_abs, l, i + 1, t + 1, major))
    b.k_minor = fill(nl, n_mt, lambda l, i, t: g(o.k_abs, l, i + 1, terms[t][1], terms[t][0]))

    def full(clr, tot):
        return fill(nl, 1, lambda l, i, k: clr(l, i + 1) if i + 1 < ct else tot(l, i + 1))

    b.k_grey_tot = full(lambda l, i: g(ss.k_grey_tot_clr, l, i), lambda l, i: g(ss.k_grey_tot, l, i, 0))
    b.k_ext_scat = full(lambda l, i: g(ss.k_ext_scat_clr, l, i), lambda l, i: g(ss.k_ext_scat, l, i, 0))
    b.asym = full(lambda l, i: g(ss.phase_fnc_clr, l, i, 1), lambda l, i: g(ss.phase_fnc, l, i, 1, 0))
    b.forward = full(lambda l, i: g(ss.forward_scatter_clr, l, i), lambda l, i: g(ss.forward_scatter, l, i, 0))

    def below(n3, f):
        return fill(nl, n3 if cloudy else 0, lambda l, i, k: f(l, i + 1, k + 1) if i + 1 >= ct else None)

    b.c_sub = below(6, lambda l, i, k: g(o.cld.c_sub, l, i, (k - 1) % 3 + 1, (k - 1) // 3 + 1))
    b.frac_cloud = below(2, lambda l, i, k: g(o.cld.frac_cloud, l, i, k))
    b.frac_cloudy = fill(1, 1, lambda l, i, k: g(o.cld.frac_cloudy, l))
    b.w_cloud = below(1, lambda l, i, k: g(o.cld.w_cloud, l, i))
    b.w_free = below(1, lambda l, i, k: g(o.w_free, l, i))
    b.overlap = fill(nl + 1, 8 if cloudy else 0, lambda l, i, k: g(o.overlap, l, i, k + 1) if i >= ct - 1 else None)
    b.asym_no_cloud = below(1, lambda l, i, k: g(ss.phase_fnc_no_cloud, l, i, 1))
    b.forward_no_cloud = below(1, lambda l, i, k: g(ss.forward_scatter_no_cloud, l, i))
    b.ext_cmp = below(2, lambda l, i, k: g(ss.k_ext_tot_cloud_comp, l, i, k))
    b.scat_cmp = below(2, lambda l, i, k: g(ss.k_ext_scat_cloud_comp, l, i, k))
    b.asym_cmp = below(2, lambda l, i, k: g(ss.phase_fnc_cloud_comp, l, i, 1, k))
    b.forward_cmp = below(2, lambda l, i, k: g(ss.forward_scatter_cloud_comp, l, i, k))
    b.t_grey_tot = below(2, lambda l, i, k: g(ss.k_grey_tot, l, i, k))
    b.t_ext_scat = below(2, lambda l, i, k: g(ss.k_ext_scat, l, i, k))
    b.t_asym = below(2, lambda l, i, k: g(ss.phase_fnc, l, i, 1, k))
    b.t_forward = below(2, lambda l, i, k: g(ss.forward_scatter, l, i, k))
    b.diff_planck = fill(nl, 1, lambda l, i, k: g(o.planck.diff, l, i + 1))
    b.diff_planck_2 = fill(nl, 1, lambda l, i, k: g(o.planck.diff_2, l, i + 1))
    if q.solar:
        b.inc_down = fill(1, 1, lambda l, i, k: div(g(o.solar_irrad, l), g(o.bound.zen_0, l)))
    else:
        b.inc_down = fill(1, 1, lambda l, i, k: neg(g(o.planck.flux, l, 0)))
    b.d_planck_surf = fill(1, 1, lambda l, i, k: add(g(o.planck.flux_ground, l), neg(g(o.planck.flux, l, nl))))
    b.alb_diff = fill(1, 1, lambda l, i, k: g(o.rho_alb, l, C["ip_surf_alb_diff"]))
    b.alb_dir = fill(1, 1, lambda l, i, k: g(o.rho_alb, l, C["ip_surf_alb_dir"]))
    lev = 2 * nl + 2
    n_solve = max(n_term, n_sub)
    for names, n2, n3 in (("m_trans m_source", nl, n_mt), ("m_sum", nl, C["n_work"] * len(minor)), ("m_add", nl, len(minor)),
                          ("m_flux", nl + 1, len(minor)), ("adjust", nl, 1), ("trans reflect s1 s2 trans_0", nl, n_term),
                          ("c_trans c_reflect c_s1 c_s2 c_trans_0", nl, n_sub), ("w_beta w_gamma w_h w_s_up w_s_down", nl, n_solve),
                          ("x_beta x_gamma x_h x_s_up x_s_down", nl, n_term if mix else 0), ("sub_total", lev, n_sub), ("sub_direct", nl + 1, n_sub),
                          ("total total_clear", lev, n_term), ("direct direct_clear", nl + 1, n_term)):
        for n in names.split():
            setattr(b, n, KArr(nc, n2, n3, n))
    launch("MinorLayer", nc * nl * n_mt, b=b)
    launch("MinorColumn", nc * len(minor), b=b)
    launch("GreyLayer", nc * nl, b=b)
    launch("ClearLayer", nc * nl * n_term, b=b)
    launch("ClearSolve", nc * n_term, b=b)
    if mix:
        launch("MixLayer", nc * nl * n_sub, b=b)
        launch("MixSolve", nc * n_sub, b=b)
    else:
        launch("CloudLayer", nc * nl * n_sub, b=b)
        launch("CloudSolve", nc * n_sub, b=b)
    launch("Combine", nc * lev * n_term, b=b)

    # the sums (sum_fields, sum_terms)
    cc, wt = o.control, []
    weight = [mul(g(cc.weight_band, 1), g(o.w_abs, t + 1, major)) for t in range(n_term)]
    channel = weight
    if q.sub_bands:
        channel = []
        for t in range(n_term):
            x = const(0.0)
            for s in (1, 2):
                x = add(x, mul(g(cc.weight_band, 1), g(o.spectrum.map.weight_sub_band_k, s, t + 1, 1)))
            channel.append(x)
    blue = [mul(g(o.spectrum.solar.weight_blue, 1), g(o.w_abs, t + 1, major)) for t in range(n_term)]
    wt = weight + channel + blue
    T, CH, BL = 0, 1, 2
    fields = []

    def field(kind, clear, w, name, has, surface=False):
        if has and (not clear or q.l_clear):
            fields.append((C[kind], clear, w, getattr(o.radout, name), surface, kind))
        elif has and clear and q.first:
            a = getattr(o.radout, name)
            a.mem = [const(0.0)] * len(a.mem)

    for suffix, w, on in (("", CH, True), ("_band", T, q.bands)):
        for clear in (False, True):
            c = "_clear" if clear else ""
            field("sum_div", clear, w, "flux_div" + c + suffix, on and (q.div or suffix != ""))
            field("sum_direct", clear, w, "flux_direct" + c + suffix, on and q.solar)
            field("sum_up", clear, w, "flux_up" + c + suffix, on)
            field("sum_down", clear, w, "flux_down" + c + suffix, on)
    for kind, n in (("sum_direct", "direct"), ("sum_up", "up"), ("sum_down", "down")):
        field(kind, False, BL, "flux_%s_blue_surf" % n, q.solar and q.blue, True)
    field("sum_tile_sw" if q.solar else "sum_tile_lw", False, T, "flux_up_tile", q.n_tile > 0)
    field("sum_tile_sw", False, BL, "flux_up_blue_tile", q.n_tile > 0 and q.solar and q.blue)
    rows = []
    for f, (kind, clear, w, a, surface, name) in enumerate(fields):
        n = 1 if surface else a.ext[1]
        rows += [(f, nl if surface else i) for i in range(n)]

    def ref(l, r):
        f, i = rows[r]
        a, surface = fields[f][3], fields[f][4]
        return a.mem, a.at([l]) if surface else a.at([l, a.lo[1] + i, 1])

    value = fill(len(rows), 1, lambda l, r, k: ref(l, r)[0][ref(l, r)[1]])
    nt = max(q.n_tile, 1)
    s = Obj(n_row=len(rows), row_field=[r[0] for r in rows], row_level=[r[1] for r in rows], kind=[f[0] for f in fields], clear=[int(f[1]) for f in fields],
            first=[int(q.first)] * len(fields), weight=[f[2] for f in fields], w=wt, value=value,
            tile_diff=fill(nt, 1, lambda l, k, z: g(o.rho_tile, l, C["ip_surf_alb_diff"], k + 1)),
            tile_dir=fill(nt, 1, lambda l, k, z: g(o.rho_tile, l, C["ip_surf_alb_dir"], k + 1)),
            tile_planck=fill(nt, 1, lambda l, k, z: g(o.planck.flux_tile, l, k + 1)), air_planck=fill(1, 1, lambda l, i, k: g(o.planck.flux, l, nl)))
    launch("SumFields", nc * len(rows), b=b, s=s)
    for c in range(nc):
        for r in range(len(rows)):
            mem, at = ref(c + 1, r)
            mem[at] = value.mem[value.at([c, r])]
    return o


def compare(q):
    """(outputs the host changes, differences)"""
    a, b, start = run_host(q).radout, run_kernels(q).radout, host_objects(q).radout
    bad, n = [], 0
    for name, x in vars(a).items():
        y = getattr(b, name)
        for k, (u, v) in enumerate(zip(x.mem, y.mem)):
            n += u is not getattr(start, name).mem[k]
            if u is not v:
                bad.append("%s[%d]:\n      host   %s\n      kernel %s" % (name, k, show(u), show(v)))
    return n, bad


def cases():
    full, none, absorb, approx = 1, 3, 2, 4
    out = []
    for solar in (False, True):
        s = dict(solar=solar, scatter=(full, approx, full) if solar else (full, none, absorb))
        out.append(("no cloud", dict(s, mode="clear")))
        out.append(("no cloud, no rescaling", dict(s, mode="clear", rescale=False, quad=False)))
        for nl, ct in ((4, 1), (4, 2), (4, 3), (4, 4), (1, 1), (2, 1), (2, 2)):
            for mode in ("mcica", "hogan") + (() if solar else ("app",)):
                out.append(("%s, %d layers, cloud from layer %d" % (mode, nl, ct), dict(s, mode=mode, nl=nl, ct=ct)))
        for mode in ("mcica", "hogan"):
            out.append((mode + ", cloud everywhere, no rescaling", dict(s, mode=mode, ct=1, holes=False, rescale=False, quad=False)))
            out.append((mode + ", later band, sub-bands, no clear-sky fluxes", dict(s, mode=mode, first=False, l_clear=False, sub_bands=True)))
            out.append((mode + ", first band without clear-sky fluxes", dict(s, mode=mode, l_clear=False, n_tile=0)))
            out.append((mode + ", later band", dict(s, mode=mode, first=False)))
            out.append((mode + ", one k-term, one gas", dict(s, mode=mode, scatter=(full,), minor=())))
            out.append((mode + ", single k-terms not grey", dict(s, mode=mode, grey_single=False, minor=(1, 3, 1))))
            if solar:
                out.append((mode + ", slope", dict(s, mode=mode, orog=True)))
                out.append((mode + ", slope, l_orog_fix", dict(s, mode=mode, orog=True, orog_fix=True)))
        if solar:
            out.append(("no cloud, slope", dict(s, mode="clear", orog=True)))
    return out


def main():
    global SEED
    sys.setrecursionlimit(20000)
    load_constants()
    load_host()
    load_kernels()
    failed = 0
    for name, kw in cases():
        title = ("sw " if kw["solar"] else "lw ") + name
        total = 0
        for SEED in range(RUNS):
            POOL.clear()
            POOL[("zero",)] = ZERO
            load_constants()
            load_kernels()
            try:
                n, bad = compare(Problem(**kw))
            except (IndexError, RuntimeError) as x:
                n, bad = 0, [type(x).__name__ + ": " + str(x)]
            total += n
            if bad:
                break
        if not bad and total == 0:
            bad = ["the host changed nothing: the case tests nothing"]
        if bad:
            failed += 1
            print("DIFFERS  %s (run %d): %d of %d values" % (title, SEED, len(bad), n))
            for x in bad[:3]:
                print("    " + x)
        elif "-v" in sys.argv:
            print("same     %s: %d values" % (title, total))
    print("%d cases, %d differ; host routines read: %s" % (len(cases()), failed, ", ".join(sorted(n for n in REACHED if n in HOST))))
    sys.exit(1 if failed else 0)


main()
