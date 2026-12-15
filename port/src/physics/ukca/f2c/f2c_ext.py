# Extensions of f2c.py for the CoMorph port: derived types (structs with allocatable/pointer array components,
# arrays of structs, pointers to structs), real32 (real_cvprec) arithmetic, array sections of components,
# pointer assignment, allocate/deallocate, size/lbound/ubound/allocated/associated, trim.
#
# install(M) replaces methods of f2c.Gen (M is the f2c module).
import re, copy, collections
from f2c_parse import *


def install(M):
    M.ex_const = lambda e: ex_const(M, e)
    G = M.Gen
    Unsupported = M.Unsupported
    mangle = M.mangle

    def deco(fn):
        setattr(G, fn.__name__, fn)
        return fn

    REAL = ('r', 'f')

    def arith_tag(a, b):
        if 'r' in (a, b):
            return 'r'
        if 'f' in (a, b):
            return 'f'
        return 'i'

    def ctype_tag(t):
        return {'r': 'double', 'f': 'float', 'i': 'int', 'l': 'lg'}[t]

    def elem_sym(bs):
        s2 = copy.copy(bs)
        s2.dims = None
        s2.alloc = False
        s2.pointer = False
        return s2

    # ------------------------------------------------------------------ types
    @deco
    def tag_of(self, s):
        if s.ftype == 'real':
            return 'f' if s.ctype() == 'float' else 'r'
        return {'integer': 'i', 'logical': 'l', 'character': 'c', 'type': 't'}[s.ftype]

    @deco
    def need_type(self, tname):
        M.TYPES_NEEDED.setdefault(tname, None)

    @deco
    def resolve(self, e):
        """designator -> (code, Sym).  Sym.dims is None for scalars and array elements."""
        k = e[0]
        if k == 'name':
            n = e[1]
            s = self.sym(n)
            if s is None:
                raise Unsupported('unknown name ' + n)
            code = mangle(n)
            if s.dummy and s.optional and s.dims is None:
                code = '(*%s_p)' % mangle(n)
            return code, s
        if k == 'comp':
            bc, bs = self.resolve(e[1])
            if bs.ftype != 'type' or bs.dims is not None:
                raise Unsupported('component of non-scalar-type')
            for c in M.type_comps(bs.tname):
                if c.name == e[2]:
                    self.need_type(bs.tname)
                    c2 = copy.copy(c)
                    c2.is_comp = True
                    return bc + ('->' if bs.pointer else '.') + mangle(c.name), c2
            raise Unsupported('no component %s in %s' % (e[2], bs.tname))
        if k == 'call':
            bc, bs = self.resolve(e[1])
            if bs.dims is None and bs.ftype == 'character' and len(e[2]) == 1 and e[2][0] is not None and e[2][0][0] == 'range':
                # substring s(lo:hi) of a scalar or of an array element (an rvalue)
                rg = e[2][0]
                lo = self.ex(rg[1])[0] if rg[1] is not None else '1'
                if rg[2] is None:
                    raise Unsupported('substring without upper bound')
                return 'fsubstr(%s, %s, %s)' % (bc, lo, self.ex(rg[2])[0]), bs
            if bs.dims is None:
                raise Unsupported('call on non-array')
            if any(a is not None and a[0] == 'range' for a in e[2]):
                raise Unsupported('section used as element')
            return self.elem_code(bc, bs, [self.ex(a)[0] for a in e[2]]), elem_sym(bs)
        if k == 'paren':
            return self.resolve(e[1])
        raise Unsupported('desig ' + str(e[0]))

    G.desig = G.resolve

    @deco
    def arr_ref(self, e):
        """array designator (whole, or section/element ref) -> (code, sym, args|None); None if not an array ref"""
        if e is None:
            return None
        if e[0] in ('name', 'comp'):
            try:
                code, s = self.resolve(e)
            except Unsupported:
                return None
            if s.dims is not None:
                return code, s, None
            return None
        if e[0] == 'call':
            f = e[1]
            if f[0] == 'name':
                s0 = self.sym(f[1])
                if s0 is None or s0.dims is None:
                    return None
            try:
                code, s = self.resolve(f)
            except Unsupported:
                return None
            if s.dims is None:
                return None
            return code, s, e[2]
        return None

    @deco
    def isarr(self, node):
        return self.arr_ref(node) is not None

    @deco
    def dim_bound(self, s, e):
        """a declared bound: module arrays' bounds are evaluated in their module (parameters it imports)"""
        if getattr(s, 'module', None) and not getattr(s, 'dummy', False):
            try:
                return const_code(M, subst_params(M, e, s.module))
            except Unsupported:
                pass
        return self.ex(e)[0]

    @deco
    def dim_lo(self, code, s, d):
        dd = s.dims[d]
        if not getattr(s, 'is_comp', False):
            if dd[2] == 'e':
                return self.dim_bound(s, dd[0]) if dd[0] is not None else '1'
            if dd[2] == 'a' and dd[0] is not None:
                return self.ex(dd[0])[0]
        return '%s.lb(%d)' % (code, d + 1)

    @deco
    def dim_hi(self, code, s, d):
        dd = s.dims[d]
        if not getattr(s, 'is_comp', False) and dd[2] == 'e':
            return self.dim_bound(s, dd[1])
        return '%s.ub(%d)' % (code, d + 1)

    @deco
    def range_dims(self, ref):
        """list of (dim index, lo_code, hi_code) for the range dims of array ref"""
        code, s, args = ref
        res = []
        for d in range(len(s.dims)):
            a = args[d] if args is not None else None
            if args is None or (a is not None and a[0] == 'range'):
                lo = self.ex(a[1])[0] if (a is not None and a[1] is not None) else self.dim_lo(code, s, d)
                hi = self.ex(a[2])[0] if (a is not None and a[2] is not None) else self.dim_hi(code, s, d)
                res.append((d, lo, hi))
        return res, s

    @deco
    def sections(self, e, out):
        """collect array refs that are whole arrays or sections in expression e"""
        if e is None:
            return
        k = e[0]
        if k == 'comp' and self.type_sec_ref(e) is not None:
            out.append(e)
            return
        if k in ('name', 'comp'):
            r = self.arr_ref(e)
            if r:
                out.append(e)
        elif k == 'call':
            r = self.arr_ref(e)
            if r is not None:
                if any(a is not None and a[0] == 'range' for a in e[2]):
                    out.append(e)
                for a in e[2]:
                    if a is not None and a[0] != 'range':
                        self.sections(a, out)
            else:
                for a in e[2]:
                    if a is not None and a[0] not in ('range', 'kw'):
                        self.sections(a, out)
                    elif a is not None and a[0] == 'kw':
                        self.sections(a[2], out)
        elif k == 'bin':
            self.sections(e[2], out)
            self.sections(e[3], out)
        elif k == 'un':
            self.sections(e[2], out)
        elif k == 'paren':
            self.sections(e[1], out)

    @deco
    def elem_code(self, code, s, idx):
        """element reference; arrays a hand mirror holds as a 0-based std::vector (lower bound 1) use [i-1]"""
        if len(idx) == 1 and getattr(s, 'module', None) and mirror_vector(M, s.module, s.name):
            return '%s[std::size_t((%s) - 1)]' % (code, idx[0])
        return '%s(%s)' % (code, ', '.join(idx))

    @deco
    def type_sec_ref(self, e):
        """for x(sec)%c (x an array of derived type, whole or a section): the ref of x(sec); else None"""
        if e is None or e[0] != 'comp':
            return None
        b = e[1]
        if b[0] == 'comp':
            return self.type_sec_ref(b)
        r = self.arr_ref(b)
        if r is None or r[1].ftype != 'type':
            return None
        if r[2] is None or any(x is not None and x[0] == 'range' for x in r[2]):
            return r
        return None

    @deco
    def _comp_sym_of(self, e):
        """the component symbol named by x(sec)%a (for x(sec)%a%b)"""
        r = self.type_sec_ref(e)
        tname = r[1].tname if e[1][0] != 'comp' else self._comp_sym_of(e[1]).tname
        for c in M.type_comps(tname):
            if c.name == e[2]:
                return c
        raise Unsupported('no component %s in %s' % (e[2], tname))

    @deco
    def sec_ref(self, e):
        return self.type_sec_ref(e) or self.arr_ref(e)

    @deco
    def is_section(self, a):
        """a whole array or an array section (rank > 0)"""
        r = self.arr_ref(a)
        if r is None:
            return False
        return r[2] is None or any(x is not None and x[0] == 'range' for x in r[2])

    @deco
    def off(self, var, lhs_lo, my_lo):
        if lhs_lo == my_lo:
            return var
        return '(%s - (%s) + (%s))' % (var, lhs_lo, my_lo)

    @deco
    def subst_section(self, e, vars_, lhs_lo):
        """elementwise expression of e with the k-th range replaced by loop var"""
        k = e[0]
        if k == 'comp' and self.type_sec_ref(e) is not None:
            bc, _bt = self.subst_section(e[1], vars_, lhs_lo)
            bsym = self.type_sec_ref(e)[1] if e[1][0] != 'comp' else None
            tname = bsym.tname if bsym is not None else self._comp_sym_of(e[1]).tname
            for c in M.type_comps(tname):
                if c.name == e[2]:
                    self.need_type(tname)
                    if c.dims is not None:
                        raise Unsupported('array component of a section of derived type')
                    return bc + '.' + mangle(c.name), self.tag_of(c)
            raise Unsupported('no component %s in %s' % (e[2], tname))
        ref = self.arr_ref(e) if k in ('name', 'comp', 'call') else None
        if ref is not None:
            code, s, args = ref
            vec = lambda a: (a is not None and a[0] in ('name', 'comp', 'call') and self.is_section(a))
            is_sec = args is None or any(a is not None and (a[0] == 'range' or vec(a)) for a in args)
            if is_sec:
                rd, _ = self.range_dims(ref)
                idx = []
                j = 0
                jr = 0
                for d in range(len(s.dims)):
                    a = args[d] if args is not None else None
                    if args is None or (a is not None and a[0] == 'range'):
                        lo_c = rd[jr][1]
                        idx.append(self.off(vars_[j], lhs_lo[j], lo_c))
                        j += 1
                        jr += 1
                    elif vec(a):
                        # vector subscript: the index array's own element at this position
                        idx.append(self.subst_section(a, [vars_[j]], [lhs_lo[j]])[0])
                        j += 1
                    else:
                        idx.append(self.ex(a)[0])
                return self.elem_code(code, s, idx), self.tag_of(s)
            return self.ex(e)
        if k == 'call':
            f = e[1]
            if f[0] != 'name':
                return self.ex(e)  # e.g. a substring of an array element: scalar
            _secs = []
            self.sections(e, _secs)
            if not _secs:
                return self.ex(e)  # a scalar call (e.g. repeat(' ', 80)) in an elementwise expression
            if f[0] == 'name':
                nm = f[1]
                simple = ('abs', 'sqrt', 'exp', 'log', 'log10', 'sin', 'cos', 'tan', 'tanh', 'sinh', 'cosh', 'asin', 'acos', 'atan', 'erf', 'erfc')
                if nm in simple and len(e[2]) == 1:
                    ac, at = self.subst_section(e[2][0], vars_, lhs_lo)
                    return 'std::%s(%s)' % (nm, ac), at
                if nm in ('max', 'min') and len(e[2]) >= 2:
                    xs = [self.subst_section(a, vars_, lhs_lo) for a in e[2]]
                    return self.minmax_code(nm, xs)
                if nm == 'reshape' and len(e[2]) == 2 and e[2][1][0] == 'ctor' and self.sym('reshape') is None:
                    # reshape(src, [n1, n2, ...]) read elementwise: the result has the shape the loop runs over
                    # (the left side's), so the column-major linear position L of this element in the result is
                    # the position in src
                    shp = [self.ex(x)[0] for x in e[2][1][1]]
                    if len(shp) != len(vars_):
                        raise Unsupported('reshape to a shape of another rank than the expression')
                    lin = '(%s - (%s))' % (vars_[0], lhs_lo[0])
                    stride = ''
                    for j in range(1, len(shp)):
                        stride = (stride + ' * ' if stride else '') + '(%s)' % shp[j - 1]
                        lin += ' + (%s - (%s)) * %s' % (vars_[j], lhs_lo[j], stride)
                    src = e[2][0]
                    sref = self.sec_ref(src)
                    srd, _ss = self.range_dims(sref)
                    sv = []
                    rest = '(%s)' % lin
                    for j, (_d, slo, shi) in enumerate(srd):
                        n_ = '((%s) - (%s) + 1)' % (shi, slo)
                        if j < len(srd) - 1:
                            sv.append('(%s %% %s)' % (rest, n_))
                            rest = '(%s / %s)' % (rest, n_)
                        else:
                            sv.append(rest)
                    return self.subst_section(src, sv, ['0'] * len(sv))
                if nm == 'spread' and len(e[2]) == 3 and self.sym('spread') is None:
                    # spread(src, dim, n) read elementwise: src at the other loop indices
                    d_ = self.ex(e[2][1])[0]
                    if not re.match(r'^\d+$', d_):
                        raise Unsupported('spread along a non-constant dim')
                    d_ = int(d_) - 1
                    return self.subst_section(e[2][0], vars_[:d_] + vars_[d_ + 1:], lhs_lo[:d_] + lhs_lo[d_ + 1:])
                if nm in ('iand', 'ior', 'ieor') and len(e[2]) == 2:
                    (a, _), (b, _) = [self.subst_section(x, vars_, lhs_lo) for x in e[2]]
                    return '(%s %s %s)' % (a, {'iand': '&', 'ior': '|', 'ieor': '^'}[nm], b), 'i'
                if nm in ('real', 'dble', 'int', 'nint', 'merge', 'sign', 'mod'):
                    # elementwise forms of the scalar intrinsics: substitute and re-dispatch
                    return self.intrinsic_elem(nm, e[2], vars_, lhs_lo)
                if M.find_routine(nm, self.prefer()) is not None and M.find_routine(nm, self.prefer()).kind == 'function':
                    codes = [self.subst_section(a, vars_, lhs_lo)[0] for a in e[2]]
                    callee = M.find_routine(nm, self.prefer())
                    self.callees.append(nm)
                    return '%s(%s)' % (nm, ', '.join(codes)), self.tag_of(callee.rtype)
            raise Unsupported('elementwise call ' + str(e[1]))
        if k == 'bin':
            lc, lt = self.subst_section(e[2], vars_, lhs_lo)
            rc, rt = self.subst_section(e[3], vars_, lhs_lo)
            return self.bin_code(e[1], lc, lt, rc, rt)
        if k == 'paren':
            c, t = self.subst_section(e[1], vars_, lhs_lo)
            return '(' + c + ')', t
        if k == 'un':
            c, t = self.subst_section(e[2], vars_, lhs_lo)
            return ('(-%s)' % c if e[1] == '-' else '(!%s)' % c), (t if e[1] == '-' else 'l')
        return self.ex(e)

    @deco
    def intrinsic_elem(self, nm, args, vars_, lhs_lo):
        # temporarily substitute: build expression with a marker by evaluating args elementwise
        pos = [a for a in args if a[0] != 'kw']
        if nm in ('real', 'dble') :
            c, t = self.subst_section(pos[0], vars_, lhs_lo)
            kind = None
            for a in args:
                if a[0] == 'kw' and a[1] == 'kind':
                    kind = a[2]
            if len(pos) > 1:
                kind = pos[1]
            fl = (kind is not None and kind[0] == 'name' and kind[1] in FLOAT_KINDS)
            return 'static_cast<%s>(%s)' % ('float' if fl else 'double', c), ('f' if fl else 'r')
        raise Unsupported('elementwise ' + nm)

    @deco
    def emit_array_assign(self, lhs, rhs, ind):
        ref = self.sec_ref(lhs)
        rd, s = self.range_dims(ref)
        vars_ = [self.tmp('i') for _ in rd]
        lo_c = [lo for _, lo, _ in rd]
        hi_c = [hi for _, _, hi in rd]
        lc, _ = self.subst_section(lhs, vars_, lo_c)
        out = []
        pad = ind
        # x = reshape(y, shape): element order is column-major on both sides (no pad / order arguments)
        if rhs[0] == 'call' and rhs[1][0] == 'name' and rhs[1][1] == 'reshape' and self.sym('reshape') is None:
            if len(rhs[2]) != 2 or rhs[2][1][0] != 'ctor':
                raise Unsupported('reshape with pad/order or a non-constructor shape')
            src = rhs[2][0]
            sref = self.sec_ref(src)
            if sref is None:
                raise Unsupported('reshape of a non-array')
            srd, _ss = self.range_dims(sref)
            svars = [self.tmp('i') for _ in srd]
            slo = [lo for _, lo, _ in srd]
            shi = [hi for _, _, hi in srd]
            sc, st_ = self.subst_section(src, svars, slo)
            buf = self.tmp('rs')
            cnt = self.tmp('n')
            out.append(ind + '{ std::vector<%s> %s; int %s = 0;' % (ctype_tag(st_) if st_ in ('r', 'f', 'i') else 'double', buf, cnt))
            p2 = ind + '  '
            for j in range(len(srd) - 1, -1, -1):
                out.append(p2 + 'for (int %s = %s; %s <= %s; ++%s)' % (svars[j], slo[j], svars[j], shi[j], svars[j]))
                p2 += '  '
            out.append(p2 + '%s.push_back(%s);' % (buf, sc))
            p2 = ind + '  '
            for j in range(len(rd) - 1, -1, -1):
                out.append(p2 + 'for (int %s = %s; %s <= %s; ++%s)' % (vars_[j], lo_c[j], vars_[j], hi_c[j], vars_[j]))
                p2 += '  '
            out.append(p2 + '%s = %s[std::size_t(%s++)];' % (lc, buf, cnt))
            out.append(ind + '}')
            return out
        # array-valued intrinsics lbound/ubound(x) and constructors
        if rhs[0] == 'call' and rhs[1][0] == 'name' and rhs[1][1] in ('lbound', 'ubound', 'shape') and len(rhs[2]) == 1:
            r2 = self.arr_ref(rhs[2][0])
            if r2 is None:
                raise Unsupported(rhs[1][1] + ' of non-array')
            code2, s2, _a = r2
            fn = {'lbound': 'lb', 'ubound': 'ub', 'shape': 'size'}[rhs[1][1]]
            for j in range(len(rd) - 1, -1, -1):
                out.append(pad + 'for (int %s = %s; %s <= %s; ++%s)' % (vars_[j], lo_c[j], vars_[j], hi_c[j], vars_[j]))
                pad += '  '
            out.append(pad + '%s = %s.%s(%s - (%s) + 1);' % (lc, code2, fn, vars_[0], lo_c[0]))
            return out
        if (rhs[0] == 'bin' and rhs[1] in ('+', '-', '*', '/') and len(rd) == 1
                and (rhs[2][0] == 'ctor') != (rhs[3][0] == 'ctor')):
            # a(lo:hi) = [x1, x2, ...] * scalar (or the scalar first): the operator applied to each element
            left = rhs[2][0] == 'ctor'
            ct_, sc_ = (rhs[2], rhs[3]) if left else (rhs[3], rhs[2])
            scc = self.ex(sc_)[0]
            for n_, it in enumerate(ct_[1]):
                ic, it_t = self.ex(it)
                el = re.sub(r'\b%s\b' % re.escape(vars_[0]), '(%s + %d)' % (lo_c[0], n_), lc)
                out.append(ind + '%s = (%s %s %s);' % (el, ic if left else scc, rhs[1], scc if left else ic))
            return out
        if rhs[0] == 'ctor':
            # a(lo:hi) = [x1, x2, ...] or a(i, lo:hi) = [...]: one ranged subscript, element n at lo + n
            if len(rd) != 1:
                raise Unsupported('array constructor into a multi-dimensional section')
            items = rhs[1]
            for n_, it in enumerate(items):
                ic, it_t = self.ex(it)
                el = re.sub(r'\b%s\b' % re.escape(vars_[0]), '(%s + %d)' % (lo_c[0], n_), lc)
                out.append(ind + '%s = %s;' % (el, ic))
            return out
        rc, _ = self.subst_section(rhs, vars_, lo_c)
        for j in range(len(rd) - 1, -1, -1):
            out.append(pad + 'for (int %s = %s; %s <= %s; ++%s)' % (vars_[j], lo_c[j], vars_[j], hi_c[j], vars_[j]))
            pad += '  '
        out.append(pad + '%s = %s;' % (lc, rc))
        return out

    @deco
    def emit_assign(self, st, ind):
        lhs, rhs = st.lhs, st.rhs
        if st.ptr:
            return self.emit_ptr_assign(lhs, rhs, ind)
        if self.type_sec_ref(lhs) is not None:
            return self.emit_array_assign(lhs, rhs, ind)
        ref = self.arr_ref(lhs)
        if ref is not None and (ref[2] is None or any(a is not None and a[0] == 'range' for a in ref[2])):
            return self.emit_array_assign(lhs, rhs, ind)
        lc, lt = self.ex(lhs)
        if self.arr_ref(rhs) is not None and rhs[0] in ('name', 'comp'):
            # whole-structure copy
            rc, rt = self.ex(rhs)
            return [ind + '%s = %s;' % (lc, rc)]
        rc, rt = self.ex(rhs)
        return [ind + '%s = %s;' % (lc, rc)]

    @deco
    def emit_ptr_assign(self, lhs, rhs, ind):
        lc, ls = self.resolve(lhs)
        if rhs[0] == 'call' and rhs[1][0] == 'name' and rhs[1][1] == 'null':
            if ls.dims is not None:
                return [ind + '%s = std::remove_reference_t<decltype(%s)>{};' % (lc, lc)]
            return [ind + '%s = nullptr;' % lc]
        if ls.dims is not None:
            r = self.arr_ref(rhs)
            if r is None:
                raise Unsupported('pointer assignment of non-array')
            code, s, args = r
            if args is not None:
                return [ind + '%s = %s;' % (lc, self.section_view(r))]
            return [ind + '%s = %s.view();' % (lc, code)]
        # scalar pointer
        rc, rs = self.resolve(rhs)
        if rs.pointer and rs.dims is None:
            return [ind + '%s = %s;' % (lc, rc)]
        return [ind + '%s = &%s;' % (lc, rc)]

    @deco
    def section_view(self, ref):
        """V view (lower bounds 1) of an array section"""
        code, s, args = ref
        rd, _ = self.range_dims(ref)
        rk = len(rd)
        ct = M.ctype_of(s)
        idx = []
        for d, x in enumerate(args):
            if x is not None and x[0] == 'range':
                idx.append(self.ex(x[1])[0] if x[1] is not None else self.dim_lo(code, s, d))
            else:
                idx.append(self.ex(x)[0])
        ns = ['(%s) - (%s) + 1' % (hi, lo) for _, lo, hi in rd]
        parts = ', '.join('1, %s' % n for n in ns)
        if rk == 1:
            return 'V1<%s>{&%s(%s), 1, %s}' % (ct, code, ', '.join(idx), ns[0])
        return 'V%d<%s>{&%s(%s), %s}' % (rk, ct, code, ', '.join(idx), parts)

    @deco
    def array_ctor(self, s, dimexprs):
        t = M.ctype_of(s)
        rk = len(dimexprs)
        parts = []
        for i, d in enumerate(dimexprs):
            if d[0] == 'range':
                parts.append((self.ex(d[1])[0], self.ex(d[2])[0]))
            else:
                parts.append(('1', self.ex(d)[0]))
        flat = ', '.join('%s, %s' % p for p in parts)
        return 'A%d<%s>(%s)' % (rk, t, flat)

    @deco
    def emit_allocate(self, st, ind):
        out = []
        for it in st.items:
            if re.match(r'^(stat|errmsg|source|mold)\s*=', it):
                continue
            e = parse_expr(it)
            if e[0] != 'call':
                raise Unsupported('allocate of scalar')
            code, s = self.resolve(e[1])
            if s.dims is None:
                raise Unsupported('allocate of non-allocatable-array')
            if s.pointer:
                # ALLOCATE of a pointer: a new array the pointer (a view) refers to; never freed
                out.append(ind + '%s = palloc(%s);' % (code, self.array_ctor(s, list(e[2]))))
                continue
            out.append(ind + '%s = %s;' % (code, self.array_ctor(s, list(e[2]))))
        return out

    @deco
    def emit_deallocate(self, st, ind):
        out = []
        for it in st.items:
            if re.match(r'^(stat|errmsg)\s*=', it):
                continue
            e = parse_expr(it)
            code, s = self.resolve(e)
            if s.dims is None:
                continue
            out.append(ind + '%s = decltype(%s)();' % (code, code))
        return out

    # ------------------------------------------------------------------ expressions
    @deco
    def bin_code(self, op, lc, lt, rc, rt):
        if op == '**':
            if rt == 'i':
                if lt == 'i':
                    return 'int(fipow(double(%s), %s))' % (lc, rc), 'i'
                return 'fipow(%s, %s)' % (lc, rc), lt
            if lt == 'f' and rt == 'f':
                return 'frpow(%s, %s)' % (lc, rc), 'f'
            lcc = 'double(%s)' % lc if lt != 'r' else lc
            rcc = 'double(%s)' % rc if rt != 'r' else rc
            return 'frpow(%s, %s)' % (lcc, rcc), 'r'
        if op in ('+', '-', '*', '/'):
            return '(%s %s %s)' % (lc, op, rc), arith_tag(lt, rt)
        if op in ('==', '!=') and (lt == 'c' or rt == 'c'):
            return '(%sfstreq(std::string(%s), std::string(%s)))' % ('!' if op == '!=' else '', lc, rc), 'l'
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
        raise Unsupported('binary op ' + op)

    @deco
    def ex(self, e):
        k = e[0]
        if k == 'num':
            v = e[1]
            if re.match(r'^\d+(_\w+)?$', v):
                return v.split('_')[0], 'i'
            return M.lit_real(v), M.lit_tag(v)
        if k == 'lit':
            return ('true' if e[1].startswith('.true') else 'false'), 'l'
        if k == 'str':
            return '"' + e[1][1:-1].replace('"', '\\"') + '"', 'c'
        if k == 'paren':
            c, t = self.ex(e[1])
            return '(' + c + ')', t
        if k in ('name', 'comp'):
            code, s = self.resolve(e)
            if s.ftype == 'type':
                if s.pointer and s.dims is None:
                    return '(*%s)' % code, 't'
                return code, 't'
            if s.pointer and s.dims is None and s.ftype != 'character' and not getattr(s, 'comp', False):
                return '(*%s)' % code, self.tag_of(s)
            return code, self.tag_of(s)
        if k == 'un':
            c, t = self.ex(e[2])
            if e[1] == '-':
                return '(-%s)' % c, t
            return '(!%s)' % c, 'l'
        if k == 'bin':
            lc, lt = self.ex(e[2])
            rc, rt = self.ex(e[3])
            return self.bin_code(e[1], lc, lt, rc, rt)
        if k == 'call':
            return self.ex_call(e)
        raise Unsupported('expr ' + str(e[0]))

    @deco
    def ex_call(self, e):
        f = e[1]
        args = e[2]
        if f[0] != 'name':
            code, s = self.resolve(e)
            if s.ftype == 'type':
                return code, 't'
            return code, self.tag_of(s)
        n = f[1]
        s = self.sym(n)
        if s is not None and s.dims is None and s.ftype == 'character':
            return self.resolve(e)[0], 'c'  # substring of a scalar
        if s is not None and s.dims is not None:
            code, es = self.resolve(e)
            if es.ftype == 'type':
                return code, 't'
            return code, self.tag_of(es)
        r = self.intrinsic(n, args)
        if r is not None:
            return r
        callee = M.find_routine(n, self.prefer())
        def _is_type(t):
            try:
                M.type_info(t)
                return True
            except Unsupported:
                return False
        if callee is None and _is_type(n):
            # structure constructor T(c1, c2, ...): components in declaration order
            comps = M.type_comps(n)
            if len(args) != len(comps) or any(a[0] == 'kw' for a in args):
                raise Unsupported('structure constructor %s with keywords or defaults' % n)
            self.need_type(n)
            vals = []
            for c, a in zip(comps, args):
                if a[0] == 'ctor':
                    # a rank-1 array component given by an array constructor
                    if c.dims is None or len(c.dims) != 1:
                        raise Unsupported('array constructor for a component that is not rank 1')
                    els = [self.ex(x)[0] for x in a[1]]
                    if c.ftype == 'character':
                        els = ['std::string(%s)' % x for x in els]
                    vals.append('a1_of<%s>({%s})' % (M.ctype_of(elem_sym(c)), ', '.join(els)))
                    continue
                code = self.ex(a)[0]
                vals.append('std::string(%s)' % code if c.ftype == 'character' else code)
            return '%s{%s}' % (n, ', '.join(vals)), 't'
        if callee is None or callee.kind != 'function':
            raise Unsupported('unknown function ' + n)
        self.callees.append(n)
        rt = callee.rtype
        return '%s(%s)' % (n, self.call_args(callee, args)), self.tag_of(rt)

    @deco
    def minmax_code(self, n, xs):
        tags = [t for _, t in xs]
        if all(t == 'i' for t in tags):
            code = xs[0][0]
            for c, t in xs[1:]:
                code = 'std::%s<int>(%s, %s)' % (n, code, c)
            return code, 'i'
        tgt = 'r' if 'r' in tags else 'f'
        ct = ctype_tag(tgt)
        cs = []
        for c, t in xs:
            cs.append(c if t == tgt else 'static_cast<%s>(%s)' % (ct, c))
        code = cs[0]
        for c in cs[1:]:
            code = 'f%s2(%s, %s)' % (n, code, c)
        return code, tgt

    @deco
    def size_like(self, n, args):
        """size / lbound / ubound / allocated / associated of array designators"""
        pos = [a for a in args if a[0] != 'kw']
        kwd = [a[2] for a in args if a[0] == 'kw' and a[1] == 'dim']
        if kwd and len(pos) == 1:
            pos = pos + kwd
        r = self.arr_ref(pos[0])
        if r is None:
            raise Unsupported(n + ' of non-array')
        code, s, a = r
        if a is not None and any(x is not None and x[0] == 'range' for x in a):
            rd, _ = self.range_dims(r)
            if n == 'size' and len(pos) == 1 and len(rd) == 1:
                return '(%s - (%s) + 1)' % (rd[0][2], rd[0][1]), 'i'
            raise Unsupported(n + ' of a section')
        if len(pos) > 1:
            d = self.ex(pos[1])[0]
            if re.match(r'^\d+$', d):
                di = int(d) - 1
                if n == 'lbound':
                    return self.dim_lo(code, s, di), 'i'
                if n == 'ubound':
                    return self.dim_hi(code, s, di), 'i'
                if all(dd[2] == 'e' for dd in s.dims) and not getattr(s, 'is_comp', False):
                    return '((%s) - (%s) + 1)' % (self.dim_hi(code, s, di), self.dim_lo(code, s, di)), 'i'
            fn = {'lbound': 'lb', 'ubound': 'ub', 'size': 'size'}[n]
            return '%s.%s(%s)' % (code, fn, d), 'i'
        if n == 'size':
            if all(dd[2] == 'e' for dd in s.dims) and not getattr(s, 'is_comp', False):
                parts = ['((%s) - (%s) + 1)' % (self.dim_hi(code, s, i), self.dim_lo(code, s, i)) for i in range(len(s.dims))]
                return '(' + ' * '.join(parts) + ')', 'i'
            return '%s.size()' % code, 'i'
        raise Unsupported(n + ' without dim')

    @deco
    def intrinsic(self, n, args):
        pos = [a for a in args if a[0] != 'kw']
        kw = {a[1]: a[2] for a in args if a[0] == 'kw'}
        A = lambda: [self.ex(a) for a in pos]
        if n == 'abs':
            (c, t), = A()
            return 'std::abs(%s)' % c, t
        if n in ('sqrt', 'exp', 'log', 'log10', 'sin', 'cos', 'tan', 'asin', 'acos', 'atan', 'sinh', 'cosh', 'tanh', 'erf', 'erfc'):
            (c, t), = A()
            return 'std::%s(%s)' % (n, c), ('f' if t == 'f' else 'r')
        if n == 'atan2':
            (a, ta), (b, tb) = A()
            t = arith_tag(ta, tb)
            if ta != t:
                a = 'static_cast<%s>(%s)' % (ctype_tag(t), a)
            if tb != t:
                b = 'static_cast<%s>(%s)' % (ctype_tag(t), b)
            return 'std::atan2(%s, %s)' % (a, b), t
        if n in ('amin1', 'amax1', 'min0', 'max0'):
            n = n[1:4] if n.startswith('a') else n[:3]
        if n in ('max', 'min'):
            return self.minmax_code(n, A())
        if n in ('real', 'dble', 'float'):
            kind = kw.get('kind')
            if len(pos) > 1:
                kind = pos[1]
            c, t = self.ex(pos[0])
            fl = (kind is not None and kind[0] == 'name' and kind[1] in FLOAT_KINDS)
            if n == 'dble':
                fl = False
            return 'static_cast<%s>(%s)' % ('float' if fl else 'double', c), ('f' if fl else 'r')
        if n == 'int':
            c, t = self.ex(pos[0])
            return 'static_cast<int>(%s)' % c, 'i'
        if n == 'nint':
            c, t = self.ex(pos[0])
            return 'fnint(%s)' % c, 'i'
        if n == 'floor':
            c, t = self.ex(pos[0])
            return 'static_cast<int>(std::floor(%s))' % c, 'i'
        if n == 'ceiling':
            c, t = self.ex(pos[0])
            return 'static_cast<int>(std::ceil(%s))' % c, 'i'
        if n in ('minloc', 'maxloc') and len(pos) == 1 and (not kw or set(kw) == {'dim'}):
            # rank-1 minloc/maxloc (dim=1 or none, assigned to a scalar): first position of the extreme, from 1
            secs = []
            self.sections(pos[0], secs)
            if not secs:
                raise Unsupported(n + ' of a non-array')
            rd, _s = self.range_dims(self.sec_ref(secs[0]))
            if len(rd) != 1:
                raise Unsupported(n + ' of rank > 1')
            v = self.tmp('i')
            lo, hi = rd[0][1], rd[0][2]
            el, et = self.subst_section(pos[0], [v], [lo])
            ct = ctype_tag(et) if et in ('r', 'f', 'i') else 'double'
            op = '<' if n == 'minloc' else '>'
            return ('([&]() { int _b = 0; %s _bv{}; for (int %s = %s; %s <= %s; ++%s) { const %s _x = %s; '
                    'if (_b == 0 || _x %s _bv) { _b = %s - (%s) + 1; _bv = _x; } } return _b; }())'
                    % (ct, v, lo, v, hi, v, ct, el, op, v, lo)), 'i'
        if n in ('iand', 'ior', 'ieor'):
            (a, ta), (b, tb) = A()
            return '(%s %s %s)' % (a, {'iand': '&', 'ior': '|', 'ieor': '^'}[n], b), 'i'
        if n == 'btest':
            (a, ta), (b, tb) = A()
            return '(((%s) >> (%s)) & 1) != 0' % (a, b), 'l'
        if n == 'mod':
            (a, ta), (b, tb) = A()
            if ta == 'i' and tb == 'i':
                return '(%s %% %s)' % (a, b), 'i'
            t = arith_tag(ta, tb)
            if ta != t:
                a = 'static_cast<%s>(%s)' % (ctype_tag(t), a)
            if tb != t:
                b = 'static_cast<%s>(%s)' % (ctype_tag(t), b)
            return 'std::fmod(%s, %s)' % (a, b), t
        if n == 'sign':
            (a, ta), (b, tb) = A()
            if ta == 'i':
                return 'fsign(%s, %s)' % (a, b), 'i'
            t = arith_tag(ta, tb)
            if ta != t:
                a = 'static_cast<%s>(%s)' % (ctype_tag(t), a)
            if tb != t:
                b = 'static_cast<%s>(%s)' % (ctype_tag(t), b)
            return 'fsign(%s, %s)' % (a, b), t
        if n in ('epsilon', 'tiny', 'huge'):
            c, t = self.ex(pos[0])
            ct = 'float' if t == 'f' else ('int' if t == 'i' else 'double')
            fn = {'epsilon': 'epsilon', 'tiny': 'min', 'huge': 'max'}[n]
            return 'std::numeric_limits<%s>::%s()' % (ct, fn), ('f' if t == 'f' else ('i' if t == 'i' else 'r'))
        if n == 'associated':
            a0 = pos[0]
            if a0[0] == 'name' and self.sym(a0[1]) is not None and self.sym(a0[1]).optional and self.sym(a0[1]).dummy:
                return ('(%s_p == nullptr)' if len(pos) == 2 else '(%s_p != nullptr)') % mangle(a0[1]), 'l'
            code, s = self.resolve(a0)
            if s.dims is not None:
                if len(pos) == 2 and pos[1][0] == 'name' and pos[1][1] == 'empty_real_data':
                    return '(%s.p == nullptr)' % code, 'l'   # absent optional field: points at empty_real_data
                return '(%s.p != nullptr)' % code, 'l'
            return '(%s != nullptr)' % code, 'l'
        if n == 'allocated':
            code, s = self.resolve(pos[0])
            return '%s.allocated()' % code, 'l'
        if n == 'present':
            return '(%s_p != nullptr)' % mangle(pos[0][1]), 'l'
        if n == 'merge':
            (a, ta), (b, tb), (m, tm) = A()
            t = arith_tag(ta, tb) if ta != 'l' and ta != 't' else ta
            if t in ('r', 'f', 'i') and ta != t:
                a = 'static_cast<%s>(%s)' % (ctype_tag(t), a)
            if t in ('r', 'f', 'i') and tb != t:
                b = 'static_cast<%s>(%s)' % (ctype_tag(t), b)
            return '(%s ? %s : %s)' % (m, a, b), t
        if n in ('size', 'lbound', 'ubound'):
            return self.size_like(n, args)
        if n == 'adjustl':
            c, t = self.ex(pos[0])
            return 'fadjustl(std::string(%s))' % c, 'c'
        if n == 'repeat' and len(pos) == 2 and self.sym('repeat') is None:
            c = self.ex(pos[0])[0]
            return '[&]() { std::string _r, _s(%s); for (int _k = 0; _k < (%s); ++_k) _r += _s; return _r; }()' % (c, self.ex(pos[1])[0]), 'c'
        if n == 'len' and len(pos) == 1 and self.sym('len') is None:
            # LEN of a string: the port's strings carry no blank padding, so this is its stored length
            return 'int(std::string(%s).size())' % self.ex(pos[0])[0], 'i'
        if n == 'index' and len(args) == 2 and all(a[0] != 'kw' for a in args):
            return 'findex(std::string(%s), std::string(%s))' % (self.ex(args[0])[0], self.ex(args[1])[0]), 'i'
        if n == 'trim':
            c, t = self.ex(pos[0])
            return 'ftrim(std::string(%s))' % c, 'c'
        if n == 'len_trim':
            c, t = self.ex(pos[0])
            return 'static_cast<int>(ftrim(std::string(%s)).size())' % c, 'i'
        if n == 'new_line':
            return 'std::string(1, \'\\n\')', 'c'
        if n in ('any', 'all'):
            secs = []
            self.sections(pos[0], secs)
            if not secs:
                raise Unsupported(n + ' without arrays')
            rd, s0 = self.range_dims(self.sec_ref(secs[0]))
            vars_ = [self.tmp('i') for _ in rd]
            lo_c = [lo for _, lo, _ in rd]
            hi_c = [hi for _, _, hi in rd]
            cond, _ = self.subst_section(pos[0], vars_, lo_c)
            loops = ''.join('for (int %s = %s; %s <= %s; ++%s) ' % (vars_[j], lo_c[j], vars_[j], hi_c[j], vars_[j]) for j in range(len(rd)))
            if n == 'any':
                return '[&]() { %sif (%s) return true; return false; }()' % (loops, cond), 'l'
            return '[&]() { %sif (!(%s)) return false; return true; }()' % (loops, cond), 'l'
        if n in ('sum', 'maxval', 'minval', 'count'):
            secs = []
            self.sections(pos[0], secs)
            if not secs:
                raise Unsupported(n + ' without arrays')
            rd, s0 = self.range_dims(self.sec_ref(secs[0]))
            vars_ = [self.tmp('i') for _ in rd]
            lo_c = [lo for _, lo, _ in rd]
            hi_c = [hi for _, _, hi in rd]
            elem, et = self.subst_section(pos[0], vars_, lo_c)
            loops = ''.join('for (int %s = %s; %s <= %s; ++%s) ' % (vars_[j], lo_c[j], vars_[j], hi_c[j], vars_[j]) for j in range(len(rd)))
            acc = self.tmp('sum')
            ct = ctype_tag(et) if et in ('r', 'f', 'i') else 'int'
            if n == 'count':
                return '[&]() { int %s = 0; %s if (%s) ++%s; return %s; }()' % (acc, loops, elem, acc, acc), 'i'
            if n == 'sum':
                return '[&]() { %s %s = 0; %s %s += (%s); return %s; }()' % (ct, acc, loops, acc, elem, acc), et
            if n == 'maxval':
                init = ('-std::numeric_limits<%s>::infinity()' % ct) if et != 'i' else '-std::numeric_limits<int>::max()'
                return '[&]() { %s %s = %s; %s %s = %s(%s, (%s)); return %s; }()' % (ct, acc, init, loops, acc, ('std::max<int>' if et == 'i' else 'fmax2'), acc, elem, acc), et
            init = ('std::numeric_limits<%s>::infinity()' % ct) if et != 'i' else 'std::numeric_limits<int>::max()'
            return '[&]() { %s %s = %s; %s %s = %s(%s, (%s)); return %s; }()' % (ct, acc, init, loops, acc, ('std::min<int>' if et == 'i' else 'fmin2'), acc, elem, acc), et
        if n in ('shape', 'transfer', 'dot_product', 'matmul', 'product', 'maxloc', 'minloc', 'reshape', 'spread', 'pack', 'index', 'scan', 'verify'):
            raise Unsupported('intrinsic ' + n)
        return None

    # ------------------------------------------------------------------ calls
    @deco
    def actual(self, ds, a, callee):
        if ds.optional and a[0] == 'name':
            s_a = self.sym(a[1])
            if s_a is not None and s_a.dummy and s_a.optional and (s_a.dims is not None) == (ds.dims is not None) \
                    and s_a.dims is not None and any(d[2] == 'a' for d in s_a.dims) == any(d[2] == 'a' for d in ds.dims):
                return mangle(a[1]) + '_p'  # an optional dummy passed on: absent stays absent
        if ds.dims is not None and any(d[2] == 'a' for d in ds.dims):
            r = self.arr_ref(a)
            if r is None:
                raise Unsupported('scalar actual for assumed-shape dummy')
            code, s, args = r
            if args is not None:
                if ds.alloc or ds.pointer:
                    raise Unsupported('section actual for allocatable/pointer dummy')
                v = self.section_view(r) if self.sect_contig(r) else self.pack_section(r, ds.intent, True)
            elif ds.alloc or ds.pointer:
                if ds.optional:
                    if a[0] == 'name':
                        s_a = self.sym(a[1])
                        if s_a is not None and s_a.dummy and s_a.optional:
                            return mangle(a[1]) + '_p'  # pass absence through
                    return '&' + code
                return code
            else:
                v = code + '.view()'
            return 'cm_tmp(%s)' % v if ds.optional else v
        if ds.ftype == 'type':
            if ds.dims is not None:
                return self.array_actual(a, ds)
            code, s = self.resolve(a)
            if ds.optional:
                return '&' + code if not code.startswith('(*') else code[2:-1]
            if s.pointer and s.dims is None:
                return '(*%s)' % code
            return code
        if ds.ftype == 'character' and ds.dims is not None and all(d[2] == 'e' for d in ds.dims):
            return self.array_actual(a, ds)
        if ds.ftype == 'character':
            if ds.optional and ds.dims is None:
                c = self.ex(a)[0]
                return '&' + c if a[0] in ('name', 'comp') and self.is_lvalue(a) else 'cm_tmp(std::string(%s))' % c
            return 'std::string(%s)' % self.ex(a)[0]
        if ds.dims is not None:
            return self.array_actual(a, ds)
        if a[0] == 'name' and self.sym(a[1]) is None and M.find_routine(a[1], self.prefer()) is not None \
                and ds.ftype == 'integer' and ds.optional:
            return '&uk_procedure_token  /* procedure %s */' % a[1]
        if ds.pointer and ds.dims is None:
            # scalar pointer dummy: the actual pointer, or the address of a target
            if a[0] == 'name':
                s_a = self.sym(a[1])
                if s_a is not None and s_a.pointer and s_a.dims is None:
                    return mangle(a[1])
            return '&' + self.resolve(a)[0]
        c, t = self.ex(a)
        if ds.optional and ds.ftype == 'logical' and ds.intent == 'in' and not c.startswith('(*'):
            return 'cm_tmp(lg(%s))' % c  # (mirror logicals may be bool)
        if ds.optional:
            if c.startswith('(*'):
                return c[2:-1]
            if a[0] in ('name', 'comp', 'call') and self.is_lvalue(a):
                return '&' + c
            return 'cm_tmp(%s)' % c
        # a reference dummy (no intent, or intent(out/inout)) given a constant or an expression: a temporary
        # that lives to the end of the call statement (Fortran passes a temporary copy too)
        if ds.intent != 'in' and not ds.param and not (a[0] in ('name', 'comp', 'call') and self.is_lvalue(a)):
            return '(*cm_tmp(%s))' % c
        return c

    @deco
    def is_lvalue(self, a):
        try:
            return not self.resolve(a)[1].param
        except Unsupported:
            return False

    @deco
    def sect_contig(self, r):
        """True when the section r = (code, sym, args) occupies consecutive memory (Fortran then passes its address):
        whole-extent ranges in the leading dimensions, then one range of unit stride, then scalar subscripts only.
        (A range spelled with the declared bounds of an explicit-shape dimension counts as whole.)"""
        code, s, args = r
        if args is None:
            return True
        rng = [i for i, x in enumerate(args) if x is not None and x[0] == 'range']
        for i, x in enumerate(args):
            if i not in rng:
                secs = []
                self.sections(x, secs)
                if secs:
                    raise Unsupported('vector subscript in an actual argument')
        if not rng:
            return True
        if any(len(args[i]) > 3 and args[i][3] is not None for i in rng):
            return False
        if rng[0] > 0:
            return False  # a scalar subscript before the first range: stride > 1
        for i in range(rng[0], rng[-1] + 1):
            if i not in rng:
                return False  # a scalar subscript between ranges
        for i in rng[:-1]:
            x = args[i]
            if x[1] is None and x[2] is None:
                continue
            dd = s.dims[i] if i < len(s.dims) else None
            if dd is not None and dd[2] == 'e' and x[2] == dd[1] and (x[1] == dd[0] or (dd[0] is None and x[1] == ('num', '1'))):
                continue
            return False
        return True

    @deco
    def pack_section(self, r, intent, want_view):
        """Fortran passes a contiguous copy of a non-contiguous section to a dummy array (copy-in, and copy-out unless
        intent(in)): declare the copy before the statement (self.cpre) and write it back after (self.cpost); returns the
        copy as a view (assumed-shape dummy) or as its address (explicit-shape / assumed-size dummy)."""
        if not getattr(self, 'in_stmt', 0):
            raise Unsupported('non-contiguous section actual outside a statement')
        code, s, args = r
        if s.ftype not in ('real', 'integer', 'logical'):
            raise Unsupported('non-contiguous section actual of type ' + str(s.ftype))
        ct = M.ctype_of(s)
        self.sectn = getattr(self, 'sectn', 0) + 1  # own counter: the other temporaries keep their numbers
        tn = '_c%d' % self.sectn
        pre, idx, dims = [], [], []
        k = 0
        for d, x in enumerate(args):
            if x is not None and x[0] == 'range':
                k += 1
                lo = self.ex(x[1])[0] if x[1] is not None else self.dim_lo(code, s, d)
                hi = self.ex(x[2])[0] if x[2] is not None else self.dim_hi(code, s, d)
                st = self.ex(x[3])[0] if len(x) > 3 and x[3] is not None else None
                if st is not None and (x[1] is None or x[2] is None):
                    raise Unsupported('strided section with a missing bound')
                pre.append('const int %sl%d = %s;' % (tn, k, lo))
                if st is None:
                    pre.append('const int %sn%d = fext(%sl%d, %s);' % (tn, k, tn, k, hi))
                    idx.append('%sl%d + %sk%d' % (tn, k, tn, k))
                else:
                    pre.append('const int %ss%d = %s;' % (tn, k, st))
                    pre.append('const int %sn%d = std::max(0, ((%s) - %sl%d + %ss%d) / %ss%d);' % (tn, k, hi, tn, k, tn, k, tn, k))
                    idx.append('%sl%d + %sk%d * %ss%d' % (tn, k, tn, k, tn, k))
                dims.append(k)
            else:
                idx.append(self.ex(x)[0])
        rk = len(dims)
        if rk < 1 or rk > 4:
            raise Unsupported('section temporary of rank %d' % rk)
        pre.append('A%d<%s> %s(%s);' % (rk, ct, tn, ', '.join('1, %sn%d' % (tn, j) for j in dims)))
        loops = ''.join('for (int %sk%d = 0; %sk%d < %sn%d; ++%sk%d) ' % (tn, j, tn, j, tn, j, tn, j) for j in reversed(dims))
        tmp_el = '%s(%s)' % (tn, ', '.join('%sk%d + 1' % (tn, j) for j in dims))
        el = '%s(%s)' % (code, ', '.join(idx))
        pre.append('%s%s = %s;  // copy-in' % (loops, tmp_el, el))
        self.cpre.extend(pre)
        if intent != 'in':
            self.cpost.append('%s%s = %s;  // copy-out' % (loops, el, tmp_el))
        return '%s.view()' % tn if want_view else '%s.v.data()' % tn

    @deco
    def array_actual(self, a, ds=None):
        # a name of an optional dummy array passes through as the raw pointer
        if a[0] == 'name':
            s = self.sym(a[1])
            if s is not None and s.dims is not None and s.optional and s.dummy:
                return mangle(a[1]) + '_p'
        if a[0] == 'ctor':
            raise Unsupported('array constructor actual')
        r = self.arr_ref(a)
        if r is None and a[0] in ('bin', 'un', 'paren', 'call'):
            secs = []
            self.sections(a, secs)
            if secs:
                # an array expression: a temporary that lives to the end of the call statement
                rd, _s0 = self.range_dims(self.sec_ref(secs[0]))
                vars_ = [self.tmp('i') for _ in rd]
                lo_c = [lo for _, lo, _ in rd]
                hi_c = [hi for _, _, hi in rd]
                el, et = self.subst_section(a, vars_, lo_c)
                ct = ctype_tag(et) if et in ('r', 'f', 'i') else 'double'
                loops = ''.join('for (int %s = %s; %s <= %s; ++%s) ' % (vars_[j], lo_c[j], vars_[j], hi_c[j], vars_[j])
                                for j in range(len(rd) - 1, -1, -1))
                return '([&]() { std::vector<%s> _v; %s_v.push_back(%s); return _v; }()).data()' % (ct, loops, el)
        if r is None:
            # scalar (or element) passed to an array dummy: its address
            code, s = self.resolve(a)
            return '&' + code
        code, s, args = r
        if args is None:
            return 'ptr(%s)' % code
        if not any(x is not None and x[0] == 'range' for x in args):
            return '&%s(%s)' % (code, ', '.join(self.ex(x)[0] for x in args))
        if not self.sect_contig(r):
            return self.pack_section(r, ds.intent if ds is not None else None, False)
        idx = []
        for d, x in enumerate(args):
            if x is not None and x[0] == 'range':
                idx.append(self.ex(x[1])[0] if x[1] is not None else self.dim_lo(code, s, d))
            else:
                idx.append(self.ex(x)[0])
        return '&%s(%s)' % (code, ', '.join(idx))

    @deco
    def emit_stmt_kind(self, st, ind):
        raise Unsupported('statement kind ' + st.kind)


# ---------------------------------------------------------------------------------------------- struct headers
def write_types(M, path):
    """types.hpp: C++ structs for every derived type the generated code needs (and the types they contain)."""
    mangle = M.mangle
    order = []
    seen = set()

    def visit(t):
        if t in seen:
            return
        seen.add(t)
        comps, mod, p = M.type_info(t)
        for c in comps:
            if c.ftype == 'type' and not c.pointer:
                visit(c.tname)
        order.append(t)

    # transitive closure of needed types (pointer components may refer to types not yet seen)
    todo = list(M.TYPES_NEEDED)
    allt = set()
    while todo:
        t = todo.pop()
        if t in allt:
            continue
        allt.add(t)
        comps, mod, p = M.type_info(t)
        for c in comps:
            if c.ftype == 'type':
                todo.append(c.tname)
    for t in sorted(allt):
        visit(t)
    out = ['// Derived types of the CoMorph port (generated by ukca/f2c/f2c.py from the Fortran type definitions).',
           '#pragma once', '', '#include <string>', '', '#include "physics/um/farray.hpp"', '#include "physics/um/f2c_rt.hpp"', '',
           'namespace lfric::physics::uk {', '']
    # forward declarations (pointer components may point to types defined later)
    for t in order:
        out.append('struct %s;' % t)
    out.append('')
    for t in order:
        comps, mod, p = M.type_info(t)
        out.append('struct %s {' % t)
        for c in comps:
            nm = mangle(c.name)
            if c.ftype == 'type':
                ct = c.tname
            elif c.ftype == 'character':
                ct = 'std::string'
            else:
                ct = c.ctype()
            if c.dims is None:
                if c.ftype == 'type':
                    out.append('  %s%s %s%s;' % (ct, '*' if c.pointer else '', nm, ' = nullptr' if c.pointer else ''))
                elif c.pointer:
                    out.append('  %s* %s = nullptr;' % (ct, nm))
                else:
                    init = None
                    if c.init:
                        try:
                            e = subst_params(M, M.parse_expr(c.init), mod)
                            init = const_code(M, e)
                        except M.Unsupported:
                            init = None
                            print('NOTE: initialiser of %s%%%s not translated: %s' % (t, c.name, c.init))
                    if init is None:
                        if c.ftype == 'logical':
                            init = '1'
                        elif c.ftype == 'character':
                            init = None
                        else:
                            init = 'uninit_value<%s>()' % ct
                    out.append('  %s %s%s;' % ('lg' if ct == 'lg' else ct, nm, (' = ' + init) if init is not None else ''))
            else:
                rk = len(c.dims)
                if any(d[2] != 'a' for d in c.dims):
                    # explicit-shape component: only parameter-sized (constant) dims occur
                    parts = []
                    try:
                        for d in c.dims:
                            lo = '1' if d[0] is None else const_code(M, subst_params(M, d[0], mod))
                            parts.append('%s, %s' % (lo, const_code(M, subst_params(M, d[1], mod))))
                        out.append('  A%d<%s> %s = A%d<%s>(%s);' % (rk, ct, nm, rk, ct, ', '.join(parts)))
                    except M.Unsupported:
                        if nm == 'subregion_diags':
                            out.append('  A1<%s> subregion_diags = A1<%s>(1, 4);  // hand: n_regions' % (ct, ct))
                            continue
                        out.append('  A%d<%s> %s;  // explicit-shape component: size not translated (unsupported)' % (rk, ct, nm))
                elif rk > 5:
                    out.append('  std::nullptr_t %s{};  // rank-%d component not supported' % (nm, rk))
                elif c.pointer:
                    out.append('  V%d<%s> %s;' % (rk, ct, nm))
                else:
                    out.append('  A%d<%s> %s;' % (rk, ct, nm))
        out.append('};')
        out.append('')
    out.append('}  // namespace lfric::physics::uk')
    with open(path, 'w') as f:
        f.write('\n'.join(out) + '\n')


def ex_const(M, e):
    if e[0] == 'num' and re.match(r'^\d+(_\w+)?$', e[1]):
        return e[1].split('_')[0]
    raise M.Unsupported('non-constant dimension in a type')


UM_MODULES_DIR = None


_MIRROR_VEC = {}


def mirror_vector(M, modname, name):
    """the hand mirror of module modname (or of the module it takes name from) declares name a std::vector"""
    key = (modname, name)
    if key not in _MIRROR_VEC:
        r = M.module_sym(modname, name)
        dm = r[1] if r else modname
        h = um_module_header(M, dm)
        ok = False
        if h:
            for ln in open(h):
                if 'std::vector<' in ln and re.search(r'\b%s\b\s*(\(|;|,|\{|=)' % re.escape(M.mangle(name)), ln.split('//')[0]):
                    ok = True
        _MIRROR_VEC[key] = ok
    return _MIRROR_VEC[key]


def um_module_header(M, m):
    import os
    for d in ('jules/modules', 'um/modules'):  # the JULES mirrors first (same namespaces)
        p = os.path.join(M.ROOT, 'port/src/physics', d, m + '.hpp')
        if os.path.exists(p):
            return p
    for d in ('jules/modules', 'um/modules'):  # (a mirror kept under <module>_mod.hpp, in the module's namespace)
        p = os.path.join(M.ROOT, 'port/src/physics', d, m + '_mod.hpp')
        if os.path.exists(p) and ('namespace lfric::physics::%s {' % m) in open(p).read():
            return p
    return None


def module_decl(M, g, s):
    """C++ declaration for a module variable (inside its module's namespace); g: Gen with the module's scope"""
    mangle = M.mangle
    ct = M.ctype_of(s)
    nm = mangle(s.name)
    if s.ftype == 'type':
        g.need_type(s.tname)
        if s.dims is None:
            if s.pointer:
                return 'inline %s* %s = nullptr;' % (ct, nm)
            return 'inline %s %s;' % (ct, nm)
    if s.ftype == 'character':
        if s.dims is None:
            if s.init:
                return 'inline %s std::string %s = %s;' % ('const' if s.param else '', nm, g.ex(M.parse_expr(s.init))[0])
            return 'inline std::string %s;' % nm
        if s.pointer:
            return 'inline V%d<std::string> %s;' % (len(s.dims), nm)
        if s.alloc:
            return 'inline A%d<std::string> %s;' % (len(s.dims), nm)
        if s.init and len(s.dims) == 1:
            e = M.parse_expr(s.init)
            if e[0] == 'ctor':
                lo = g.ex(s.dims[0][0])[0] if s.dims[0][0] is not None else '1'
                items = ', '.join('std::string(%s)' % g.ex(x)[0] for x in e[1])
                return 'inline A1<std::string> %s = mk1<std::string>(%s, {%s});' % (nm, lo, items)
        if all(d[2] == 'e' for d in s.dims):
            parts = ', '.join('%s, %s' % (g.ex(d[0])[0] if d[0] is not None else '1', g.ex(d[1])[0]) for d in s.dims)
            init = g.ex(M.parse_expr(s.init))[0] if s.init else ''
            return 'inline A%d<std::string> %s(%s, std::string(%s));' % (len(s.dims), nm, parts, init)
        raise M.Unsupported('character array ' + s.name)
    if s.dims is None and s.pointer:
        return 'inline %s* %s = nullptr;' % ('bool' if ct == 'lg' else ct, nm)
    if s.dims is None:
        if s.param:
            return 'inline constexpr %s %s = %s;' % ('bool' if ct == 'lg' else ct, nm, g.ex(M.parse_expr(s.init))[0])
        if s.init:
            return 'inline %s %s = %s;' % ('bool' if ct == 'lg' else ct, nm, g.ex(M.parse_expr(s.init))[0])
        if s.ftype == 'logical':
            return 'inline bool %s = false;' % nm
        return 'inline %s %s = 0;' % (ct, nm)
    rk = len(s.dims)
    if rk > 5:
        return '// rank-%d module array %s not supported' % (rk, nm)
    if s.pointer:
        return 'inline V%d<%s> %s;' % (rk, ct, nm)
    if s.alloc:
        return 'inline A%d<%s> %s;' % (rk, ct, nm)
    if s.param or s.init:
        e = M.parse_expr(s.init)
        if rk == 1 and e[0] == 'ctor':
            lo = g.ex(s.dims[0][0])[0] if s.dims[0][0] is not None else '1'
            items = ', '.join(g.ex(x)[0] for x in e[1])
            return 'inline A1<%s> %s = mk1<%s>(%s, {%s});' % (ct, nm, ct, lo, items)
        if (e[0] == 'call' and e[1] == ('name', 'reshape') and len(e[2]) == 2 and e[2][0][0] == 'ctor'
                and e[2][1][0] == 'ctor' and len(e[2][1][1]) == rk):
            # reshape([x1, x2, ...], [n1, n2, ...]): the values in column-major order
            parts = ', '.join('%s, %s' % (g.ex(d[0])[0] if d[0] is not None else '1', g.ex(d[1])[0]) for d in s.dims)
            items = ', '.join(g.ex(x)[0] for x in e[2][0][1])
            return ('inline A%d<%s> %s = []() { A%d<%s> a(%s); const %s xs[] = {%s}; '
                    'for (std::size_t i = 0; i < a.v.size() && i < sizeof(xs) / sizeof(xs[0]); ++i) a.v[i] = xs[i]; '
                    'return a; }();' % (rk, ct, nm, rk, ct, parts, ct, items))
        if e[0] != 'ctor' and not s.param:
            # a scalar initial value for every element
            parts = ', '.join('%s, %s' % (g.ex(d[0])[0] if d[0] is not None else '1', g.ex(d[1])[0]) for d in s.dims)
            return 'inline A%d<%s> %s(%s, %s);' % (rk, ct, nm, parts, g.ex(e)[0])
        raise M.Unsupported('array init ' + s.name)
    parts = []
    for d in s.dims:
        lo = g.ex(d[0])[0] if d[0] is not None else '1'
        parts.append('%s, %s' % (lo, g.ex(d[1])[0]))
    return 'inline A%d<%s> %s(%s);' % (rk, ct, nm, ', '.join(parts))


def modgen2(M, need, moddir, report):
    import os
    mangle = M.mangle
    byfile = collections.OrderedDict()
    for mod, names in need.items():
        for n in sorted(names):
            r = M.module_sym(mod, n)
            if r is None:
                report.append('%s: not found: %s' % (mod, n))
                continue
            s, defmod, orig = r
            byfile.setdefault(defmod, collections.OrderedDict())[orig] = s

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
        out = set()
        if s.init:
            try:
                ast_names(M.parse_expr(s.init), out)
            except Exception:
                out |= set(re.findall(r'[a-z_][a-z0-9_]*', s.init))
        for dd in (s.dims or []):
            ast_names(dd, out)
        return out
    changed = True
    while changed:
        changed = False
        for defmod in list(byfile):
            syms = byfile[defmod]
            mi = M.parsed(M.find_module(defmod))[0][defmod]
            for n in list(syms):
                for m in dep_names(syms[n]):
                    if m in syms or m == n:
                        continue
                    s2 = next((x for x in mi['decls'] if x.name == m), None)
                    if s2 is not None:
                        syms[m] = s2
                        changed = True
                        continue
                    r = M.module_sym(defmod, m)
                    if r is not None:
                        s3, dm3, o3 = r
                        d3 = byfile.setdefault(dm3, collections.OrderedDict())
                        if o3 not in d3:
                            d3[o3] = s3
                            changed = True
    os.makedirs(moddir, exist_ok=True)
    for defmod, syms in byfile.items():
        mi = M.parsed(M.find_module(defmod))[0][defmod]
        existing = um_module_header(M, defmod)
        order = {s.name: i for i, s in enumerate(mi['decls'])}
        names = sorted(syms, key=lambda n: order.get(n, 0))
        if existing:
            txt = open(existing).read()
            miss = [n for n in names if not re.search(r'\b%s\b' % re.escape(mangle(n)), txt)]
            if miss:
                report.append('%s lacks: %s' % (existing[existing.index('physics/'):], ' '.join(miss)))
            continue
        R = M.Routine()
        R.name = defmod
        R.module = None
        R.file = M.find_module(defmod)
        R.decls = []
        R.uses = [(u, nm) for u, nm in mi['uses']]
        g = M.Gen(R, None, None)
        for s in mi['decls']:
            g.tab[s.name] = s
        out = []
        imported = collections.OrderedDict()
        for n in names:
            s = syms[n]
            try:
                if s.ftype == 'type' or (s.dims is not None) or True:
                    out.append(module_decl(M, g, s))
            except M.Unsupported as e:
                out.append('// F2C-TODO: %s: %s' % (n, e))
        text = '\n'.join(out)
        # names used by the declarations that come from other modules
        for u, unames in mi['uses']:
            if unames is None:
                continue
            for local, orig in unames:
                if re.search(r'(?<![\w.])%s(?!\w)' % re.escape(mangle(local)), text):
                    r = M.module_sym(u, orig)
                    if r is not None and r[1] != defmod:
                        imported.setdefault(r[1], []).append((local, r[2]))
        hdr = ['// Mirror of %s (generated by ukca/f2c/f2c.py).' % defmod, '#pragma once', '',
               '#include <stdexcept>', '#include <string>', '', '#include "physics/comorph/cm_rt.hpp"', '#include "physics/ukca/types.hpp"']
        for im in imported:
            hdr.append('#include "%s"' % mod_include(M, im))
        hdr += ['', 'namespace lfric::physics::uk::%s {' % defmod, '']
        for im, lst in imported.items():
            ns = ('lfric::physics::uk::%s' % im) if not um_module_header(M, im) else ('lfric::physics::%s' % im)
            for local, orig in lst:
                if local == orig:
                    hdr.append('using %s::%s;' % (ns, mangle(orig)))
                else:
                    hdr.append('inline constexpr auto& %s = %s::%s;' % (mangle(local), ns, mangle(orig)))
        hdr += [text, '', '}  // namespace lfric::physics::uk::%s' % defmod]
        with open(os.path.join(moddir, defmod + '.hpp'), 'w') as f:
            f.write('\n'.join(hdr) + '\n')
        report.append('%s: %d decls' % (defmod, len(out)))


def mod_include(M, m):
    h = um_module_header(M, m)
    if h:
        return h[h.index('physics/'):]
    return 'physics/ukca/modules/%s.hpp' % m


def subst_params(M, e, modname, depth=0):
    """replace names of module parameters by their (substituted) initialisers"""
    if isinstance(e, tuple):
        if e and e[0] == 'name' and depth < 20:
            r = M.module_sym(modname, e[1])
            if r is not None and r[0].param and r[0].dims is None and r[0].init:
                return ('paren', subst_params(M, M.parse_expr(r[0].init), r[1], depth + 1))
            return e
        return tuple(subst_params(M, x, modname, depth) if isinstance(x, (tuple, list)) else x for x in e)
    if isinstance(e, list):
        return [subst_params(M, x, modname, depth) if isinstance(x, (tuple, list)) else x for x in e]
    return e


def const_code(M, e):
    """C++ code for a constant expression of literals"""
    k = e[0]
    if k == 'num':
        return M.lit_real(e[1]) if not re.match(r'^\d+(_\w+)?$', e[1]) else e[1].split('_')[0]
    if k == 'lit':
        return 'true' if e[1].startswith('.true') else 'false'
    if k == 'str':
        return '"' + e[1][1:-1] + '"'
    if k == 'paren':
        return '(' + const_code(M, e[1]) + ')'
    if k == 'un' and e[1] == '-':
        return '(-' + const_code(M, e[2]) + ')'
    if k == 'bin' and e[1] in ('+', '-', '*', '/'):
        return '(%s %s %s)' % (const_code(M, e[2]), e[1], const_code(M, e[3]))
    raise M.Unsupported('component init expression ' + str(e))
