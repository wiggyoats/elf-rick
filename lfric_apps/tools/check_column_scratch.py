#!/usr/bin/env python3
"""Checks the column arrays of kernels (lfric_core's infrastructure/column_scratch.hpp) without building anything.

With LFRIC_DYNAMIC_COLUMN_SCRATCH a kernel's column arrays come from a slice whose size the kernel declares in
column_scratch_bytes(levels). A kernel that declares nothing, or less than it takes, stops the run, on the device for the first
time. This finds it in the source. It fails when
  - a kernel takes column arrays, itself or in a function it calls, and has no column_scratch_bytes;
  - column_scratch_bytes is less than the most the kernel holds at one time, for any of a few column lengths, in either precision
    of a template's Real;
  - an array is declared with max_column_layers (or a constant equal to it) as its length instead of with LFRIC_COLUMN_ARRAY.
What a kernel holds is followed through scopes (LFRIC_COLUMN_SCRATCH gives its arrays back at the end of its scope) and through
calls to functions of the scanned headers that take column arrays. Lengths it cannot work out are reported as notes and not
as failures. Scans the .hpp files of applications, science/gungho and components/science.
usage: check_column_scratch.py [-v] [<lfric_apps> [<lfric_core>]]
"""
import os
import re
import sys

LEVELS = (13, 78, 93, 308)  # column_levels to try: odd and even, short and long
SIZES = {'int': 4, 'float': 4, 'double': 8, 'r_def': 8, 'lfric::r_def': 8, 'r_solver': 8, 'lfric::r_solver': 8, 'bool': 1}


class Unknown(Exception):
    pass


def strip_comments(s):
    """Comments and strings blanked, positions and line numbers kept."""
    keep = lambda m: re.sub(r'[^\n]', ' ', m.group(0))
    return re.sub(r'//[^\n]*|/\*.*?\*/|"(?:\\.|[^"\\\n])*"', keep, s, flags=re.S)


def drop_default_branch(s):
    """Blanks the code that a build without the option uses, where the source spells out both."""
    out, stack = [], []
    for line in s.split('\n'):
        t = line.strip()
        if re.match(r'#\s*if', t):
            opt = 'LFRIC_DYNAMIC_COLUMN_SCRATCH' in t
            stack.append([opt, not re.match(r'#\s*ifndef|#\s*if\s*!', t)])
        elif re.match(r'#\s*else', t) and stack:
            stack[-1][1] = not stack[-1][1]
        elif re.match(r'#\s*endif', t) and stack:
            stack.pop()
        elif any(opt and not dynamic for opt, dynamic in stack):
            line = ''
        out.append('' if t.startswith('#') else line)
    return '\n'.join(out)


def closing(s, i, pair):
    """Index of the bracket that closes the one at s[i]."""
    d = 0
    for j in range(i, len(s)):
        d += (s[j] == pair[0]) - (s[j] == pair[1])
        if d == 0:
            return j
    raise Unknown('unbalanced ' + pair)


def split_args(s):
    out, d, cur = [], 0, ''
    for c in s:
        d += (c in '(<[{') - (c in ')>]}')
        if c == ',' and d == 0:
            out.append(cur.strip())
            cur = ''
        else:
            cur += c
    return out + [cur.strip()] if cur.strip() else out


class Source:
    def __init__(self, files):
        self.text, self.const, self.body, self.scratch_type, self.kernels, self.aliases = {}, {}, {}, {}, [], set()
        for f in files:
            self.text[f] = drop_default_branch(strip_comments(open(f).read()))
        for f, s in self.text.items():
            for n, v in re.findall(r'\bconstexpr\s+int\s+(\w+)\s*=\s*([^;,]+);', s):
                self.const.setdefault(n, v.strip())
                if re.fullmatch(r'(lfric::)?max_column_layers', v.strip()):
                    self.aliases.add(n)
            for m in re.finditer(r'\bstruct\s+(\w+)\s*\{', s):
                end = closing(s, m.end() - 1, '{}')
                self.struct(f, m.group(1), s, m.end(), end)
            # functions: a name, a parameter list and a body, whatever precedes them
            for m in re.finditer(r'\b(?:LFRIC_KERNEL|KOKKOS_INLINE_FUNCTION|KOKKOS_FUNCTION|constexpr|inline)\b[^;{}()]*?\b(\w+)\s*\(', s):
                if m.group(1) == 'operator':
                    continue
                try:
                    p = closing(s, m.end() - 1, '()')
                except Unknown:
                    continue
                b = re.match(r'\s*(?:const)?\s*\{', s[p + 1:])
                if b:
                    i = p + b.end()
                    self.body.setdefault(m.group(1), []).append((s[m.end():p], s[i + 1:closing(s, i, '{}')]))

    def struct(self, f, name, s, i, end):
        t = s[i:end]
        if 'ColumnStack' in t and re.search(r'\btake\s*<', t):
            self.scratch_type[name] = re.findall(r'\btake\s*<([^>]+)>\s*\(([^()]*)\)', t)
        m = re.search(r'\bLFRIC_KERNEL\s+void\s+operator\(\)\s*\(', t)
        if not m:
            return
        p = closing(t, m.end() - 1, '()')
        b = t.index('{', p)
        body = t[b + 1:closing(t, b, '{}')]
        d = re.search(r'\bcolumn_scratch_bytes\s*\(\s*(?:const\s+)?int\s+(\w+)\s*\)\s*\{\s*return\s+(.*?);\s*\}', t, re.S)
        local = dict(re.findall(r'\bconstexpr\s+int\s+(\w+)\s*=\s*([^;,]+);', t))
        self.kernels.append((f, s.count('\n', 0, i) + 1, name, body, d.groups() if d else None, 'column_scratch_bytes' in t, local))

    def number(self, e, env):
        """Value of an integer expression of constants, column_levels and calls of *_bytes functions."""
        e = re.sub(r'\s+', ' ', e).strip()
        while True:
            m = re.search(r'\b(?:lfric::)?column_array_bytes\s*<([^<>]+)>\s*\(', e)
            if m:
                q = closing(e, m.end() - 1, '()')
                e = '%s%d%s' % (e[:m.start()], self.array(m.group(1), self.number(e[m.end():q], env), env), e[q + 1:])
                continue
            m = next((m for m in re.finditer(r'\b(\w+)\s*\(', e) if m.group(1) in self.body), None)
            if not m:
                break
            q = closing(e, m.end() - 1, '()')
            params, body = self.body[m.group(1)][0]
            r = re.fullmatch(r'\s*return\s+(.*?);\s*', body, re.S)
            p = re.fullmatch(r'\s*(?:const\s+)?int\s+(\w+)\s*', params)
            if not r or not p:
                raise Unknown(m.group(1) + '()')
            v = self.number(r.group(1), dict(env, **{p.group(1): self.number(e[m.end():q], env)}))
            e = '%s%d%s' % (e[:m.start()], v, e[q + 1:])

        def name(m):
            n = m.group(0).split('::')[-1]
            if n in env:
                return str(env[n])
            if n in self.const and n not in self.aliases:
                return '(%d)' % self.number(self.const[n], env)
            raise Unknown(m.group(0))
        e = re.sub(r'\b[A-Za-z_][\w:]*', name, e)
        if not re.fullmatch(r'[\d\s+*/()-]+', e):
            raise Unknown(e)
        return int(eval(e.replace('/', '//'), {'__builtins__': {}}))

    @staticmethod
    def array(t, n, env):
        t = t.strip()
        size = env['Real'] if t in ('Real', 'S') else SIZES.get(t)
        if size is None:
            raise Unknown('sizeof(%s)' % t)
        return (n * size + 15) // 16 * 16

    def peak(self, body, env, seen=()):
        """The most bytes held at one time in a function body, with the functions it calls."""
        live, most = 0, 0
        scopes = [None]  # what was live at the LFRIC_COLUMN_SCRATCH of each open scope
        for m in re.finditer(r'[{}]|\b(\w+)\s*(?:<[^<>;(){}]*>\s*)?\(', body):
            if m.group(0) == '{':
                scopes.append(None)
            elif m.group(0) == '}':
                back = scopes.pop() if len(scopes) > 1 else None
                if back is not None:
                    live = back
            else:
                f = m.group(1)
                if f == 'LFRIC_COLUMN_SCRATCH':
                    scopes[-1] = live
                elif f in ('LFRIC_COLUMN_ARRAY', 'LFRIC_COLUMN_ARRAY2', 'LFRIC_COLUMN_OBJECT'):
                    a = split_args(body[m.end():closing(body, m.end() - 1, '()')])
                    if f == 'LFRIC_COLUMN_OBJECT':
                        if a[0] not in self.scratch_type:
                            raise Unknown('the arrays of ' + a[0])
                        for t, n in self.scratch_type[a[0]]:
                            live += self.array(t, self.number(n, dict(env, levels=env['column_levels'])), env)
                    else:
                        live += self.array(a[0], self.number(' * '.join('(%s)' % x for x in a[2:]), env), env)
                elif f in self.body and f not in seen:
                    for _, b in self.body[f]:
                        most = max(most, live + self.peak(b, env, seen + (f,)))
                most = max(most, live)
        return most


def main():
    args = sys.argv[1:]
    verbose = '-v' in args
    args = [a for a in args if a != '-v']
    apps = args[0] if args else os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
    core = args[1] if len(args) > 1 else os.path.join(apps, '..', 'lfric_core')
    files = []
    for d in (apps + '/applications', apps + '/science/gungho', core + '/applications', core + '/components/science'):
        for root, _, fs in os.walk(d):
            files += [os.path.join(root, f) for f in sorted(fs) if f.endswith('.hpp')]
    if not files:
        sys.exit('check_column_scratch: no headers under %s and %s' % (apps, core))
    src = Source(files)
    bad, notes, n = [], [], 0
    for f, line, name, body, decl, mentions, local in src.kernels:
        where = '%s:%d: %s' % (f, line, name)
        try:
            for real in (4, 8):
                for lev in LEVELS:
                    env = {'column_levels': lev, 'Real': real}
                    for k, v in local.items():
                        if not re.search(r'max_column_layers', v):
                            try:
                                env[k] = src.number(v, env)
                            except Unknown:
                                pass
                    used = src.peak(body, env)
                    if used == 0:
                        raise StopIteration
                    if not mentions:
                        bad.append(where + ' takes column arrays but declares no column_scratch_bytes')
                        raise StopIteration
                    if not decl:
                        raise Unknown('the form of column_scratch_bytes (one return statement is understood)')
                    have = src.number(decl[1], dict(env, **{decl[0]: lev}))
                    if have < used:
                        bad.append('%s declares %d bytes and takes %d (%d levels, Real of %d bytes)' % (where, have, used, lev, real))
                        raise StopIteration
            n += 1
            if verbose:
                print('%s: %d bytes declared, %d taken at %d levels' % (where, have, used, lev))
        except StopIteration:
            if used == 0 and mentions:
                notes.append(where + ' declares column_scratch_bytes but takes no column array')
        except Unknown as e:
            notes.append('%s: cannot work out %s; check it by hand' % (where, e))
    names = '|'.join(sorted(src.aliases | {'max_column_layers'}))
    for f, s in src.text.items():
        for m in re.finditer(r'\b[A-Za-z_]\w*\s*(?:\[[^\]\n]*\]\s*)*\[[^\]\n]*\b(?:%s)\b[^\]\n]*\]' % names, s):
            bad.append('%s:%d: `%s`: a column array must be declared with LFRIC_COLUMN_ARRAY' % (f, s.count('\n', 0, m.start()) + 1, m.group(0)))
    for x in notes:
        print('note: ' + x)
    if bad:
        print('column arrays (infrastructure/column_scratch.hpp):')
        print('\n'.join(bad))
        sys.exit(1)
    print('column arrays: %d kernels declare what they take' % n)


if __name__ == '__main__':
    main()
