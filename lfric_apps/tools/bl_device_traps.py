#!/usr/bin/env python3
"""Checks that no trap of the generated boundary-layer device code can be reached.

The device copy of bl_exp (bl_device_gen.hpp) has BDEV_FAIL() where the host code throws. device_options_ok() in bl_exp.cpp is
written by hand and sends a call with such an option to the host code. For every trap this works out the condition under which it
is reached (its `if`, the `if`s around it, and the negated conditions of the `else`s it is in) and fails unless that condition
makes device_options_ok() return false.

A condition is put into a disjunction of conjunctions of atoms (`x == A`, `!flag`, ...), without namespaces. Each conjunction of
the trap must imply a conjunction for which device_options_ok() returns false: every atom of the latter is one of the former's,
or is `x != B` where the former has `x == A` (two names of one option's values are taken to be different values). Nothing is
evaluated, so an option tested under another name, or by a value that is the same number, is reported although it is safe.

Called by gen_bl_device.py (when it writes and with --check). On its own:  bl_device_traps.py [<lfric_apps>]
"""
import os
import re
import sys

HEADER = "science/physics_schemes/um/bl_device_gen.hpp"
KERNEL = "interfaces/physics_schemes_interface/kernel/bl_exp.cpp"
TRAP = "BDEV_FAIL()"

# atoms that are never true in the device code, whatever the options: atom -> why
NEVER = {
    "Variable_RiC != on": "a constexpr equal to on (bl_option_mod.hpp)",
    "!BL_diag.l_tke": "bl_exp_code sets l_tke = true before the call",
    "l_dilute": "conv_diag passes the constant false",
}
# atoms that hold only with an option set: atom -> the option's atom (kmkhz_9c sets res_inv(i) = 1 under bl_res_inv != off only)
FACTS = {"res_inv(i) == 1": "bl_res_inv != off"}
# atoms run_device tests by itself, with the size of the field: atom -> the record's name, which run_device must hold
FIELDS = {"zht": "zht_data", "oblen": "oblen_data", "cape_undilute_2d": "cape_undilute_data"}


def fail(message):
    raise SystemExit("bl_device_traps: " + message)


def blank_comments(t):
    """Comments replaced by spaces (the positions stay)."""
    return re.sub(r"//[^\n]*|/\*.*?\*/", lambda m: re.sub(r"[^\n]", " ", m.group(0)), t, flags=re.S)


def close_of(t, i):
    """Index of the bracket that closes t[i]."""
    pair = {"(": ")", "{": "}"}
    depth, o, c = 0, t[i], pair[t[i]]
    for j in range(i, len(t)):
        depth += (t[j] == o) - (t[j] == c)
        if depth == 0:
            return j
    fail("unbalanced " + o)


def open_of(t, i):
    """Index of the bracket that opens the one closed at t[i]."""
    pair = {")": "(", "}": "{"}
    depth, c, o = 0, t[i], pair[t[i]]
    for j in range(i, -1, -1):
        depth += (t[j] == c) - (t[j] == o)
        if depth == 0:
            return j
    fail("unbalanced " + c)


def split_top(e, op):
    """e split at the operator op (two characters) outside brackets."""
    out, depth, start, i = [], 0, 0, 0
    while i < len(e):
        depth += (e[i] in "([") - (e[i] in ")]")
        if depth == 0 and e.startswith(op, i):
            out.append(e[start:i])
            start = i = i + 2
            continue
        i += 1
    return out + [e[start:]]


NEGATED = {"==": "!=", "!=": "==", "<=": ">", ">=": "<", "<": ">=", ">": "<="}


def dnf(e, negate=False):
    """The condition (or its negation) as a list of conjunctions, each a frozenset of atoms."""
    e = e.strip()
    while e.startswith("(") and close_of(e, 0) == len(e) - 1:
        e = e[1:-1].strip()
    for op in ("||", "&&"):
        terms = split_top(e, op)
        if len(terms) == 1:
            continue
        parts = [dnf(x, negate) for x in terms]
        if (op == "||") != negate:
            return [c for p in parts for c in p]
        out = [frozenset()]
        for p in parts:
            out = [a | b for a in out for b in p]
        return out
    if e.startswith("!") and not e.startswith("!="):
        return dnf(e[1:], not negate)
    e = re.sub(r"\s+", " ", re.sub(r"\b\w+::", "", e))
    m = re.match(r"^([^<>=!]+?) ?(==|!=|<=|>=|<|>) ?([^<>=!]+)$", e)
    if m:
        return [frozenset(["%s %s %s" % (m.group(1), NEGATED[m.group(2)] if negate else m.group(2), m.group(3))])]
    return [frozenset([("!" if negate else "") + e])]


def both(a, b):
    return [x | y for x in a for y in b]


def guard_before(t, i):
    """The condition for the statement or block that starts at t[i], from the if / else just before it; None for neither."""
    head = t[:i].rstrip()
    if head.endswith(")"):
        o = open_of(head, len(head) - 1)
        before = head[:o].rstrip()
        m = re.search(r"\bif(?:\s+constexpr)?$", before)
        if not m:
            return None
        cond = dnf(head[o + 1:-1])
        chain = before[:m.start()].rstrip()
        if re.search(r"\belse$", chain):
            cond = both(cond, else_condition(chain))
        return cond
    if re.search(r"\belse$", head):
        return else_condition(head)
    return None


def else_condition(head):
    """head ends in `else`: the negation of the if it belongs to, and of those before it in the chain."""
    prev = head[:-4].rstrip()
    if prev.endswith("}"):
        start = open_of(prev, len(prev) - 1)
    elif prev.endswith(";"):  # if (...) statement; else
        start = max(prev.rfind(c, 0, len(prev) - 1) for c in ";{}") + 1
        m = re.match(r"\s*(?:else\s+)?if\s*\(", prev[start:])
        if not m:
            fail("cannot read the if of an else: ..." + prev[-80:])
        start = close_of(prev, start + m.end() - 1) + 1
        while prev[start].isspace():
            start += 1
    else:
        fail("cannot read the if of an else: ..." + prev[-80:])
    h = prev[:start].rstrip()
    if not h.endswith(")"):
        fail("an else without an if: ..." + h[-80:])
    o = open_of(h, len(h) - 1)
    m = re.search(r"\bif(?:\s+constexpr)?$", h[:o].rstrip())
    if not m:
        fail("an else without an if: ..." + h[-80:])
    cond = dnf(h[o + 1:-1], True)
    chain = h[:o].rstrip()[:m.start()].rstrip()
    if re.search(r"\belse$", chain):
        cond = both(cond, else_condition(chain))
    return cond


def reached_when(t, i):
    """The condition under which the trap at t[i] is reached, within its function."""
    cond = guard_before(t, i) or [frozenset()]
    depth = 0
    for j in range(i - 1, -1, -1):
        if t[j] == "}":
            depth += 1
        elif t[j] == "{":
            if depth:
                depth -= 1
                continue
            g = guard_before(t, j)
            if g is not None:
                cond = both(cond, g)
            if j and t[j - 1] == "\n" or re.search(r"\n(?:KOKKOS_INLINE_FUNCTION|template)[^;{}]*$", t[:j]):
                break  # the function's own brace
    return cond


def refused(kernel):
    """The conjunctions for which device_options_ok() returns false."""
    m = re.search(r"\bbool\s+device_options_ok\s*\(\s*\)\s*\{", kernel)
    if not m:
        fail("no device_options_ok() in " + KERNEL)
    body = kernel[m.end():close_of(kernel, m.end() - 1)]
    out, i = [], 0
    while True:
        rest = body[i:]
        rest = rest[len(rest) - len(rest.lstrip()):]
        i = len(body) - len(rest)
        if not rest:
            return out
        m = re.match(r"(?:using\s+namespace|namespace)\b[^;]*;", rest)
        if m:
            i += m.end()
            continue
        m = re.match(r"if\s*\(", rest)
        if m:
            c = close_of(rest, m.end() - 1)
            r = re.match(r"\s*return\s+false\s*;", rest[c + 1:])
            if r:
                out += dnf(rest[m.end():c])
                i += c + 1 + r.end()
                continue
        m = re.match(r"return\s+([^;]*);", rest)
        if m:
            if m.group(1) != "true":
                out += dnf(m.group(1), True)
            i += m.end()
            continue
        fail("device_options_ok() has a statement other than `if (...) return false;`: " + rest[:80])


def implies(trap, refusal):
    values = dict(a.split(" == ") for a in trap if a.count(" == ") == 1)
    for a in refusal:
        if a in trap:
            continue
        m = re.match(r"^(\S+) != (\S+)$", a)
        if not (m and m.group(1) in values and values[m.group(1)] != m.group(2)):
            return False
    return True


def check(text, apps):
    """Stops with a message when a trap of the generated text can be reached. Returns the number of traps."""
    kernel_raw = open(os.path.join(apps, KERNEL)).read()
    refusals = refused(blank_comments(kernel_raw))
    t = blank_comments(text)
    fields = {a for a, name in FIELDS.items() if '"%s"' % name in kernel_raw}
    errors, n = [], 0
    for m in re.finditer(re.escape(TRAP), t):
        if t[t.rfind("\n", 0, m.start()) + 1:].lstrip().startswith("#"):
            continue  # its #define
        n += 1
        for conj in reached_when(t, m.start()):
            if any(a in NEVER or a in fields for a in conj):
                continue
            conj = conj | {FACTS[a] for a in conj if a in FACTS}
            if not any(implies(conj, r) for r in refusals):
                errors.append("  line %d: reached when %s" % (t.count("\n", 0, m.start()) + 1, " && ".join(sorted(conj)) or "called"))
    if errors:
        fail("%d condition(s) of a BDEV_FAIL() in %s have no matching condition in device_options_ok() (%s):\n%s"
             % (len(errors), os.path.basename(HEADER), KERNEL, "\n".join(errors)))
    return n


if __name__ == "__main__":
    root = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
    print("%d traps, each refused by device_options_ok()" % check(open(os.path.join(root, HEADER)).read(), root))
