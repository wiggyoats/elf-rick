"""Checks of generated device code that the compiler does not make (or only warns about). Shared by the generators.

nvcc reports a call of a host function from device code as a warning (20011, 20014) and drops everything after the call, so the
thread runs on into whatever code follows. check_bodies therefore refuses every call it does not know to run on the device, host-only
facilities, static storage, and writes to module variables (constant memory on the device; on the host a write by one column that
others see). undefined_modules finds names of module variables that have no device replica.
"""
import re

KEYWORDS = {"if", "for", "while", "switch", "return", "sizeof", "static_cast", "int", "double", "float", "bool", "char", "decltype",
            "int32_t", "defined", "catch"}
# std names allowed in device code: types, constexpr functions, and the functions CUDA's headers give device overloads that round as
# the host's do (sqrt, fabs, abs) or are exact (signbit, isnan)
STD_NAMES = {"abs", "fabs", "sqrt", "max", "min", "size_t", "ptrdiff_t", "numeric_limits", "signbit", "isnan"}
HOST_WORDS = ("static", "thread_local", "throw", "new", "delete", "try", "goto", "dynamic_cast", "typeid")
HOST_FACILITIES = r"\b(printf|fprintf|snprintf|malloc|free|memcpy|memset|getenv|std::vector|std::string|std::map|std::function)\b"


def strip_comments(t):
    t = re.sub(r"/\*.*?\*/", "", t, flags=re.S)
    return re.sub(r"//[^\n]*", "", t)


def func_name(sig):
    """The function's name in `[template <...>] type name(params...)`."""
    s = re.sub(r"^\s*template\s*<[^>]*>", "", sig)
    return re.search(r"(\w+)\s*\(", s).group(1)


def split_commas(s):
    """The parts of s at commas outside any bracket."""
    parts, depth, cur = [], 0, ""
    for ch in s:
        if ch in "([{":
            depth += 1
        elif ch in ")]}":
            depth -= 1
        if ch == "," and depth == 0:
            parts.append(cur)
            cur = ""
        else:
            cur += ch
    parts.append(cur)
    return parts


def declared_names(b, array_types):
    """Names declared in b with one of the array types (regular expressions), or as a lambda."""
    names = set(re.findall(r"\bauto\s*&?\s*(\w+)\s*=\s*\[", b))
    for m in re.finditer(r"\b(?:%s)\s*[&*]?\s*(?=\w)" % "|".join(array_types), b):
        i, depth = m.end(), 0  # to the end of the declaration: `;`, or the `)` of a parameter list
        while i < len(b):
            c = b[i]
            if c in "([{":
                depth += 1
            elif c in ")]}":
                depth -= 1
                if depth < 0:
                    break
            elif c == ";" and depth == 0:
                break
            i += 1
        for part in split_commas(b[m.end():i]):
            n = re.match(r"\s*[&*]?\s*(\w+)", part)
            if n:
                names.add(n.group(1))
    return names


def check_bodies(parts, runtime, helpers, methods, array_types, members=()):
    """The errors in the device functions `parts` (rel, signature, body). runtime: (module, variable) pairs that have a __constant__
    replica; helpers: qualified names of the other functions and types they may call; methods, members: names allowed after `.` or `->`."""
    errors = []
    defined = {func_name(s) for (_, s, _) in parts if s}
    for rel, sig, body in parts:
        if not sig:
            continue
        b = strip_comments(sig + "\n" + body)
        where = "%s (%s)" % (func_name(sig), rel)
        for nm in sorted(set(re.findall(r"\bstd::(\w+)", b)) - STD_NAMES):
            errors.append("%s: std::%s is not for device code" % (where, nm))
        for kw in HOST_WORDS:
            if re.search(r"(?<!\w)%s(?!\w)" % kw, b):
                errors.append("%s: `%s` in device code" % (where, kw))
        m = re.search(HOST_FACILITIES, b)
        if m:
            errors.append("%s: host-only %s in device code" % (where, m.group(0)))
        if '"' in b:
            errors.append("%s: a character literal in device code" % where)
        local = declared_names(b, array_types)
        for m in re.finditer(r"((?:\w+(?:<[\w:]+>)?::)*)(\w+)\s*(?:<[\w:, ]+>)?\s*\(", b):
            q, nm = m.groups()
            before = b[:m.start()]
            if before.endswith((".", "->")):
                if nm not in methods and nm not in members:
                    errors.append("%s: unknown method .%s()" % (where, nm))
                continue
            if not q and (nm in local or nm in defined or nm in KEYWORDS):
                continue
            if q + nm in helpers or (q.startswith("std::") and (nm in STD_NAMES or q.startswith("std::numeric_limits<"))):
                continue
            errors.append("%s: call of %s%s, not known to run on the device" % (where, q, nm))
        write = r"\s*(\[[^\]]*\]\s*)?([-+*/%|&]?=(?!=)|\+\+|--)"
        aliases = dict(re.findall(r"namespace (\w+) = (?:\w+::)*(\w+);", b))
        used = {v: mod for (mod, v) in re.findall(r"using (?:\w+::)*(\w+)::(\w+);", b)}
        spaces = set(re.findall(r"using namespace (?:\w+::)*(\w+);", b))
        for (mod, v) in runtime:
            if mod in spaces and v not in used and not re.search(r"\b(?:int|double|float|bool|auto)\s*&?\s*%s\b" % v, b):
                used[v] = mod
        for v, mod in used.items():
            if (mod, v) in runtime and re.search(r"(?<![\w.:&>])%s%s" % (re.escape(v), write), b):
                errors.append("%s: writes the module variable %s::%s" % (where, mod, v))
        for mod, v in re.findall(r"\b(\w+)::(\w+)%s" % write.replace("(\\[", "(?:\\[").replace("([-", "(?:[-"), b):
            if (aliases.get(mod, mod), v) in runtime:
                errors.append("%s: writes the module variable %s::%s" % (where, mod, v))
    return sorted(set(errors))


def undefined_modules(parts, replicated, constants, functions=()):
    """Names qualified with a replicated module that are neither a replica, a constant nor a known function of it."""
    errors = []
    mods = {m for (m, _) in replicated} | {m for (m, _) in constants}
    known = set(replicated) | set(constants)
    for rel, sig, body in parts:
        if sig is None:
            continue
        b = strip_comments(sig + "\n" + body)
        aliases = dict(re.findall(r"namespace (\w+) = (?:\w+::)*(\w+);", b))
        for mod, v in set(re.findall(r"\b(\w+)::(\w+)", b)):
            mod = aliases.get(mod, mod)
            if mod in mods and (mod, v) not in known and v not in functions and v not in mods:
                errors.append("%s (%s): %s::%s has no device copy" % (func_name(sig), rel, mod, v))
    return sorted(set(errors))


def unknown_namespaces(parts, known):
    """Qualifiers (x in x::name) that are not in `known`: a module the generator has not replicated would resolve to the host's."""
    errors = []
    for rel, sig, body in parts:
        if sig is None:
            continue
        b = strip_comments(sig + "\n" + body)
        aliases = set(re.findall(r"namespace (\w+) =", b))
        for q in sorted(set(re.findall(r"\b(\w+)(?:<[\w:]+>)?::", b)) - set(known) - aliases):
            errors.append("%s (%s): %s:: is not a namespace the generator knows" % (func_name(sig), rel, q))
        for q in sorted(set(re.findall(r"using namespace (?:\w+::)*(\w+);", b)) - set(known)):
            errors.append("%s (%s): using namespace %s, which the generator does not know" % (func_name(sig), rel, q))
    return errors


def stop_on(errors, script):
    if errors:
        raise SystemExit("%s: the device code would be wrong:\n  %s" % (script, "\n  ".join(errors)))
