"""The refusals of the host physics in generated device code, and the host-side test that keeps them from being reached.

A refusal of the host code (`throw std::runtime_error("... not ported")`) becomes a trap in the device copy, which would end the run
with a bare "launch failed". So every refusal must have a condition the host tests before it launches; a call it does not hold for goes
to the host code, which refuses by name (or runs, where only some columns reach the refusal). A generator gives a table

    {message: (condition, action)}

with the message's first string literal, the condition of the refusal as it stands in the host code ("else" when the throw is not the
statement of an `if`; a tuple when several throws share the message), and what guards it:

    SAME                      the condition itself is tested (its names are visible where the test is emitted)
    "C++ expression"          this expression is tested instead: true when the option is refused
    RunDevice("text")         the kernel's run_device tests it; `text` must be in the kernel file
    Unreachable("reason")     the device's way of calling the code rules it out

collect() reads the refusals from the text that is copied, and stops when one is missing from the table or has another condition.
finish() stops when an entry of the table has no refusal, or a RunDevice text is not in the kernel. So a new or changed refusal cannot
get into the device code unguarded, also not through --check.
"""
import re

SAME = object()


class RunDevice(str):
    pass


class Unreachable(str):
    pass


THROW = re.compile(r"\bthrow\b(?!\s*;)")


def condition_before(t, end):
    """The condition of the `if (...)` whose statement (braced or not) starts at t[end], or "else"."""
    pre = re.sub(r"//[^\n]*", "", t[:end]).rstrip()
    if pre.endswith("{"):
        pre = pre[:-1].rstrip()
    if not pre.endswith(")"):
        return "else"
    depth, i = 0, len(pre) - 1
    while True:
        depth += (pre[i] == ")") - (pre[i] == "(")
        if depth == 0:
            break
        i -= 1
    if not re.search(r"\bif$", pre[:i].rstrip()):
        return "else"
    return " ".join(pre[i + 1:-1].split())


class Traps:
    def __init__(self, table):
        self.table = table
        self.seen = []

    def collect(self, rel, text):
        """Checks the refusals of `text` (host code, before its throws are replaced)."""
        for m in THROW.finditer(re.sub(r"//[^\n]*", lambda c: " " * len(c.group(0)), text)):
            s = re.compile(r'"((?:[^"\\]|\\.)*)"').search(text, m.start())
            msg = s.group(1) if s else ""
            cond = condition_before(text, m.start())
            if msg not in self.table:
                raise SystemExit("%s: the refusal \"%s\" (if %s) has no host-side condition: add it to the table" % (rel, msg, cond))
            known = self.table[msg][0]
            if cond not in (known if isinstance(known, tuple) else (known,)):
                raise SystemExit("%s: the refusal \"%s\" is now under (%s), the table has (%s): check its host-side condition"
                                 % (rel, msg, cond, known))
            if msg not in self.seen:
                self.seen.append(msg)

    def finish(self, kernel_text):
        unused = [m for m in self.table if m not in self.seen]
        if unused:
            raise SystemExit("refusals in the table that the code no longer has: %s" % unused)
        for msg, (_, action) in self.table.items():
            if isinstance(action, RunDevice) and action not in kernel_text:
                raise SystemExit("the kernel's run_device does not have the test for \"%s\": %s" % (msg, action))

    def emit(self, function, using=(), args=""):
        """The C++ test: true when no refusal can be reached. Emitted where the host's module variables are visible."""
        tests, order = {}, []
        for msg in self.seen:
            cond, action = self.table[msg]
            if isinstance(action, (RunDevice, Unreachable)):
                continue
            expr = cond if action is SAME else action
            if expr not in tests:
                order.append(expr)
            tests.setdefault(expr, []).append(msg)
        out = ["// True when the options are ones the device copy runs: each line is the condition of refusals of the host code, which are",
               "// traps above. A call for which this is false goes to the host code, which refuses by name.",
               "[[maybe_unused]] static bool %s(%s) {" % (function, args)]
        out += ["  using namespace %s;" % u for u in using]
        for e in order:
            out.append("  if (%s) return false;  // %s" % (e, tests[e][0] + (" (and %d more)" % (len(tests[e]) - 1) if len(tests[e]) > 1 else "")))
        return "\n".join(out + ["  return true;", "}\n"])
