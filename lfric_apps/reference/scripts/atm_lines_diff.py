#!/usr/bin/env python3
"""Compare the executed source lines of global lfric_atm cases with the single-column cases.

usage: atm_lines_diff.py <global case>[+<global case>...] [--top N]
  e.g. atm_lines_diff.py glob-aqua+glob-gal10

Reads reference/coverage/lines/<case>.txt.gz (atm_case_lines.py).  The reference set is the union of
every scm-* case there.  Prints, per area (first two path components under working-coverage, or one
when the file is directly below a directory): lines the global case(s) execute, of those the lines no
single-column case executes, and the number of files entered that no single-column case enters; then the
files with the most extra lines, and the kernel files (path contains "kernel") that only the global
case(s) enter.
"""
import collections
import glob
import gzip
import os
import sys

R = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
LD = os.path.join(R, "coverage/lines")


def load(case):
    s, ex = set(), 0
    with gzip.open(os.path.join(LD, case + ".txt.gz"), "rt") as fh:
        for l in fh:
            if l.startswith("#"):
                ex = int(l.split()[-1])
            else:
                s.add(l.rstrip("\n").split("\t", 1)[1])
    return s, ex


# files under these paths are dynamical core / infrastructure (mesh, fields, IO, solver, transport, set-up);
# everything else (physics schemes, JULES, SOCRATES, the physics kernels and algorithms) counts as physics
DYCORE = ("algorithm/transport", "kernel/transport", "algorithm/solver", "solver/", "kernel/solver", "kernel/geometry",
          "kernel/core_dynamics", "kernel/inter_", "kernel/algebra", "kernel/initialisation", "kernel/fem", "kernel/diffusion",
          "kernel/external_forcing", "algorithm/runtime_constants", "algorithm/timestepping", "algorithm/core_dynamics",
          "algorithm/initialisation", "algorithm/sci_", "mesh/", "utilities/", "configuration/", "psy/", "io/", "field/",
          "function_space", "lfric_xios", "driver", "scalar", "initialisation/", "time/", "operator", "quadrature",
          "support", "key_value", "inventory/")


def area(path):
    p = path.split(os.sep)
    return os.sep.join(p[:2]) if len(p) > 2 else p[0]


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    top = int(sys.argv[sys.argv.index("--top") + 1]) if "--top" in sys.argv else 25
    if "--top" in sys.argv:
        args.remove(sys.argv[sys.argv.index("--top") + 1])
    glob_cases = args[0].split("+")
    scm_cases = sorted(os.path.basename(f)[:-7] for f in glob.glob(os.path.join(LD, "scm-*.txt.gz")))
    scm, g = set(), set()
    for c in scm_cases:
        scm |= load(c)[0]
    for c in glob_cases:
        g |= load(c)[0]
    extra = g - scm
    print(f"single-column cases in the union: {len(scm_cases)}; union lines {len(scm)}")
    print(f"global case(s) {'+'.join(glob_cases)}: lines {len(g)}; also run by some SCM case {len(g & scm)}; "
          f"only global {len(extra)}; SCM union lines the global case does not run {len(scm - g)}\n")
    file_of = lambda k: k.rsplit(":", 1)[0]
    scm_files = {file_of(k) for k in scm}
    by_area = collections.defaultdict(lambda: [0, 0, set(), set()])
    by_file = collections.Counter()
    for k in g:
        f = file_of(k)
        a = by_area[area(f)]
        a[0] += 1
        if k in extra:
            a[1] += 1
            by_file[f] += 1
        a[2].add(f)
        if f not in scm_files:
            a[3].add(f)
    print(f"{'area':44s} {'lines run':>9s} {'only global':>11s} {'new files':>9s}")
    for a, (n, e, files, new) in sorted(by_area.items(), key=lambda kv: -kv[1][1]):
        if e:
            print(f"{a:44s} {n:9d} {e:11d} {len(new):9d}")
    print(f"{'TOTAL':44s} {len(g):9d} {len(extra):11d}")
    dy = sum(n for f, n in by_file.items() if f.startswith(DYCORE))
    print(f"\nonly-global lines in dycore / infrastructure files: {dy}; in physics files: {len(extra) - dy}")
    print("physics files with only-global lines:")
    for f, n in by_file.most_common():
        if not f.startswith(DYCORE):
            print(f"{n:7d}  {f}{'   [file never entered by SCM]' if f not in scm_files else ''}")
    print(f"\nfiles with the most only-global lines (top {top}):")
    for f, n in by_file.most_common(top):
        print(f"{n:7d}  {f}{'   [file never entered by SCM]' if f not in scm_files else ''}")
    ks = sorted(f for f in {file_of(k) for k in g} if "kernel" in os.path.basename(f) and f not in scm_files)
    print(f"\nkernel files entered by the global case(s) and by no SCM case: {len(ks)}")
    for f in ks:
        print(f"{sum(1 for k in extra if file_of(k) == f):6d}  {f}")


main()
