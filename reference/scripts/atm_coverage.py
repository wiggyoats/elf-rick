#!/usr/bin/env python3
"""Summarise which lfric_atm source a run executed, from gcov data.

usage: atm_coverage.py <working-coverage dir> <out.txt>

Runs gcov (no output files) over every object with a .gcda file, i.e. every
source file the run entered at least once, and reports executed lines per file
and per top-level area (lfric_core, gungho, physics schemes, JULES, ...).
Executable lines in files the run never entered are counted as not executed.
"""
import collections
import os
import re
import subprocess
import sys

work, out = sys.argv[1], sys.argv[2]
# gcc writes the .gcno/.gcda files into the directory it ran in (the top of
# the working tree), named after the object; the sources sit in subdirectories.
src = {}
for root, _, files in os.walk(work):
    for f in files:
        if re.search(r"\.[fF]90$", f) and not f.endswith("_psy.f90"):
            src.setdefault(os.path.splitext(f)[0], os.path.relpath(os.path.join(root, f), work))
per_file = {}
for root, _, files in os.walk(work):
    for f in sorted(files):
        if not f.endswith(".gcno"):
            continue
        stem = f[:-5]
        ran = os.path.exists(os.path.join(root, stem + ".gcda"))
        r = subprocess.run(["gcov", "-n", "-o", ".", f], capture_output=True, text=True, cwd=root)
        m = re.search(r"Lines executed:([\d.]+)% of (\d+)", r.stdout)
        if not m:
            continue
        n = int(m.group(2))
        done = round(float(m.group(1)) * n / 100) if ran else 0
        rel = os.path.relpath(root, work)
        per_file[os.path.join(rel, stem) if rel != "." else src.get(stem, stem)] = (done, n)


def area(path):
    p = path.split(os.sep)
    return os.sep.join(p[:2]) if len(p) > 2 else p[0]


tot = collections.defaultdict(lambda: [0, 0, 0, 0])
for p, (d, n) in per_file.items():
    t = tot[area(p)]
    t[0] += d; t[1] += n; t[2] += 1; t[3] += d > 0
with open(out, "w") as fh:
    fh.write(f"{'area':45s} {'files run':>9s} {'files':>6s} {'lines run':>10s} {'lines':>8s}\n")
    for a, (d, n, nf, nr) in sorted(tot.items(), key=lambda kv: -kv[1][0]):
        fh.write(f"{a:45s} {nr:9d} {nf:6d} {d:10d} {n:8d}\n")
    D = sum(v[0] for v in tot.values()); N = sum(v[1] for v in tot.values())
    fh.write(f"{'TOTAL':45s} {'':9s} {'':6s} {D:10d} {N:8d}\n\nper file (lines run / executable lines):\n")
    for p, (d, n) in sorted(per_file.items()):
        if d:
            fh.write(f"{d:7d} {n:7d}  {p}\n")
print(open(out).read().split("\n\n")[0])
