#!/usr/bin/env python3
"""Set or add keys in a Fortran namelist file written by make_rose_stem_atm_case.py.

usage: nml_patch.py <configuration.nml> group.key=value [group.key=value ...]
A key's value may run over continuation lines (lines that do not start a new "key=");
a patched key's continuation lines are replaced.  A key not in the group is added;
a group not in the file is appended.  Use group.key=- to delete a key.
"""
import re
import sys

path, specs = sys.argv[1], sys.argv[2:]
lines = open(path).read().split("\n")
if lines and lines[-1] == "":
    lines.pop()


def find_group(name):
    for i, l in enumerate(lines):
        if l.strip().lower() == "&" + name:
            j = i + 1
            while lines[j].strip() != "/":
                j += 1
            return i, j
    return None


key_re = re.compile(r"^\s*(\w+(\([^)]*\))?)\s*=")
for spec in specs:
    lhs, val = spec.split("=", 1)
    group, key = lhs.split(".", 1)
    g = find_group(group)
    if g is None:
        lines += ["&" + group, "/"]
        g = find_group(group)
    start, end = g
    k0 = None
    for i in range(start + 1, end):
        m = key_re.match(lines[i])
        if m and m.group(1) == key:
            k0 = i
            break
    new = [] if val == "-" else [f"{key}={val},"]
    if k0 is None:
        lines[end:end] = new
    else:
        k1 = k0 + 1
        while k1 < end and not key_re.match(lines[k1]):
            k1 += 1
        lines[k0:k1] = new
open(path, "w").write("\n".join(lines) + "\n")
