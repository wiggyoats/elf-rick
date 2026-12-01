#!/usr/bin/env python3
"""Compare a run of the C++/Kokkos port with the Fortran reference run.

usage: compare.py <fortran_log> <fortran_checksum_file> <port_log> <port_checksum_file>

Compares, as text, every log line that reports a number computed from the
model state: field minima and maxima, and the residuals the iterative solvers
print. Compares each checksum as a 64-bit pattern. Exit status 0 only if all
of them are identical.
"""
import re
import struct
import sys

# Messages that carry model numbers. Timestamps, rank tags and everything
# else (set-up chatter, timings) are ignored.
NUMERIC = re.compile(r"^\s*(Min/max |bicgstab\[|bicgstab starting|bicgstab:converged|bicgstab: NOT|"
                     r"bicgstab converged in 0|GCR |BLOCK_GCR |Intermediate BLOCK_GCR |Residual in |loop indices |"
                     r"Precondition only error|Transport: |chebyshev\[|Field Min/max |L2 of |Conservation: |"
                     r"excess count = |degeneracy = |at level = |at height = |at latitude = |at longitude = )")


def numeric_lines(path):
    out = []
    with open(path, errors="replace") as fh:
        for line in fh:
            m = re.match(r"^[0-9.+]+:(?:P\d+:)?(S\d+:)?(?:INFO |DEBUG|WARN |TRACE)\s*: ?(.*)$", line.rstrip("\n"))
            if m and NUMERIC.match(m.group(2)):
                out.append((m.group(1) or "", m.group(2).strip()))
    return out


def checksums(path):
    out = []
    with open(path) as fh:
        for line in fh:
            if "=" in line:
                name, value = line.rsplit("=", 1)
                out.append((name.strip(), value.strip()))
    return out


def as_double(hex16):
    return struct.unpack(">d", bytes.fromhex(hex16.zfill(16)))[0]


def ignore_patterns(reference_sums):
    """Patterns in <reference dir>/compare_ignore.txt (one regex per line, #
    comments): log lines whose message matches are left out of both logs. For
    Fortran lines that print uninitialised memory (JOURNAL.md, Finding 18)."""
    import os
    path = os.path.join(os.path.dirname(os.path.abspath(reference_sums)), "compare_ignore.txt")
    if not os.path.exists(path):
        return []
    with open(path) as fh:
        return [re.compile(l.strip()) for l in fh if l.strip() and not l.lstrip().startswith("#")]


def main():
    f_log, f_sum, p_log, p_sum = sys.argv[1:5]
    ref, port = numeric_lines(f_log), numeric_lines(p_log)
    ignore = ignore_patterns(f_sum)
    if ignore:
        keep = lambda lines: [l for l in lines if not any(p.match(l[1]) for p in ignore)]
        ref, port = keep(ref), keep(port)
    same = 0
    first = None
    for a, b in zip(ref, port):
        if a == b:
            same += 1
        elif first is None:
            first = (a, b)
    print(f"Numeric log lines: reference {len(ref)}, port {len(port)}, identical {same}")
    if first:
        print(f"  first difference at {first[0][0] or 'start-up'}\n    fortran: {first[0][1]}\n    port:    {first[1][1]}")
    ok = len(ref) == len(port) == same and len(ref) > 0

    c_ref, c_port = checksums(f_sum), checksums(p_sum)
    if len(c_ref) != len(c_port) or not c_ref:
        print(f"Checksum files differ in length: fortran {len(c_ref)}, port {len(c_port)}")
        ok = False
    for (name, a), (_, b) in zip(c_ref, c_port):
        va, vb = as_double(a), as_double(b)
        rel = abs(vb - va) / abs(va) if va == va and va != 0 else (0.0 if va == vb else float("nan"))
        label = name.replace("Inner product checksum ", "")
        print(f"Checksum {label}: fortran {a}  port {b}  relative difference {rel:.3e}")
        ok = ok and a == b
    print("RESULT: " + ("IDENTICAL" if ok else "DIFFERENT"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
