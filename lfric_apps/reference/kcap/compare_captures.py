#!/usr/bin/env python3
"""Finds where the port's lfric_atm physics first departs from the Fortran's,
by comparing the port's kernel-call captures (LFRIC_KCAP_DIR; written by
kcap::call in the order of <dir>/sequence.txt) with the Fortran's
(reference/atm/<case>/kcap), argument by argument, bit for bit.

usage: compare_captures.py <port capture dir> <fortran capture dir> [--all] [--rank R]

With --rank R, compares the files of rank R of a multi-rank run (<key>_<n>_r<R>_{in,out}.bin).

For each call in the port's order: the inputs, then the outputs. Stops at the
first call that differs (with --all, reports every call). An input that
differs points at the integration (a field not set up as the Fortran does, a
missing step before the call); an output that differs with identical inputs
points at the kernel port itself.
"""
import os
import struct
import sys

TYPES = {1: ("d", 8), 2: ("f", 4), 3: ("i", 4), 4: ("q", 8), 5: ("i", 4)}


def read(path):
    with open(path, "rb") as f:
        if f.read(8) != b"KCAP0001":
            raise SystemExit(f"not a capture: {path}")
        (n,) = struct.unpack("<i", f.read(4))
        out = {}
        for _ in range(n):
            name = f.read(48).decode().strip()
            t, r, a, b, c = struct.unpack("<5i", f.read(20))
            code, size = TYPES[t]
            raw = f.read(a * b * c * size)
            out[name] = (t, raw, code, size)
        return out


def compare(port, fortran, label):
    bad = []
    for name, (t, raw, code, size) in fortran.items():
        if name not in port:
            bad.append(f"  {name}: not passed by the port")
            continue
        pt, praw, _, _ = port[name]
        if pt != t or len(praw) != len(raw):
            bad.append(f"  {name}: type/size differ (port {pt}/{len(praw)//size}, fortran {t}/{len(raw)//size})")
            continue
        if praw == raw:
            continue
        nval = len(raw) // size
        diffs = [i for i in range(nval) if praw[i * size:(i + 1) * size] != raw[i * size:(i + 1) * size]]
        first = []
        for i in diffs[:3]:
            fv = struct.unpack("<" + code, raw[i * size:(i + 1) * size])[0]
            pv = struct.unpack("<" + code, praw[i * size:(i + 1) * size])[0]
            first.append(f"[{i + 1}] fortran {fv!r} port {pv!r}")
        bad.append(f"  {name}: {len(diffs)} of {nval} differ; " + "; ".join(first))
    if bad:
        print(f"{label}: DIFFERS")
        print("\n".join(bad))
    return not bad


def main():
    pdir, fdir = sys.argv[1], sys.argv[2]
    show_all = "--all" in sys.argv
    rtag = f"_r{sys.argv[sys.argv.index('--rank') + 1]}" if "--rank" in sys.argv else ""
    seq = [l.split() for l in open(os.path.join(pdir, "sequence.txt")) if l.strip()]
    ok_all = True
    for key, n in seq:
        for which in ("in", "out"):
            pf = os.path.join(pdir, f"{key}_{n}{rtag}_{which}.bin")
            ff = os.path.join(fdir, f"{key}_{n}{rtag}_{which}.bin")
            if not os.path.exists(ff):
                print(f"{key} call {n} {which}: no Fortran capture")
                continue
            ok = compare(read(pf), read(ff), f"{key} call {n} {which}")
            if ok:
                print(f"{key} call {n} {which}: identical")
            else:
                ok_all = False
                if not show_all:
                    return 1
    return 0 if ok_all else 1


if __name__ == "__main__":
    sys.exit(main())
