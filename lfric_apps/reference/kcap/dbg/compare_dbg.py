#!/usr/bin/env python3
"""Compares two argument-dump files (f2c_dbg_mod.f90 / science/physics_schemes/um/dbg.hpp format), record by record, and
reports the first records that differ (tag, count, first differing values, bit for bit).
usage: compare_dbg.py <fortran dump> <port dump> [max reports (default 5)] [--all]"""
import struct
import sys

CODES = {1: ('d', 8), 3: ('i', 4), 5: ('i', 4)}


def records(path):
    with open(path, 'rb') as f:
        k = 0
        while True:
            h = f.read(4)
            if len(h) < 4:
                return
            (l,) = struct.unpack('<i', h)
            tag = f.read(l).decode()
            t, n = struct.unpack('<ii', f.read(8))
            code, size = CODES[t]
            raw = f.read(n * size)
            k += 1
            yield k, tag, t, n, code, raw


def main():
    a, b = sys.argv[1], sys.argv[2]
    mx = int(sys.argv[3]) if len(sys.argv) > 3 and sys.argv[3].isdigit() else 5
    show_all = '--all' in sys.argv
    bad = 0
    calls = {}
    for (k, ta, t1, n1, c1, r1), (_, tb, t2, n2, c2, r2) in zip(records(a), records(b)):
        calls[ta] = calls.get(ta, 0) + 1
        if ta != tb or n1 != n2:
            print(f'record {k}: fortran {ta} ({n1}) vs port {tb} ({n2}): the sequences part here')
            return
        if r1 == r2:
            continue
        va = struct.unpack(f'<{n1}{c1}', r1)
        vb = struct.unpack(f'<{n2}{c2}', r2)
        diff = [i for i in range(n1) if r1[i * 8 if c1 == 'd' else i * 4:(i + 1) * (8 if c1 == 'd' else 4)] !=
                r2[i * 8 if c1 == 'd' else i * 4:(i + 1) * (8 if c1 == 'd' else 4)]]
        rel = max((abs(va[i] - vb[i]) / max(abs(va[i]), abs(vb[i]), 1e-300) for i in diff), default=0)
        print(f'record {k}: {ta} (occurrence {calls[ta]}): {len(diff)} of {n1} differ, max rel {rel:.3g}')
        for i in diff[:4]:
            print(f'    [{i + 1}] fortran {va[i]!r}  port {vb[i]!r}')
        bad += 1
        if bad >= mx and not show_all:
            return
    print('no difference' if not bad else '')


main()
