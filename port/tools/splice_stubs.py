#!/usr/bin/env python3
"""Fill "not ported" stubs of translated files from a fresh translation, keeping every hand edit.

usage: splice_stubs.py <fresh file> <current file> [--dry]

The f2c translators turn Fortran lines that did not run in the coverage case into
    throw std::runtime_error("<routine>: lines A-B not ported (not run in the ... reference)");
(or "line N not ported (...)" for statements they cannot translate). The files in src/ have been
hand-edited since they were generated, so they cannot simply be regenerated. Translate the same root
afresh with the coverage of a case that runs those lines (F2C_CAT=reference/kcap/annotate_case.sh
COVCASE=<case>), then run this on each pair: a block of the current file is replaced by the fresh
file's block only when every line of the current block is a stub (the throw, and the
/* F2C-UNSUPPORTED ... */ comment before it) and the fresh block is not the same stub. Every other
difference (hand edits, other cases' fills) is left alone and counted under "kept".
"""
import difflib
import re
import sys

STUB = re.compile(r'^\s*(throw std::runtime_error\("[^"]*: lines? [0-9-]+ not ported[^"]*"\);|/\* F2C-UNSUPPORTED .*\*/)\s*$')


def splice(fresh, cur):
    a = open(cur).read().split('\n')
    b = open(fresh).read().split('\n')
    sm = difflib.SequenceMatcher(None, a, b, autojunk=False)
    out, filled, kept = [], 0, 0
    for op, i1, i2, j1, j2 in sm.get_opcodes():
        if op == 'equal':
            out += a[i1:i2]
            continue
        cur_blk, new_blk = a[i1:i2], b[j1:j2]
        if (op == 'replace' and cur_blk and all(STUB.match(l) for l in cur_blk)
                and not all(STUB.match(l) for l in new_blk)):
            out += new_blk
            filled += 1
        else:
            out += cur_blk
            if op != 'insert' or new_blk:
                kept += 1
    return '\n'.join(out), filled, kept


def main():
    args = [x for x in sys.argv[1:] if not x.startswith('--')]
    fresh, cur = args
    text, filled, kept = splice(fresh, cur)
    print('%s: %d stubs filled, %d other differences kept' % (cur, filled, kept))
    if filled and '--dry' not in sys.argv:
        open(cur, 'w').write(text)


if __name__ == '__main__':
    main()
