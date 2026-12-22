#!/usr/bin/env python3
"""Generates applications/gungho_model/atm_access.inc: which fields each physics call reads and which it may change.

For every call site of atm_sites.inc and of atm_fields.cpp's hand_site_table, one letter per argument, in their order: r (only
read), w (may be written; it counts as read too, since a kernel sets only its own cells and levels) and - for a scalar.

A field is r only if the kernel's metadata says GH_READ and the dummy argument of its code is intent(in). The metadata alone is not
enough: nothing holds a kernel to it, and some write what they declare GH_READ (UPSTREAM_ISSUES N70, N71); the compiler does hold it to
intent(in). (An intent(inout) argument that is never written counts as written, which only costs a transfer.) A call whose metadata or
dummy arguments cannot be matched with the site's arguments, or that has several differing sources, is left out, and the store then takes
every field of it as written.

usage: gen_atm_access.py [--source DIR] [--check]    DIR: the Fortran lfric_apps (default reference/src/lfric_apps, or $LFRIC_APPS_SRC)
"""
import argparse
import os
import re
import sys

APPS = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
APP = os.path.join(APPS, "applications", "gungho_model")
OUT = os.path.join(APP, "atm_access.inc")
WRITTEN = {}  # kernel -> its arguments with GH_READ metadata that are not intent(in)
ACCESS = {"GH_READ": "r", "GH_WRITE": "w", "GH_READWRITE": "w", "GH_INC": "w", "GH_READINC": "w"}


def sites():
    """[(call site, [type of each argument])]; type 0 is a scalar."""
    out = []
    for f in ("atm_sites.inc", "atm_fields.cpp"):
        t = open(os.path.join(APP, f)).read()
        for m in re.finditer(r'^ \{"([\w.]+)", \{\n(.*?)^ \}\}', t, re.M | re.S):
            rows = re.findall(r'\{"[^"]*", "[^"]*", "[^"]*", (\d+), \d+, \d+, "[^"]*"\}', m.group(2))
            if rows:
                out.append((m.group(1), [int(r) for r in rows]))
    return out


def kernel_files(source):
    files = {}
    for d, _, names in os.walk(source):
        for n in names:
            m = re.fullmatch(r"(\w+)_kernel_mod\.[xX]?[fF]90", n)
            if m:
                files.setdefault(m.group(1).lower(), []).append(os.path.join(d, n))
    return files


def split_commas(s):
    parts, depth, cur = [], 0, ""
    for c in s:
        depth += (c == "(") - (c == ")")
        if c == "," and depth == 0:
            parts.append(cur.strip())
            cur = ""
        else:
            cur += c
    return parts + [cur.strip()]


def dummies(s):
    """[(name, is an array, is intent(in))] of the dummy arguments of the kernel's code that belong to its metadata's arguments: without
    nlayers and the cell counts, the stencils, and the ndf, undf and map of each space."""
    names = {m.lower() for m in re.findall(r"procedure\s*,\s*(?:public\s*,\s*)?nopass\s*(?:,\s*public\s*)?::\s*(?:\w+\s*=>\s*)?(\w+)", s, re.I)}
    subs = [m for m in re.finditer(r"^\s*subroutine\s+(\w+)\s*\(", s, re.I | re.M) if m.group(1).lower() in names]
    if len(subs) != 1:
        return None
    end = re.search(r"^\s*end\s+subroutine\s+%s\b" % subs[0].group(1), s, re.I | re.M)
    if not end:
        return None
    text = s[subs[0].end():end.start()]
    args = [x.lower() for x in split_commas(text[:text.index(")")])]
    known = {}
    for line in text.split("\n"):
        m = re.match(r"\s*(real|integer|logical|type|class)\b(.*?)::(.*)$", line, re.I)
        if not m or not re.search(r"\bintent\b|\bpointer\b", m.group(2), re.I):
            continue
        intent = re.search(r"intent\s*\(\s*([\w ]+?)\s*\)", m.group(2), re.I)
        # (a pointer's intent is its association's, not its target's)
        read_only = bool(intent) and intent.group(1).lower() == "in" and not re.search(r"\bpointer\b", m.group(2), re.I)
        shape = re.search(r"\bdimension\s*\(", m.group(2), re.I) is not None
        for d in split_commas(m.group(3)):
            n = re.match(r"(\w+)\s*(\()?", d)
            if n:
                known[n.group(1).lower()] = (shape or n.group(2) is not None, read_only, m.group(1).lower())
    out = []
    for k, a in enumerate(args):
        if a not in known:
            return None
        array, read_only, kind = known[a]
        if kind == "integer" and (re.match(r"(nlayers?|n_profile|ncells?\w*|seg_len\w*|ndf|undf|map)(_|$)", a) or "stencil" in a or
                                  re.match(r"smap_|max_length|dofmap", a) or a in ("cell", "nlayers", "ncells", "ncells_halo", "seg_len")):
            continue
        out.append((a, array, read_only))
    return out


def metadata(path):
    """(is a field, r or w) of each argument (a field vector counts once per component), scalars included."""
    s = re.sub(r"!.*", "", open(path, errors="replace").read())
    s = re.sub(r"^#.*", "", s, flags=re.M)
    s = re.sub(r"&\s*\n\s*&?", "", s)
    m = re.search(r"meta_args\s*\(\s*\d+\s*\)\s*=\s*\(/(.*?)/\)", s, re.S | re.I)
    if not m:
        return None
    out = []
    for a in re.findall(r"arg_type\s*\(((?:[^()]|\([^()]*\))*)\)", m.group(1), re.I):
        parts = [x.strip().upper() for x in a.split(",")]
        n = re.match(r"GH_FIELD\s*\*\s*(\d+)", parts[0])
        access = [x for x in parts if x in ACCESS]
        if len(access) != 1:
            return None
        out += [(parts[0].startswith("GH_FIELD"), ACCESS[access[0]])] * (int(n.group(1)) if n else 1)
    args = dummies(s)
    if args is None or len(args) != len(out) or any(field != array for (field, _), (_, array, _) in zip(out, args)):
        return None
    result = []
    for (field, access), (name, _, read_only) in zip(out, args):
        if field and access == "r" and not read_only:
            WRITTEN.setdefault(os.path.basename(path).split("_kernel_mod")[0], set()).add(name)
        result.append((field, "r" if access == "r" and (read_only or not field) else "w"))
    return result


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--source", default=os.environ.get("LFRIC_APPS_SRC", os.path.join(APPS, "reference", "src", "lfric_apps")))
    p.add_argument("--check", action="store_true")
    a = p.parse_args()
    files = kernel_files(a.source)
    if not files:
        raise SystemExit("no *_kernel_mod files under %s (--source)" % a.source)
    rows, left = [], []
    for key, types in sites():
        found = files.get(key.split(".")[0].lower(), [])
        copies = [metadata(f) for f in found]  # (the source, and PSyclone's working copies of it)
        meta = copies[0] if copies and all(c == copies[0] for c in copies) else None
        if meta is None or len(meta) != len(types) or any(f != (t != 0) for (f, _), t in zip(meta, types)):
            left.append(key)
            continue
        rows.append(' {"%s", "%s"},' % (key, "".join(c if f else "-" for f, c in meta)))
    text = ("// Generated by tools/gen_atm_access.py from the metadata and the dummy arguments of the Fortran kernels: for each call site, a letter per argument (in the\n"
            "// order of the site's rows): r read only, w may be written, - scalar. Left out, so every field counts as written:\n"
            + "".join("//   %s\n" % k for k in left) +
            "static const std::map<std::string, std::string> access_table = {\n" + "\n".join(rows) + "\n};\n")
    if a.check:
        if not os.path.exists(OUT) or open(OUT).read() != text:
            print("atm_access.inc is out of date: run tools/gen_atm_access.py")
            sys.exit(1)
        print("atm_access.inc is up to date")
        return
    open(OUT, "w").write(text)
    print("wrote %d call sites, %d left out: %s" % (len(rows), len(left), " ".join(left)))
    for k, names in sorted(WRITTEN.items()):
        print("  %s: GH_READ but not intent(in), taken as written: %s" % (k, " ".join(sorted(names))))


if __name__ == "__main__":
    main()
