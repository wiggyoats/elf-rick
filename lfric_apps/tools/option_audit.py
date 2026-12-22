#!/usr/bin/env python3
"""Lists every namelist option of the Fortran model beside what the port does with it.

For each option of the Fortran configuration modules (*_config_mod.f90, generated from the metadata, in the application's
working directory) it finds: the values of an enumeration, the Fortran source lines that use the option, the port's source lines
that name it, the enumeration values the port never names, and the values set in the reference cases (and, with --suite, in a
directory of suite configurations made with reference/scripts/make_rose_stem_atm_case.py).

It cannot tell whether an option the port reads is used as the Fortran uses it: "named" means that the option's name stands as a
string in a port source that also names its group. The conclusions, drawn by reading, are in OPTION_AUDIT.md.

usage: option_audit.py <Fortran working dir>[,<another>] [--suite <dir>] [--unnamed | --values | --json <file>]
  --unnamed  only the options the Fortran uses and the port never names
  --values   only the enumerations with values the port never names
"""
import glob
import json
import os
import re
import sys

APPS = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
ROOT = os.path.normpath(os.path.join(APPS, ".."))
SKIP_DIRS = ("/build/", "/tests/", "/reference/")
SKIP_F = re.compile(r"(_config_mod|_nml_mod|_nml_iterator_mod|config_loader_mod|/config_mod)\.f90$")


def join_continuations(text):
    """Logical lines: (first line number, text without comments)."""
    out, cur, start = [], "", 0
    for n, line in enumerate(text.split("\n"), 1):
        s, q = "", None
        for ch in line:
            if q:
                q = None if ch == q else q
            elif ch in "'\"":
                q = ch
            elif ch == "!":
                break
            s += ch
        s = s.strip()
        if not s:
            continue
        if not cur:
            start = n
        cur += " " + s.lstrip("&")
        if cur.endswith("&"):
            cur = cur[:-1]
            continue
        out.append((start, cur.strip()))
        cur = ""
    return out


def options_of(path):
    text = open(path, errors="replace").read()
    group = re.search(r"listname = '(\w+)'", text)
    if not group:
        return None, {}
    opts = {}
    for m in re.finditer(r"^\s*(real|integer|logical|character)\s*\(([^)]*)\)\s*,\s*public\s*,\s*protected\s*(,[^:]*)?::\s*(\w+)", text, re.M):
        opts[m.group(4).lower()] = {"type": m.group(1), "name": m.group(4), "values": []}
    for m in re.finditer(r"::\s*(\w+)_key\(\d+\)\s*&?\s*=\s*\[character\(len=str_def\) ::(.*?)\]", text, re.S):
        if m.group(1).lower() in opts:
            opts[m.group(1).lower()]["values"] = re.findall(r"'([^']*)'", m.group(2))
            opts[m.group(1).lower()]["type"] = "enumeration"
    names = re.search(r"^\s*namelist /\w+/(.*?)\n\s*\n", text, re.S | re.M)
    listed = set(re.findall(r"\w+", names.group(1).lower())) if names else set(opts)
    for o in opts:
        opts[o]["derived"] = o not in listed
    return group.group(1).lower(), opts


def fortran_uses(dirs, groups):
    """(group, option) -> ["file:line: text"] outside the configuration modules."""
    uses, through_object = {}, {}
    seen = set()
    for d in dirs:
        for path in sorted(glob.glob(d + "/**/*.f90", recursive=True)):
            rel = os.path.relpath(path, d)
            if SKIP_F.search("/" + rel) or "/configuration/" in "/" + rel or rel in seen:
                continue
            seen.add(rel)
            text = open(path, errors="replace").read()
            if "_config_mod" not in text.lower() and "config" not in text.lower():
                continue
            lines = join_continuations(text)
            local = {}
            for n, l in lines:
                m = re.match(r"use\s*(?:,\s*intrinsic\s*::)?\s*(\w+)_config_mod\s*,\s*only\s*:\s*(.*)", l, re.I)
                if m and m.group(1).lower() in groups:
                    for item in m.group(2).split(","):
                        a = [x.strip().lower() for x in item.split("=>")]
                        if a[-1] in groups[m.group(1).lower()]:
                            local.setdefault(a[0], set()).add((m.group(1).lower(), a[-1]))
            pat = re.compile(r"\b(%s)\b" % "|".join(map(re.escape, local)), re.I) if local else None
            for n, l in lines:
                if re.match(r"use\b", l, re.I):
                    continue
                if pat:
                    for w in set(x.lower() for x in pat.findall(l)):
                        for key in local[w]:
                            uses.setdefault(key, []).append("%s:%d: %s" % (rel, n, l[:160]))
                for g, o in set(re.findall(r"%\s*(\w+)\s*%\s*(\w+)\s*\(\s*\)", l)):
                    if o.lower() in groups.get(g.lower(), {}):
                        uses.setdefault((g.lower(), o.lower()), []).append("%s:%d: %s" % (rel, n, l[:160]))
                # (a namelist object under another name: config%x%y() of a pointer, an iterator's instance)
                for o in set(x.lower() for x in re.findall(r"%\s*(\w+)\s*\(\s*\)", l)):
                    for g in groups:
                        if o in groups[g] and re.search(r"\b%s(_nml|\b)" % g, text, re.I):
                            through_object.setdefault((g, o), []).append("%s:%d: %s" % (rel, n, l[:160]))
                for o in re.findall(r"get_value\s*\(\s*['\"](\w+)['\"]", l):
                    for g in groups:
                        if o.lower() in groups[g] and re.search(r"['\"]%s['\"]" % g, text, re.I):
                            uses.setdefault((g, o.lower()), []).append("%s:%d: %s" % (rel, n, l[:160]))
    for k, v in through_object.items():
        uses.setdefault(k, v)
    return uses


def port_sources():
    out = {}
    for top in ("lfric_apps", "lfric_core", "jules", "casim", "socrates", "ukca"):
        for ext in ("cpp", "hpp", "inc"):
            for p in glob.glob(os.path.join(ROOT, top) + "/**/*." + ext, recursive=True):
                if any(s in p for s in SKIP_DIRS):
                    continue
                t = open(p, errors="replace").read()
                out[os.path.relpath(p, ROOT)] = re.sub(r"//[^\n]*", "", t)
    return out


def read_nml(path):
    vals, group = {}, None
    for line in open(path, errors="replace"):
        s = line.split("!")[0].strip()
        if s.startswith("&"):
            group = s[1:].strip().lower()
        elif s == "/":
            group = None
        elif group and "=" in s:
            k, v = s.split("=", 1)
            vals.setdefault((group, k.strip().lower().split("(")[0]), set()).add(v.strip().rstrip(",").strip("'\""))
    return vals


def audit(dirs, suite):
    groups = {}
    for d in dirs:
        for p in glob.glob(d + "/**/*_config_mod.f90", recursive=True):
            g, o = options_of(p)
            if g:
                groups.setdefault(g, {}).update({k: v for k, v in o.items() if k not in groups.get(g, {})})
    uses = fortran_uses(dirs, groups)
    src = port_sources()
    literals = {p: set(re.findall(r'"((?:[^"\\\n]|\\.)*)"', t)) for p, t in src.items()}
    cases = {}
    for label, paths in (("reference", glob.glob(APPS + "/reference/**/configuration.nml", recursive=True)),
                         ("suite", glob.glob(suite + "/*/configuration.nml") if suite else [])):
        cases[label] = {}
        for p in paths:
            for k, v in read_nml(p).items():
                for x in v:
                    cases[label].setdefault(k, {}).setdefault(x, []).append(os.path.basename(os.path.dirname(p)))
    rows = []
    for g in sorted(groups):
        for o in sorted(groups[g]):
            opt = groups[g][o]
            files = [p for p in literals if any(x.lower() == o for x in literals[p]) and any(x.lower() == g for x in literals[p])]
            files = files or [p + " (group not named)" for p in literals if any(x.lower() == o for x in literals[p])]
            where = []
            for p in files:
                q = p.split(" (")[0]
                for n, l in enumerate(src[q].split("\n"), 1):
                    if re.search(r'"%s"' % re.escape(o), l, re.I):
                        where.append("%s:%d: %s" % (p, n, l.strip()[:170]))
            # (read as "group", "option" in one call: otherwise the group is a variable, or the name is another group's option)
            pair = any(re.search(r'"%s"\s*,\s*"%s"' % (re.escape(g), re.escape(o)), src[p.split(" (")[0]], re.I) for p in files)
            text_lits = set().union(*[literals[p.split(" (")[0]] for p in files]) if files else set()
            unnamed = [v for v in opt["values"] if v not in text_lits]
            rows.append({"group": g, "option": opt["name"], "type": opt["type"], "derived": opt["derived"], "values": opt["values"],
                         "fortran": uses.get((g, o), []), "port": where, "pair": pair, "unnamed_values": unnamed if files else opt["values"],
                         "reference": {k: len(v) for k, v in cases["reference"].get((g, o), {}).items()},
                         "suite": {k: len(v) for k, v in cases["suite"].get((g, o), {}).items()}})
    return rows


def main():
    a = sys.argv[1:]
    suite = a[a.index("--suite") + 1] if "--suite" in a else None
    rows = audit(a[0].split(","), suite)
    if "--json" in a:
        json.dump(rows, open(a[a.index("--json") + 1], "w"), indent=1)
        return
    if "--unnamed" in a:
        rows = [r for r in rows if r["fortran"] and not r["port"] and not r["derived"]]
    if "--values" in a:
        rows = [r for r in rows if r["fortran"] and r["port"] and r["unnamed_values"]]
    for r in rows:
        print("%s:%s\t%s\tfortran %d\tport %d\tunnamed %s\treference %s\tsuite %s" % (
            r["group"], r["option"], r["type"], len(r["fortran"]), len(r["port"]), ",".join(r["unnamed_values"]),
            dict(list(r["reference"].items())[:6]), dict(list(r["suite"].items())[:6])))


if __name__ == "__main__":
    main()
