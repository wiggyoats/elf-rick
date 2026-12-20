#!/usr/bin/env python3
"""Turn a Rose app configuration into a Fortran namelist file.

usage: rose_app_to_namelist.py <app dir> <opt name>... > configuration.nml

Reads <app dir>/rose-app.conf, applies opt/rose-app-<opt>.conf for each opt in
order, and writes the active [namelist:...] sections the app asks for. Settings and sections
marked ignored ("!" or "!!") are left out, as Rose does. Environment variables
and multi-line values are passed through unchanged.
"""
import re
import sys


def read(path, sections, ignored):
    current = None
    last_key = None
    with open(path) as fh:
        for raw in fh:
            line = raw.rstrip("\n")
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            m = re.match(r"^\[(!{0,2})(.*)\]$", line)
            if m:
                name = m.group(2)
                current = name
                last_key = None
                sections.setdefault(name, {})
                ignored[name] = bool(m.group(1))
                continue
            if current is None:
                continue
            if line[0] in " \t" and last_key is not None:  # continuation
                value = line.strip()
                if value.startswith("="):
                    value = value[1:]
                sections[current][last_key][1] += value
                continue
            m = re.match(r"^(!{0,2})([^=]+?)\s*=(.*)$", line)
            if m:
                last_key = m.group(2).strip()
                sections[current][last_key] = [bool(m.group(1)), m.group(3).strip()]


def main():
    app = sys.argv[1]
    sections, ignored = {}, {}
    read(f"{app}/rose-app.conf", sections, ignored)
    for opt in sys.argv[2:]:
        read(f"{app}/opt/rose-app-{opt}.conf", sections, ignored)
    # The app's [file:configuration.nml] entry lists which namelists go in the
    # file, optional ones in parentheses. Without it, write every active one.
    wanted = None
    source = sections.get("file:configuration.nml", {}).get("source")
    if source:
        wanted = [w.strip("()") for w in re.split(r"[\s=]+", source[1]) if w.strip("()")]
    names = wanted if wanted is not None else [n for n in sections if n.startswith("namelist:")]
    for name in names:
        if name not in sections or not name.startswith("namelist:") or ignored.get(name):
            continue
        print(f"&{name.split(':', 1)[1]}")
        for key, (is_ignored, value) in sections[name].items():
            if not is_ignored:
                print(f"{key}={value},")
        print("/")


if __name__ == "__main__":
    main()
