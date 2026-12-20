#!/usr/bin/env python3
"""Clones the repositories in dependencies.yaml beside this one (../<name>) and checks out each one's ref.

usage: fetch_dependencies.py [--update]
  A checkout that is already there is left alone, unless --update: then the ref is fetched and checked out
  (refused if the checkout has local changes). Entries with a blank source are used as they are (../<name>).
No PyYAML needed: the file is the flat "name: / source: / ref:" format of the Fortran's dependencies.yaml."""
import os
import subprocess
import sys

apps = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
parent = os.path.dirname(apps)


def read_dependencies(path):
    deps, name = {}, None
    for line in open(path):
        line = line.split("#", 1)[0].rstrip()
        if not line.strip():
            continue
        if not line[0].isspace() and line.endswith(":"):
            name = line[:-1].strip()
            deps[name] = {"source": "", "ref": ""}
        elif name and ":" in line:
            key, value = line.strip().split(":", 1)
            deps[name][key.strip()] = value.strip()
    return deps


def git(*args, cwd=None):
    subprocess.run(["git", *args], cwd=cwd, check=True)


def main():
    update = "--update" in sys.argv[1:]
    deps = read_dependencies(os.path.join(apps, "dependencies.yaml"))
    for name, d in deps.items():
        if name == "lfric_apps":
            continue
        where = os.path.join(parent, name)
        if not d["source"]:
            print(f"{name}: no source, using {where}" + ("" if os.path.isdir(where) else " (missing)"))
            continue
        if not os.path.isdir(where):
            print(f"{name}: cloning {d['source']} into {where}")
            git("clone", "--quiet", d["source"], where)
        elif not update:
            print(f"{name}: {where} is there (use --update to move it to {d['ref'] or 'the default branch'})")
            continue
        else:
            if subprocess.run(["git", "diff", "--quiet", "HEAD"], cwd=where).returncode != 0:
                sys.exit(f"{name}: {where} has local changes, not updating it")
            git("fetch", "--quiet", "origin", cwd=where)
        if d["ref"]:
            git("-c", "advice.detachedHead=false", "checkout", "--quiet", d["ref"], cwd=where)
            print(f"{name}: at {d['ref']}")


if __name__ == "__main__":
    main()
