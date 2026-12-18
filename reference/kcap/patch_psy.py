#!/usr/bin/env python3
"""Add kernel-argument capture (kcap_mod) to the PSy layer of an lfric_atm
working tree (reference/kcap/README.md).

usage: patch_psy.py <working dir> <manifest.json> [kernel ...]

Without kernel names it patches every call of a kernel whose module sits at
the top of <working>/kernel (the physics interface kernels) or in kernel/stph. Every chosen call
gets a kcap 'in' record of all its arguments before it (before the cell loop
around it, for per-cell kernels) and an 'out' record after it (after the loop).
Map arguments sliced per cell, map(:,cell), are recorded whole. Literal
arguments are not recorded; the manifest lists every argument in order, with
its source text, the recorded name, and whether it is a literal, plus the
loop bounds of per-cell kernels (recorded as scalars kcap_loop_start/stop).
The edited files are written in place; originals are kept as <file>.orig.
"""
import json
import os
import re
import sys

work, manifest_path = sys.argv[1], sys.argv[2]
wanted = set(sys.argv[3:])
if not wanted:
    # the physics interface kernels, and the stochastic physics kernels (kernel/stph)
    wanted = {re.sub(r"_kernel_mod$", "", os.path.splitext(f)[0])
              for d in ("kernel", os.path.join("kernel", "stph"))
              for f in os.listdir(os.path.join(work, d)) if re.search(r"\.[fF]90$", f)}

CALL = re.compile(r"^(\s*)call\s+([a-z0-9_]+)_code\s*\(", re.I)
RANGE = re.compile(r"^([a-z_][a-z0-9_]*)\s*\(\s*[^,():]+:[^,():]+\)$", re.I)  # array section a(lo:hi)
IDENT = re.compile(r"^[a-z_][a-z0-9_]*$", re.I)
COMP = re.compile(r"^([a-z_][a-z0-9_]*)_proxy%data$", re.I)
SLICE = re.compile(r"^([a-z_][a-z0-9_]*)\s*\(\s*:\s*,\s*cell\s*\)$", re.I)
# per-cell stencil arguments, recorded whole: name(cell) (the stencil sizes) and name(:,:,cell) (the dofmaps)
SLICE_STENCIL = re.compile(r"^([a-z_][a-z0-9_]*_stencil_(?:size|dofmap))\s*\(\s*(?::\s*,\s*:\s*,\s*)?cell\s*\)$", re.I)


def split_args(s):
    out, depth, cur = [], 0, ""
    for ch in s:
        if ch == "(":
            depth += 1
        elif ch == ")":
            depth -= 1
        if ch == "," and depth == 0:
            out.append(cur.strip())
            cur = ""
        else:
            cur += ch
    if cur.strip():
        out.append(cur.strip())
    return out


def kernel_of(name):
    # kernel names in calls are <kernel>_code; the kernel file is <kernel>_kernel_mod. A few kernels call
    # <kernel>_kernel_code (orographic_drag_kernel_code): they are keyed by the kernel file's name.
    if name not in wanted and name.endswith("_kernel") and name[: -len("_kernel")] in wanted:
        return name[: -len("_kernel")]
    return name


sites = []
for root, _, files in os.walk(work):
    for f in files:
        if f.endswith("_psy.f90") or (f.startswith("psykal_lite") and f.endswith(".f90")):
            sites.append(os.path.join(root, f))

calls_by_kernel = {}
patched = {}
for path in sorted(sites):
    src = open(path + ".orig" if os.path.exists(path + ".orig") else path).read().split("\n")
    i = 0
    edits = []  # (line index to insert before, text)
    invoke = None
    while i < len(src):
        line = src[i]
        m_sub = re.match(r"^\s*subroutine\s+([a-z0-9_]+)", line, re.I)
        if m_sub:
            invoke = m_sub.group(1)
        m = CALL.match(line)
        if not m or kernel_of(m.group(2).lower()) not in wanted:
            i += 1
            continue
        kernel = kernel_of(m.group(2).lower())
        # gather the whole statement
        def nocomment(t):  # a trailing ! comment (no quoted strings in these calls)
            return t.split("!", 1)[0] if "!" in t and "'" not in t and '"' not in t else t
        j, stmt = i, nocomment(line)
        while stmt.rstrip().endswith("&"):
            j += 1
            if src[j].strip() == "" or src[j].lstrip().startswith("!"):  # comment lines inside the statement
                continue
            stmt = stmt.rstrip()[:-1] + nocomment(src[j]).lstrip().lstrip("&")
        if ")" not in stmt:
            raise SystemExit(f"{path}:{i+1}: cannot parse the call: {stmt[:200]}")
        args_txt = stmt[stmt.index("(") + 1: stmt.rindex(")")]
        args = []
        for a in split_args(args_txt):
            ms = SLICE.match(a)
            mst = SLICE_STENCIL.match(a)
            if ms:
                args.append({"expr": a, "name": ms.group(1), "literal": False, "per_cell": True})
            elif mst:
                args.append({"expr": a, "name": mst.group(1), "literal": False, "per_cell": True, "stencil": True})
            elif RANGE.match(a):  # a section such as cell_index(l_bound:u_bound): recorded as the section
                args.append({"expr": a, "name": RANGE.match(a).group(1), "literal": False, "per_cell": False})
            elif COMP.match(a):
                args.append({"expr": a, "name": COMP.match(a).group(1), "literal": False, "per_cell": False})
            elif IDENT.match(a):
                args.append({"expr": a, "name": a, "literal": False, "per_cell": False})
            else:
                args.append({"expr": a, "name": None, "literal": True, "per_cell": False})
        # per-cell loop around the call?
        k = i - 1
        while k >= 0 and src[k].strip() == "":
            k -= 1
        loop = None
        mdo = re.match(r"^\s*do\s+cell\s*=\s*([a-z0-9_]+)\s*,\s*([a-z0-9_%]+(?:\(\))?)", src[k], re.I)
        if mdo:
            e = j + 1
            while not re.match(r"^\s*end\s*do", src[e], re.I):
                if CALL.match(src[e]):
                    raise SystemExit(f"{path}:{e+1}: several kernels in one cell loop; not handled")
                e += 1
            before, after = k, e + 1
            loop = {"start": mdo.group(1), "stop": mdo.group(2)}
        else:
            before, after = i, j + 1
        ind = m.group(1)
        site = os.path.relpath(path, work) + ":" + (invoke or "?")
        calls_by_kernel.setdefault(kernel, []).append(site)
        key_placeholder = f"@@KEY:{kernel}:{len(calls_by_kernel[kernel])}@@"
        names = []
        seen = set()
        for a in args:
            if not a["literal"] and a["name"].lower() not in seen:
                seen.add(a["name"].lower())
                names.append((a["name"], a["name"] if a["per_cell"] else a["expr"]))

        def block(which):
            out = [f"{ind}call kcap_begin('{key_placeholder}', '{which}')"]
            if loop:
                out.append(f"{ind}call kcap_put('kcap_loop_start', {loop['start']})")
                out.append(f"{ind}call kcap_put('kcap_loop_stop', {loop['stop']})")
            for n, e in names:
                out.append(f"{ind}call kcap_put('{n}', {e})")
            out.append(f"{ind}call kcap_end()")
            return "\n".join(out)

        edits.append((before, block("in")))
        edits.append((after, block("out")))
        patched.setdefault(path, {"edits": edits, "src": src})
        patched[path]["calls"] = patched[path].get("calls", []) + [
            {"kernel": kernel, "key": key_placeholder, "site": site, "loop": loop, "args": args}]
        i = j + 1

manifest = {}
for path, p in patched.items():
    src, edits = p["src"], p["edits"]
    text = []
    by_line = {}
    used = False
    for ln, t in edits:
        by_line.setdefault(ln, []).append(t)
    for n, line in enumerate(src):
        for t in by_line.get(n, []):
            text.append(t)
        text.append(line)
        if re.match(r"^\s*module\s+[a-z0-9_]+\s*$", line, re.I) and not used:
            used = True
            text.append("  use kcap_mod, only: kcap_begin, kcap_end, kcap_put")
    out = "\n".join(text)
    for c in p["calls"]:
        n = calls_by_kernel[c["kernel"]]
        key = c["kernel"] if len(n) == 1 else f"{c['kernel']}.{n.index(c['site']) + 1}"
        out = out.replace(c["key"], key)
        manifest[key] = {"kernel": c["kernel"], "site": c["site"], "loop": c["loop"], "args": c["args"]}
    if not os.path.exists(path + ".orig"):
        os.rename(path, path + ".orig")
    open(path, "w").write(out)

json.dump(manifest, open(manifest_path, "w"), indent=1, sort_keys=True)
print(f"patched {len(patched)} files, {len(manifest)} kernel call sites")
