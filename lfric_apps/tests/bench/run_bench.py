#!/usr/bin/env python3
"""At how many columns does each physics kernel on the device beat the host? Runs the global cases glob-aqua and glob-gal10 on
cubed-sphere meshes of several sizes, on the host's threads and with each device switch, checks that every device run gives the
host's fields bit for bit, and writes a table per kernel. README.md beside this file has the steps.

  run_bench.py prepare        makes the meshes and case directories
  run_bench.py plan           lists the runs that are left, with memory estimates (runs nothing)
  run_bench.py run            does them, one gpu_run.py call each; finished runs are kept, so it can be stopped and started again
  run_bench.py table          writes table.md and table.csv from the finished runs

Common options: --cases aqua,gal10  --meshes 12,24,32,48  --switches phys,bl2,...  --threads 8  --out build/bench
"""
import argparse
import collections
import csv
import json
import os
import re
import shutil
import subprocess
import sys

APPS = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
REF = os.path.join(APPS, "reference")

# Layers, and the peak memory of the C12 run on the CPU in MB (tests/test_memory.txt)
CASES = {"aqua": ("glob-aqua", 38, 441), "gal10": ("glob-gal10", 70, 707)}
DEFAULT_MESHES = {"aqua": [12, 24, 32, 48], "gal10": [12, 24, 32, 40]}
BASE_MB = 100  # the part of the peak that does not grow with the mesh (an assumption)
GPU_MB = 7000  # what a run may use of the 8 GB card (the desktop has some of it)

# Time steps of the short and the long run. The kernel times are the differences of the two, so the first calls (allocations, the
# first upload of the constants, loading the kernels) drop out. Even numbers: radiation runs every second step (n_radstep = 2).
STEPS = {12: (2, 14), 24: (2, 10), 32: (2, 8), 40: (2, 6), 48: (2, 6), 96: (2, 4)}


class Switch:
    """A way of running. env: what turns it on; marker: a string of the binary that shows the build has it (None: always there);
    kernels: those it moves to the device, with the marker of each that only some builds have; probe: environment of the
    probe run, which shows what really ran on the device."""

    def __init__(self, name, env, marker, kernels, probe):
        self.name, self.env, self.marker, self.kernels, self.probe = name, env, marker, kernels, probe


PEAKS = {"LFRIC_BDEV_PEAK": "1", "LFRIC_MDEV_PEAK": "1", "LFRIC_CONV_ARENA_REPORT": "1"}


def opt_in(name, variable, kernels, timing=None):
    probe = dict(PEAKS)
    if timing:
        probe[timing] = "1"
    return Switch(name, {"LFRIC_PHYS_DEVICE": "1", variable: "1"}, variable, dict.fromkeys(kernels), probe)


HOST = Switch("host", {"LFRIC_PHYS_DEVICE": "0"}, None, {}, {})
SWITCHES = [
    # on by default in a CUDA build. The convection has no switch of its own: a build that has it runs it whenever the physics may
    # use the device (a LFRIC_CONV_DEVICE, should one be added, is a switch below).
    Switch("phys", {"LFRIC_PHYS_DEVICE": "1"}, None,
           {"bl_exp": None, "bl_imp": None, "pc2_checks": None, "pc2_conv_coupling": None, "conv_gr": "LFRIC_CONV_ARENA_REPORT"}, PEAKS),
    opt_in("conv", "LFRIC_CONV_DEVICE", ["conv_gr"], "LFRIC_CONV_TIMING"),
    opt_in("mphys", "LFRIC_MPHYS_DEVICE", ["mphys"], "LFRIC_MPHYS_TIMING"),
    opt_in("rad", "LFRIC_RAD_DEVICE", ["lw", "sw", "lw_inc", "sw_inc"], "LFRIC_RAD_DEVICE_TIMING"),
    opt_in("bl2", "LFRIC_BL2_DEVICE", ["bl_exp", "bl_exp_du", "bl_imp", "bl_imp_du", "bl_imp2", "sw_rad_tile"]),
    opt_in("surface", "LFRIC_SURFACE_DEVICE", ["jules_exp"], "LFRIC_SURFACE_TIMING"),
    opt_in("orographic", "LFRIC_OROGRAPHIC_DEVICE", ["orographic_drag"], "LFRIC_OROGRAPHIC_TIMING"),
    opt_in("spectral", "LFRIC_SPECTRAL_DEVICE", ["spectral_gwd"], "LFRIC_SPECTRAL_TIMING"),
]


def columns(edge):
    return 6 * edge * edge


def memory_mb(case, edge):
    """The CPU run's peak memory, scaled from C12 by the number of cells. A device run holds about the same fields in managed
    memory; how much of it the card needs at once has not been measured (gpu_mem.txt of each run records it)."""
    return BASE_MB + (CASES[case][2] - BASE_MB) * columns(edge) / columns(12)


def binary_has(path, text, cache={}):
    if path not in cache:
        with open(path, "rb") as f:
            cache[path] = f.read()
    return text.encode() in cache[path]


def available(binary, wanted):
    """The switches this build has, and the names of those it has not."""
    have, missing = [], []
    together = not wanted or "all" in wanted
    for s in SWITCHES:
        if not together and s.name not in wanted:
            continue
        if s.marker is None or binary_has(binary, s.marker):
            kernels = {k: m for k, m in s.kernels.items() if m is None or binary_has(binary, m)}
            have.append(Switch(s.name, s.env, s.marker, kernels, s.probe))
        else:
            missing.append(s.name)
    if together and len(have) > 1:  # everything the build has, together
        env, probe, kernels = {}, {}, {}
        for s in have:
            env.update(s.env), probe.update(s.probe), kernels.update(s.kernels)
        have.append(Switch("all", env, None, kernels, probe))
    return have, missing


# ---- meshes and cases

def make_mesh(out, edge):
    """The mesh file of edge x edge cells a panel: glob-aqua's own for C12, else made with LFRic's generator, as reference/mesh-C12."""
    path = os.path.join(out, "meshes", "mesh_C%d.nc" % edge)
    if os.path.exists(path):
        return path
    d = os.path.join(out, "meshes", "C%d" % edge)
    os.makedirs(d, exist_ok=True)
    if edge == 12:
        shutil.copyfile(os.path.join(REF, "atm", "glob-aqua", "mesh_C12.nc"), path)
        return path
    generator = os.path.join(REF, "src/lfric_core/mesh_tools/bin/cubedsphere_mesh_generator")
    if not os.path.exists(generator):
        raise SystemExit("no mesh generator: " + generator)
    with open(os.path.join(d, "mesh_generation.nml"), "w") as f:
        f.write("&cubedsphere_mesh\nedge_cells=%d,\nequatorial_latitude=0.0,\nsmooth_passes=0,\n/\n&mesh\ncoord_sys='ll',\n"
                "geometry='spherical',\nmesh_file_prefix='mesh_C%d',\nmesh_names='dynamics',\nn_meshes=1,\npartition_mesh=.false.,\n"
                "rotate_mesh=.false.,\ntopology='periodic',\n/\n" % (edge, edge))
    with open(os.path.join(d, "gen.log"), "w") as log:
        subprocess.run([generator, "mesh_generation.nml"], cwd=d, stdout=log, stderr=subprocess.STDOUT, check=True,
                       env=dict(os.environ, HWLOC_COMPONENTS="-gl"))
    os.replace(os.path.join(d, "mesh_C%d.nc" % edge), path)
    return path


def patch(text, group, key, value):
    """Sets a key that the group of a namelist file has, exactly once."""
    m = re.search(r"^&%s\n(.*?)^/$" % group, text, re.S | re.M)
    if not m:
        raise SystemExit("no namelist group " + group)
    body, n = re.subn(r"^%s=.*$" % key, "%s=%s," % (key, value), m.group(1), flags=re.M)
    if n != 1:
        raise SystemExit("%s has %s %d times" % (group, key, n))
    return text[:m.start(1)] + body + text[m.end(1):]


def case_dir(out, case, edge, steps):
    return os.path.join(out, "cases", "%s-C%d-%dsteps" % (case, edge, steps))


def make_case(out, case, edge, steps):
    """The reference case with another mesh, a few steps and a checkpoint at the end. Both cases start from analytic profiles and
    read no ancillaries, so a mesh is all another resolution needs."""
    d = case_dir(out, case, edge, steps)
    src = os.path.join(REF, "atm", CASES[case][0])
    os.makedirs(d, exist_ok=True)
    text = open(os.path.join(src, "configuration.nml")).read()
    text = patch(text, "base_mesh", "file_prefix", "'mesh_C%d'" % edge)
    text = patch(text, "time", "timestep_end", "'%d'" % steps)
    text = patch(text, "io", "checkpoint_write", ".true.")
    text = patch(text, "files", "checkpoint_stem_name", "'restart_bench'")
    if edge >= 96:  # (the suite's C48 runs keep 1800 s)
        text = patch(text, "timestepping", "dt", "900")
    with open(os.path.join(d, "configuration.nml"), "w") as f:
        f.write(text)
    shutil.copyfile(os.path.join(src, "iodef.xml"), os.path.join(d, "iodef.xml"))
    link(os.path.realpath(os.path.join(src, "spec")), os.path.join(d, "spec"))
    link(make_mesh(out, edge), os.path.join(d, "mesh_C%d.nc" % edge))
    return d


def link(target, path):
    if not os.path.lexists(path):
        os.symlink(target, path)


# ---- the runs

Run = collections.namedtuple("Run", "case edge steps switch kind binary")  # kind: timed or probe


def run_dir(out, r):
    return os.path.join(out, "runs", "%s-C%d-%dsteps-%s%s" % (r.case, r.edge, r.steps, r.switch.name, "-probe" if r.kind == "probe" else ""))


def plan(a):
    """Every run, host first (the others are compared with it), small meshes first."""
    have, missing = available(a.binary, a.switches)
    if missing:
        print("not in this build, skipped: " + ", ".join(missing))
    runs = []
    for case in a.cases:
        meshes = a.meshes or DEFAULT_MESHES[case]
        for edge in sorted(meshes):
            need = memory_mb(case, edge)
            if need > GPU_MB and not a.allow_paging:
                print("%s C%d: about %.1f GB, more than the card has: skipped (--allow-paging runs it, but the driver may then move pages "
                      "in and out, which spoils the times)" % (case, edge, need / 1000))
                continue
            short, long_ = STEPS.get(edge, (2, 6))
            for steps in (short, long_):
                if a.cpu_binary:
                    runs.append(Run(case, edge, steps, Switch("cpu", {}, None, {}, {}), "timed", a.cpu_binary))
                runs.append(Run(case, edge, steps, HOST, "timed", a.binary))
                for s in have:
                    runs.append(Run(case, edge, steps, s, "timed", a.binary))
            for s in have:
                if s.name != "all":
                    runs.append(Run(case, edge, short, s, "probe", a.binary))
    return runs, have


def stamp(path):
    st = os.stat(path)
    return "%d %d" % (st.st_size, int(st.st_mtime))


def finished(a, r):
    p = os.path.join(run_dir(a.out, r), "result.json")
    if not os.path.exists(p):
        return None
    res = json.load(open(p))
    return res if res["binary"] == stamp(r.binary) and res["threads"] == a.threads else None


def write_script(a, r, d):
    env = {"OMP_NUM_THREADS": str(a.threads), "OMP_PROC_BIND": "false", "HWLOC_COMPONENTS": "-gl", "LFRIC_PHYS_TIMING": "1"}
    env.update(r.switch.env)
    if r.kind == "probe":
        env.update(r.switch.probe)
    lines = ["#!/bin/bash", "# written by run_bench.py", "unset ${!LFRIC_@}"]
    lines += ["export %s=%s" % kv for kv in sorted(env.items())]
    lines += ["rm -f gpu_mem.txt",
              "( while sleep 2; do nvidia-smi --query-gpu=memory.used --format=csv,noheader,nounits >> gpu_mem.txt 2>/dev/null; done ) &",
              "sampler=$!", "trap 'kill $sampler 2>/dev/null' EXIT",
              "'%s' configuration.nml --program-name=lfric_atm --reference-order > run.log 2> run.err" % r.binary]
    with open(os.path.join(d, "run.sh"), "w") as f:
        f.write("\n".join(lines) + "\n")


def parse(d):
    """The call-site times of LFRIC_PHYS_TIMING, the model's own timing, and what the probe variables printed."""
    err, log = (open(os.path.join(d, f), errors="replace").read() for f in ("run.err", "run.log"))
    sites = {}
    for m in re.finditer(r"^  (\S+)\s+([\d.]+) s\s+(\d+) calls\s+\(kernel ([\d.]+) s\)", err, re.M):
        sites[m.group(1)] = {"total": float(m.group(2)), "calls": int(m.group(3)), "kernel": float(m.group(4))}
    m = re.search(r"Timing: initialise ([\d.]+) s, time steps ([\d.]+) s", log)
    seen = {}
    for line in err.splitlines():
        k = re.match(r"(\w+) device( timing)?: (.*)", line)
        if k and re.search(r"fallback|host code", k.group(3)):
            seen[k.group(1)] = "host"
        elif k:
            seen.setdefault(k.group(1), "device")
        elif line.startswith("rad_device: ") and " columns, " in line:  # (the longwave and the shortwave print the same line)
            seen.update(dict.fromkeys(("lw", "sw", "lw_inc", "sw_inc"), "device"))
    mem = os.path.join(d, "gpu_mem.txt")
    used = [int(x) for x in open(mem).read().split() if x.isdigit()] if os.path.exists(mem) else []
    return {"sites": sites, "steps_s": float(m.group(2)) if m else None, "ran_on": seen, "gpu_mb": max(used) if used else None}


def checkpoints(d):
    return sorted(f for f in os.listdir(d) if f.startswith("restart_bench") and f.endswith(".nc"))


def compare(a, d, base):
    """None when run directory d holds the fields of the host's run `base` bit for bit (the checksums, and every value of the
    checkpoint: all the prognostic fields), else what differs."""
    sums = "lfric_atm-checksums.txt"
    files = checkpoints(base)
    if not files or files != checkpoints(d):
        return "checkpoints %s, the host's %s" % (checkpoints(d), files)
    try:
        if open(os.path.join(d, sums)).read() != open(os.path.join(base, sums)).read():
            return "the checksums differ"
    except OSError as e:
        return str(e)
    for f in files:
        c = subprocess.run([a.compare, os.path.join(base, f), os.path.join(d, f)], capture_output=True, text=True)
        if c.returncode != 0:
            return "%s: %s" % (f, " | ".join((c.stdout + c.stderr).strip().splitlines()[:6]))
    return None


def execute(a, r):
    d = run_dir(a.out, r)
    shutil.rmtree(d, ignore_errors=True)
    src = make_case(a.out, r.case, r.edge, r.steps)
    os.makedirs(d)
    for f in os.listdir(src):
        p = os.path.join(src, f)
        if os.path.islink(p):
            link(os.path.realpath(p), os.path.join(d, f))
        else:
            shutil.copyfile(p, os.path.join(d, f))
    link(os.path.realpath(os.path.join(REF, "atm", "metadata")), os.path.join(a.out, "runs", "metadata"))  # (iodef.xml: ../metadata)
    write_script(a, r, d)
    command = ["timeout", "-k", "30", str(a.limit * 60), "bash", "run.sh"]
    if r.switch.name != "cpu":  # (the host runs of the CUDA build too: their dynamics is on the device)
        command = [os.path.expanduser(a.gpu_run), "--cwd", d, "--lock-min", str(a.limit + 5), "--"] + command
    rc = subprocess.run(command, cwd=d).returncode
    res = {"binary": stamp(r.binary), "threads": a.threads, "rc": rc, "error": None}
    if rc != 0:
        tail = open(os.path.join(d, "run.err"), errors="replace").read().strip().splitlines()[-3:] if os.path.exists(os.path.join(d, "run.err")) else []
        res["error"] = "exit status %d%s: %s" % (rc, " (over the time limit)" if rc == 124 else "", " | ".join(tail))
    else:
        res.update(parse(d))
        base = run_dir(a.out, r._replace(switch=HOST, kind="timed", binary=a.binary))
        if d != base:
            # (the cpu run comes before the host's: it is compared when the table is made)
            res["differs"] = compare(a, d, base) if os.path.exists(os.path.join(base, "result.json")) else "not compared"
    with open(os.path.join(d, "result.json"), "w") as f:
        json.dump(res, f, indent=1)
    return res


# ---- the table

def kernel_times(short, long_, field):
    """Seconds per call of each kernel (its call sites together) between the end of the short run and the end of the long one."""
    out = {}
    for key, x in long_["sites"].items():
        y = short["sites"].get(key, {"total": 0.0, "kernel": 0.0, "calls": 0})
        t = out.setdefault(key.split(".")[0], [0.0, 0])
        t[0] += x[field] - y[field]
        t[1] += x["calls"] - y["calls"]
    return {k: (s / n, n) for k, (s, n) in out.items() if n > 0}


def fit(points):
    """a + b n through (n, t), least squares of the relative errors."""
    w = [1.0 / max(t, 1e-9) ** 2 for _, t in points]
    s = sum(w)
    sx = sum(wi * n for wi, (n, _) in zip(w, points))
    sy = sum(wi * t for wi, (_, t) in zip(w, points))
    sxx = sum(wi * n * n for wi, (n, _) in zip(w, points))
    sxy = sum(wi * n * t for wi, (n, t) in zip(w, points))
    det = s * sxx - sx * sx
    if len(points) < 2 or det == 0:
        return None
    b = (s * sxy - sx * sy) / det
    return (sy - b * sx) / s, b


def crossover(host, device):
    """Where the device's time per call falls below the host's, from {columns: seconds}: text."""
    ns = sorted(set(host) & set(device))
    if not ns:
        return "no data"
    diff = [device[n] - host[n] for n in ns]
    if diff[0] < 0:
        later = [n for n, x in zip(ns, diff) if x >= 0]
        return "below %d%s" % (ns[0], " (but slower again at %s: look at the times)" % later if later else "")
    for (n0, d0), (n1, d1) in zip(zip(ns, diff), zip(ns[1:], diff[1:])):
        if d1 < 0:
            return "about %d" % round(n0 + (n1 - n0) * d0 / (d0 - d1))
    h, d = fit([(n, host[n]) for n in ns]), fit([(n, device[n]) for n in ns])
    if not h or not d:
        return "above %d (one mesh only)" % ns[-1]
    if h[1] <= d[1]:
        return "none: a column costs the device more than the host (%.2f against %.2f us)" % (d[1] * 1e6, h[1] * 1e6)
    n = (d[0] - h[0]) / (h[1] - d[1])
    return "about %d (extrapolated from %d)" % (round(n), ns[-1]) if n > ns[-1] else "above %d" % ns[-1]


def table(a):
    runs, have = plan(a)
    done = {}
    for r in runs:
        res = finished(a, r)
        if res:
            done[(r.case, r.edge, r.steps, r.switch.name, r.kind)] = (r, res)
    rows, notes = [], []
    for (case, edge, steps, name, kind), (r, res) in done.items():
        if res.get("differs") == "not compared":
            res["differs"] = compare(a, run_dir(a.out, r), run_dir(a.out, r._replace(switch=HOST, binary=a.binary)))
        what = "%s C%d, %d steps, %s%s" % (case, edge, steps, name, " (probe)" if kind == "probe" else "")
        if res["error"]:
            notes.append("FAILED: %s: %s" % (what, res["error"]))
        elif res.get("differs"):
            notes.append("WRONG RESULT: %s: %s. Its times are left out. compare_captures.py finds the first kernel that differs (README.md)."
                         % (what, res["differs"]))

    def times(case, edge, name, field):
        short, long_ = STEPS.get(edge, (2, 6))
        pair = [done.get((case, edge, s, name, "timed")) for s in (short, long_)]
        if any(p is None or p[1]["error"] or p[1].get("differs") for p in pair):
            return None
        return kernel_times(pair[0][1], pair[1][1], field)

    md = ["# Device against host, per kernel", "",
          "Seconds per call of the whole call site (building the arguments, the kernel, copying back), after the first steps. `cpu`: the CPU build; "
          "`host`: the CUDA build with the physics on the host, %d threads in both. Every device time is from a run whose checkpoint and "
          "checksums are the host's bit for bit." % a.threads, ""]
    for case in a.cases:
        edges = sorted({k[1] for k in done if k[0] == case})
        for s in [x for x in have if x.name != "all"]:
            for kernel in s.kernels:
                host, device, cpu = {}, {}, {}
                for edge in edges:
                    for name, dest in (("host", host), (s.name, device), ("cpu", cpu)):
                        t = times(case, edge, name, "total")
                        if t and kernel in t:
                            dest[columns(edge)] = t[kernel][0]
                if not host:
                    continue
                on = {}
                for edge in edges:
                    p = done.get((case, edge, STEPS.get(edge, (2, 6))[0], s.name, "probe"))
                    if p and not p[1]["error"]:
                        on[columns(edge)] = p[1]["ran_on"].get(kernel, "?")
                fell_back = "host" in on.values()
                cross = "ran on the host: see the notes" if fell_back else crossover(host, device)
                if fell_back:
                    notes.append("%s, %s: the probe run says the kernel fell back to the host code, so its device times are the host's" % (case, kernel))
                rows.append((case, kernel, s.name, host, device, cpu, on, cross))
        md += ["## %s" % CASES[case][0], "", "| kernel | switch | columns | cpu s | host s | device s | host / device | crossover, columns |",
               "|---|---|---|---|---|---|---|---|"]
        for c, kernel, name, host, device, cpu, on, cross in rows:
            if c != case:
                continue
            for i, n in enumerate(sorted(host)):
                cell = lambda t: "%.5f" % t[n] if n in t else "-"
                md.append("| %s | %s | %d | %s | %s | %s | %s | %s |" % (kernel if i == 0 else "", name if i == 0 else "", n, cell(cpu), cell(host), cell(device),
                                                                    "%.2f" % (host[n] / device[n]) if device.get(n) else "-", cross if i == 0 else ""))
        md.append("")
        md += ["Time steps (dynamics included), seconds per step:", "", "| columns | " + " | ".join(["cpu", "host"] + [s.name for s in have]) + " | GPU memory, MB |",
               "|---" * (4 + len(have)) + "|"]
        for edge in edges:
            short, long_ = STEPS.get(edge, (2, 6))
            cells, mem = [], 0
            for name in ["cpu", "host"] + [s.name for s in have]:
                p = [done.get((case, edge, n, name, "timed")) for n in (short, long_)]
                good = all(q and not q[1]["error"] and not q[1].get("differs") for q in p)
                cells.append("%.3f" % ((p[1][1]["steps_s"] - p[0][1]["steps_s"]) / (long_ - short)) if good else "-")
                if good and name != "cpu":
                    mem = max(mem, p[1][1].get("gpu_mb") or 0)
            md.append("| %d | %s | %s |" % (columns(edge), " | ".join(cells), mem or "-"))
        md.append("")
    md += ["## Notes", ""] + (["- " + n for n in dict.fromkeys(notes)] or ["- every run finished and matched the host"])
    md.append("- crossover: between two meshes by linear interpolation; beyond the largest from a straight line through the times, so only a guess")
    with open(os.path.join(a.out, "table.md"), "w") as f:
        f.write("\n".join(md) + "\n")
    with open(os.path.join(a.out, "table.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["case", "kernel", "switch", "columns", "cpu_s", "host_s", "device_s", "ran_on"])
        for c, kernel, name, host, device, cpu, on, _ in rows:
            for n in sorted(host):
                w.writerow([c, kernel, name, n, cpu.get(n, ""), host[n], device.get(n, ""), on.get(n, "")])
    print("\n".join(md))


def main():
    split = lambda s: [x for x in s.split(",") if x]
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("action", choices=["prepare", "plan", "run", "table"])
    p.add_argument("--cases", type=split, default=list(CASES))
    p.add_argument("--meshes", type=lambda s: [int(x.lstrip("C")) for x in split(s)], help="cells along a panel's edge (default: aqua 12,24,32,48; gal10 12,24,32,40)")
    p.add_argument("--switches", type=split, help="default: every one the build has; `all` is all of them together")
    p.add_argument("--threads", type=int, default=8)
    p.add_argument("--limit", type=int, default=28, help="minutes a run may take (default 28)")
    p.add_argument("--allow-paging", action="store_true", help="also the cases that may not fit the card")
    p.add_argument("--build", default=os.path.join(APPS, "build/cuda"))
    p.add_argument("--cpu-build", default=os.path.join(APPS, "build/release"), help="for the cpu column; '' leaves it out")
    p.add_argument("--out", default=os.path.join(APPS, "build/bench"))
    p.add_argument("--gpu-run", default="~/.local/bin/gpu_run.py")
    a = p.parse_args()
    a.out = os.path.abspath(a.out)
    for c in a.cases:
        if c not in CASES:
            raise SystemExit("no such case: %s (%s)" % (c, ", ".join(CASES)))
    known = {s.name for s in SWITCHES} | {"all"}
    for s in a.switches or []:
        if s not in known:
            raise SystemExit("no such switch: %s (%s)" % (s, ", ".join(sorted(known))))
    if a.action == "prepare":
        for case in a.cases:
            for edge in a.meshes or DEFAULT_MESHES[case]:
                for steps in STEPS.get(edge, (2, 6)):
                    print(make_case(a.out, case, edge, steps))
        return
    a.build = os.path.abspath(a.build)
    a.cpu_build = a.cpu_build and os.path.abspath(a.cpu_build)
    a.binary = os.path.join(a.build, "gungho_model")
    a.compare = os.path.join(a.build, "tests/compare_nc_bits")
    a.cpu_binary = os.path.join(a.cpu_build, "gungho_model") if a.cpu_build else None
    if a.cpu_binary and not os.path.exists(a.cpu_binary):
        print("no CPU build (%s): no cpu column" % a.cpu_binary)
        a.cpu_binary = None
    for f in (a.binary, a.compare):
        if not os.path.exists(f):
            raise SystemExit("not built: " + f)
    if a.action == "table":
        return table(a)
    runs, _ = plan(a)
    left = [r for r in runs if (finished(a, r) or {"error": "not run"})["error"]]
    print("%d runs, %d left" % (len(runs), len(left)))
    for i, r in enumerate(left, 1):
        print("[%d/%d] %s C%d (%d columns), %d steps, %s%s, about %.1f GB" % (i, len(left), r.case, r.edge, columns(r.edge), r.steps, r.switch.name,
                                                                            " (probe)" if r.kind == "probe" else "", memory_mb(r.case, r.edge) / 1000), flush=True)
        if a.action == "run":
            res = execute(a, r)
            print("    " + (res["error"] or ("DIFFERS FROM THE HOST: " + res["differs"] if res.get("differs") not in (None, "not compared") else "done")), flush=True)
            if res["error"] and r.switch.name == "host":
                raise SystemExit("the host run failed: nothing to compare the others with")


if __name__ == "__main__":
    main()
