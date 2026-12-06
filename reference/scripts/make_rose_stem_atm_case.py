#!/usr/bin/env python3
"""Make the configuration of one Met Office rose-stem lfric_atm test.

usage: make_rose_stem_atm_case.py <conf_name> <out dir> [timesteps]
  e.g. make_rose_stem_atm_case.py scm_gal10_gabls4-BiP2x2-50000x50000 ../atm/scm-gabls4

Reads the test's opt_confs, resolution, DT and tsteps from the rose-stem task list
(site/common/lfric_atm/tasks_lfric_atm.cylc), applies the resolution opt and then the opt_confs
to the base app rose-stem/app/lfric_atm (the order rose-stem uses), substitutes the
environment variables the suite sets (DT, RESTART_START/STOP/READ/WRITE, RESOLUTION, ...) and
writes <out dir>/configuration.nml.  Differences from the gungho_model variant
(make_rose_stem_case.py): indexed namelists (jules_pftparm(:), iau_*_io(:)) are written one
&group per instance, and the [file:...] entries and the [namelist:files] paths that the run
needs are listed on stdout (as "needs: ...") so the caller can see which inputs are missing.
Environment ATM_EXTRA_OPTS (comma list) appends opts after the task's opt_confs.
Does not change use_xios_io or write_diag (the run script setup does that).
"""
import importlib.util
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
STEM = os.path.join(HERE, "..", "src", "lfric_apps", "rose-stem")
TASKS = os.path.join(STEM, "site", "common", "lfric_atm", "tasks_lfric_atm.cylc")
APP = os.path.join(STEM, "app", "lfric_atm")

spec = importlib.util.spec_from_file_location("r2n", os.path.join(HERE, "rose_app_to_namelist.py"))
r2n = importlib.util.module_from_spec(spec)
spec.loader.exec_module(r2n)


def task(conf_name):
    text = open(TASKS).read()
    m = re.search(r'conf_name == "%s" %%}(.*?)\{%% (?:elif|endif)' % re.escape(conf_name), text, re.S)
    if not m:
        raise SystemExit("no task " + conf_name)
    block = m.group(1)
    opts = re.findall(r'"([^"]+)"', re.search(r'"opt_confs":\s*\[(.*?)\]', block, re.S).group(1))
    res = re.search(r'"resolution":\s*"([^"]+)"', block)
    res = res.group(1) if res else conf_name.split("-", 1)[1]
    dt = re.search(r'"DT":\s*([0-9.]+)', block).group(1)
    tsteps = re.search(r'"tsteps":\s*([0-9]+)', block).group(1)
    return opts, res, dt, tsteps


def main():
    conf_name, out = sys.argv[1], sys.argv[2]
    opts, res, dt, tsteps = task(conf_name)
    opts = opts + [o for o in os.environ.get("ATM_EXTRA_OPTS", "").split(",") if o]  # e.g. no_aerosol
    steps = sys.argv[3] if len(sys.argv) > 3 else tsteps
    sections, ignored = {}, {}
    for opt in [None, res] + opts:
        path = f"{APP}/rose-app.conf" if opt is None else f"{APP}/opt/rose-app-{opt}.conf"
        r2n.read(path, sections, ignored)
    source = sections["file:configuration.nml"]["source"][1]
    wanted = [w for w in re.split(r"[\s=]+", source) if w]
    env = {"DT": dt, "RESTART_START": "1", "RESTART_STOP": steps, "RESTART_READ": ".false.",
           "RESTART_WRITE": ".false.", "RESOLUTION": res.replace("_MG", ""), "ENSEMBLE_MEMBER": "0",
           "ROSE_TASK_NAME": conf_name, "CYLC_SUITE_SHARE_DIR": "."}

    def subst(v):
        return re.sub(r"\$\{(\w+)\}|\$(\w+)", lambda m: env.get(m.group(1) or m.group(2), m.group(0)), v)

    lines = []
    for w in wanted:
        optional = w.startswith("(")
        name = w.strip("()")
        indexed = name.endswith("(:")
        if indexed:
            base = name[:-2]
            names = [n for n in sections if n.startswith(base + "(")]
        else:
            names = [name]
        for n in names:
            if n not in sections or ignored.get(n):
                continue
            lines.append("&" + n.split(":", 1)[1].split("(")[0])
            for key, (is_ignored, value) in sections[n].items():
                if not is_ignored:
                    lines.append(f"{key}={subst(value)},")
            lines.append("/")
    nml = "\n".join(lines) + "\n"
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, "configuration.nml"), "w") as fh:
        fh.write(nml)
    prefix = re.search(r"file_prefix='([^']*)'", nml)
    print(prefix.group(1) if prefix else "?", "dt=" + dt, "steps=" + steps, "opts=" + ",".join([res] + opts))
    for n, kv in sections.items():
        if n.startswith("file:") and not ignored.get(n) and n != "file:configuration.nml":
            print("needs:", n, kv.get("source", [0, ""])[1])
    files = sections.get("namelist:files", {})
    for k, (ig, v) in files.items():
        if not ig and v.strip("'") and "path" in k or k in ("ancil_directory", "start_dump_filename", "start_dump_directory"):
            if not ig:
                print("files:", k, "=", subst(v))


if __name__ == "__main__":
    main()
