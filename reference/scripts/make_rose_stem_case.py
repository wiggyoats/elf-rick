#!/usr/bin/env python3
"""Make the configuration of one Met Office rose-stem gungho_model test.

usage: make_rose_stem_case.py <conf_name> <out dir> [timesteps]

Reads the test's opt_confs, resolution and DT from the rose-stem task list
(site/common/gungho_model/tasks_gungho_model{,_weekly}.cylc), applies the resolution opt
and then the opt_confs to the base app (the order rose-stem uses), and writes
<out dir>/configuration.nml with DT substituted and the run set to [timesteps]
(default: the test's own tsteps). Prints the mesh file prefix the run needs.
"""
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
STEM = os.path.join(HERE, "..", "src", "lfric_apps", "rose-stem")
TASKS = [os.path.join(STEM, "site", "common", "gungho_model", f)
         for f in ("tasks_gungho_model.cylc", "tasks_gungho_model_weekly.cylc")]
APP = os.path.join(STEM, "app", "gungho_model")


def task(conf_name):
    for path in TASKS:
        text = open(path).read()
        m = re.search(r'conf_name == "%s" %%}(.*?)\{%% (?:elif|endif)' % re.escape(conf_name), text, re.S)
        if m:
            break
    else:
        raise SystemExit("no task " + conf_name)
    block = m.group(1)
    opts = re.findall(r'"([^"]+)"', re.search(r'"opt_confs":\s*\[(.*?)\]', block, re.S).group(1))
    res = re.search(r'"resolution":\s*"([^"]+)"', block).group(1)
    dt = re.search(r'"DT":\s*([0-9.]+)', block).group(1)
    tsteps = re.search(r'"tsteps":\s*([0-9]+)', block).group(1)
    return opts, res, dt, tsteps


def main():
    conf_name, out = sys.argv[1], sys.argv[2]
    opts, res, dt, tsteps = task(conf_name)
    steps = sys.argv[3] if len(sys.argv) > 3 else tsteps
    nml = subprocess.run([sys.executable, "-I", os.path.join(HERE, "rose_app_to_namelist.py"), APP, res] + opts,
                         check=True, capture_output=True, text=True).stdout
    nml = nml.replace("$DT", dt).replace("$RESTART_START", "1").replace("$RESTART_STOP", steps)
    nml = nml.replace("use_xios_io=.true.", "use_xios_io=.false.")
    nml = re.sub(r"checkpoint_stem_name='[^']*'", "checkpoint_stem_name='restartGungho'", nml)
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, "configuration.nml"), "w") as fh:
        fh.write(nml)
    prefix = re.search(r"file_prefix='([^']*)'", nml)
    print(prefix.group(1) if prefix else "?", "dt=" + dt, "steps=" + steps, "opts=" + ",".join([res] + opts))


if __name__ == "__main__":
    main()
