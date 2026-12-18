#!/usr/bin/env python3
"""Run the gcov build of lfric_atm on one reference case and save the set of executed source lines.

usage: atm_case_lines.py <case dir name under reference/atm> [--summary]
  e.g. atm_case_lines.py glob-aqua --summary

Like kcap/case_coverage.sh (the .gcda files of this run go to a temporary GCOV_PREFIX tree, the
.gcno files come from src/lfric_apps/applications/lfric_atm/working-coverage, so the working tree's
own .gcda files are never touched), but then it runs gcov in JSON mode over every object that ran and
writes reference/coverage/lines/<case>.txt.gz: one "executed-count<TAB>path:line" per line that ran,
plus a "# executable <n>" header, paths relative to working-coverage.  With --summary it also writes
reference/atm/<case>/coverage.txt in the format of atm_coverage.py (using the merged gcno+gcda tree).
One MPI process, one OpenMP thread.  Union / difference of cases: atm_lines_diff.py.
"""
import concurrent.futures as cf
import gzip
import json
import os
import shutil
import subprocess
import sys
import tempfile

R = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
W = os.path.realpath(os.path.join(R, "src/lfric_apps/applications/lfric_atm/working-coverage"))  # (src may be a link)


def run_case(case, tmp):
    C = os.path.join(R, "atm", case)
    T = os.path.join(R, "atm", ".cov-" + case)
    G = os.path.join(tmp, "gcda")
    shutil.rmtree(T, ignore_errors=True)
    os.makedirs(T)
    os.makedirs(G)
    for f in os.listdir(C):
        p = os.path.join(C, f)
        if f.endswith(".nc") or f in ("configuration.nml", "spec"):
            subprocess.run(["cp", "-P", p, T], check=True)
    shutil.copy(os.path.join(R, "src/lfric_apps/applications/lfric_atm/example/iodef.xml"), T)
    subprocess.run(["sed", "-i", 's#"using_server" type = "bool" >true<#"using_server" type = "bool" >false<#',
                    os.path.join(T, "iodef.xml")], check=True)
    env = dict(os.environ, HWLOC_COMPONENTS="-gl", OMP_NUM_THREADS="1", GCOV_PREFIX=G, GCOV_PREFIX_STRIP="0",
               LD_LIBRARY_PATH=f"{R}/install/yaxt/lib:{R}/install/shumlib/lib:" + os.environ.get("LD_LIBRARY_PATH", ""))
    with open(os.path.join(T, "run.log"), "w") as log:
        rc = subprocess.run([f"{R}/install/lfric_atm.coverage", "configuration.nml"], cwd=T, env=env,
                            stdout=log, stderr=subprocess.STDOUT).returncode
    same = "no checksum file to compare"
    a, b = os.path.join(T, "lfric_atm-checksums.txt"), os.path.join(C, "lfric_atm-checksums.txt")
    if os.path.exists(a) and os.path.exists(b):
        same = "checksums same as the fast-debug run" if open(a).read() == open(b).read() else "CHECKSUMS DIFFER from the fast-debug run"
    print(case + ":", same)
    shutil.rmtree(T, ignore_errors=True)
    if rc:
        sys.exit(f"coverage run of {case} failed ({rc})")
    # merged tree: gcno from the working tree, gcda from this run
    M = os.path.join(tmp, "merged")
    os.makedirs(M)
    subprocess.run("find . -name '*.gcno' | cpio -pdm --quiet " + M, shell=True, cwd=W, check=True)
    subprocess.run("find . -name '*.gcda' | cpio -pdm --quiet " + M, shell=True, cwd=G + W, check=True)
    return M


def gcov_lines(root, gcno):
    r = subprocess.run(["gcov", "--json-format", "--stdout", "-o", ".", gcno], cwd=root, capture_output=True)
    out = []
    for doc in r.stdout.split(b"\n"):
        if doc.strip().startswith(b"{"):
            out.append(json.loads(doc))
    return out


def collect(M):
    executed, executable = {}, {}
    jobs = []
    for root, _, files in os.walk(M):
        for f in files:
            if f.endswith(".gcno") and not f.endswith("_psy.gcno") and os.path.exists(os.path.join(root, f[:-5] + ".gcda")):
                jobs.append((root, f))
    with cf.ThreadPoolExecutor(3) as ex:
        for docs in ex.map(lambda j: gcov_lines(*j), jobs):
            for d in docs:
                for fl in d["files"]:
                    name = os.path.normpath(fl["file"])
                    if os.path.isabs(name) or name.startswith(".."):
                        continue
                    for ln in fl["lines"]:
                        key = (name, ln["line_number"])
                        executable[key] = 1
                        if ln["count"] > 0:
                            executed[key] = max(executed.get(key, 0), ln["count"])
    return executed, executable


def main():
    case = sys.argv[1]
    tmp = tempfile.mkdtemp(prefix="atmcov-")
    try:
        M = run_case(case, tmp)
        executed, executable = collect(M)
        os.makedirs(os.path.join(R, "coverage/lines"), exist_ok=True)
        with gzip.open(os.path.join(R, "coverage/lines", case + ".txt.gz"), "wt") as fh:
            fh.write(f"# executable {len(executable)}\n")
            for (n, l), c in sorted(executed.items()):
                fh.write(f"{c}\t{n}:{l}\n")
        print(f"{case}: {len(executed)} executed lines of {len(executable)} gcov-visible")
        if "--summary" in sys.argv:
            subprocess.run(["python3", "-I", os.path.join(R, "scripts/atm_coverage.py"), M,
                            os.path.join(R, "atm", case, "coverage.txt")], check=True, stdout=subprocess.DEVNULL)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


main()
