#!/usr/bin/env python3
"""Gathers the peak memory of the regression tests of a build's last suite run
(tests/regression_*/peak_memory_mb, written by run_regression.cmake) into
tests/test_memory.txt, which ctest's scheduling reads. Tests the build did not
run keep their old entry; a new peak replaces an old one.

    tests/record_test_memory.py port/build/thr [port/build/rsolver64 ...]
"""
import pathlib
import sys

table = pathlib.Path(__file__).resolve().parent / "test_memory.txt"
peaks = {}
if table.exists():
    for line in table.read_text().splitlines():
        parts = line.split()
        if len(parts) == 2 and parts[1].isdigit():
            peaks[parts[0]] = int(parts[1])
new = {}
for build in sys.argv[1:]:
    for f in sorted(pathlib.Path(build, "tests").glob("regression_*/peak_memory_mb")):
        name, mb = f.parent.name, int(f.read_text().split()[0])
        new[name] = max(mb, new.get(name, 0))
peaks.update(new)
lines = ["# Peak memory (MB, all processes) of each regression test, from tests/record_test_memory.py.",
         "# ctest schedules the tests against LFRIC_TEST_MEMORY_GB with these (tests/CMakeLists.txt)."]
lines += [f"{name} {mb}" for name, mb in sorted(peaks.items())]
table.write_text("\n".join(lines) + "\n")
print(f"{len(new)} tests measured, {len(peaks)} in {table}")
for name, mb in sorted(new.items(), key=lambda x: -x[1])[:10]:
    print(f"  {mb:6d} MB  {name}")
