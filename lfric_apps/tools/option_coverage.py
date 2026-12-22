#!/usr/bin/env python3
"""Lists the options whose values in the suite no reference case exercises: what the regression tests cannot have compared.

A value counts for a configuration only when the scheme the option belongs to is on there (ACTIVE below: the switch of the option's
namelist group), so a value that only sits in the namelist of a run without the scheme does not count as covered.

usage: option_coverage.py <suite configurations dir>      (made with reference/scripts/make_rose_stem_atm_case.py)
"""
import glob
import os
import sys

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from option_audit import APPS, read_nml  # noqa: E402

PHYS = ("formulation", "use_physics", ".true.")
SEC = "section_choice"
# group -> conditions (group, option, value) that must all hold
ACTIVE = {
    "aerosol": [(SEC, "aerosol", "um")], "blayer": [(SEC, "boundary_layer", "um")], "cloud": [(SEC, "cloud", "um")],
    "convection": [(SEC, "convection", "um")], "comorph": [(SEC, "convection", "um"), ("convection", "cv_scheme", "comorph")],
    "microphysics": [(SEC, "microphysics", "um")], "radiation": [(SEC, "radiation", "socrates")],
    "radiative_gases": [(SEC, "radiation", "socrates")], "orbit": [(SEC, "radiation", "socrates")], "star": [(SEC, "radiation", "socrates")],
    "cosp": [(SEC, "radiation", "socrates"), ("cosp", "l_cosp", ".true.")], "spectral_gwd": [(SEC, "spectral_gwd", "um")],
    "orographic_drag": [(SEC, "orographic_drag", "um")], "stochastic_physics": [(SEC, "stochastic_physics", "um")],
    "chemistry": [(SEC, "chemistry", "um")], "iau": [(SEC, "iau", ".true.")], "boundaries": [("boundaries", "limited_area", ".true.")],
    "damping_layer": [("damping_layer", "dl_type", None)], "multigrid": [("formulation", "l_multigrid", ".true.")],
    "multires_coupling": [("formulation", "use_multires_coupling", ".true.")], "transport": [("formulation", "use_wavedynamics", ".true.")],
    "departure_points": [("formulation", "use_wavedynamics", ".true.")], "nudging": [("external_forcing", "theta_forcing", "nudging")],
}


def active(nml, group):
    conds = ACTIVE.get(group, [(SEC, "surface", "jules")] if group.startswith("jules") else [])
    if group.startswith("jules") or any(c[0] == SEC for c in conds):
        conds = conds + [PHYS]
    return all((g, o) in nml if v is None else v in nml.get((g, o), ()) for g, o, v in conds)


def norm(value):
    out = []
    for part in value.split(","):
        rep, star, v = part.rpartition("*")
        try:
            v = repr(float(v.lower().replace("d", "e")))
        except ValueError:
            pass
        out += [v] * (int(rep) if star and rep.isdigit() else 1)
    return ",".join(out)


def collect(files):
    values = {}
    for f in files:
        nml = read_nml(f)
        on = {}
        for (g, o), vs in nml.items():
            if on.setdefault(g, active(nml, g)):
                for v in vs:
                    values.setdefault((g, o), {}).setdefault(norm(v), []).append(os.path.basename(os.path.dirname(f)))
    return values


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    ref = collect(glob.glob(os.path.join(APPS, "reference", "**", "configuration.nml"), recursive=True))
    suite = collect(glob.glob(os.path.join(sys.argv[1], "*", "configuration.nml")))
    for key in sorted(suite):
        new = {v: t for v, t in suite[key].items() if v not in ref.get(key, {})}
        for v, tasks in new.items():
            print("%s:%s = %s\t%d tasks, e.g. %s" % (*key, v if len(v) < 60 else v[:57] + "...", len(tasks), tasks[0]))


if __name__ == "__main__":
    main()
