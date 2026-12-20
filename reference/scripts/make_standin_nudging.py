#!/usr/bin/env python3
"""Writes a stand-in nudging reference file for an lfric_atm case with `external_forcing` theta/wind forcing 'nudging'.
The values are synthetic and ours: the case's own analytic start profile (the theta profile of its configuration.nml, in
hydrostatic balance on the ECMWF 137 hybrid levels) plus smooth patterns of position, level and time, and nothing of the
Met Office's data (reference/data-incoming is never read) or of ECMWF's. The file has the layout, names and dimensions
that lfric_atm reads through the suite's file_def_nudging.xml (file id "nudging": time, U, V, T, LNSP on the prime
mesh's faces, or on the coarse mesh's faces with --mesh MESH.nc and --prefix multigrid_l2).

    make_standin_nudging.py CASE_DIR [MESH.nc] [--records N] [--spacing HOURS] [--levels 137]

writes CASE_DIR/nudging/nudging.nc: N records (default 8) SPACING hours apart (default 1) from the model's start
(calendar_start). The 3D variables are (levels, time, face): the file definition's grid lists (face, time axis, levels)
and XIOS reverses it; level index 0 is the one nearest the surface (the kernel reads them that way round). T is air
temperature (K), U and V the eastward and northward wind (m s-1), LNSP the log of the surface pressure (the file's unit
attribute says Pa, as the suite's file_def_nudging.xml does).
Files are NetCDF classic (64-bit offset) written with the standard library alone, by make_standin_ancils.NcFile.
"""
import array
import bisect
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from make_standin_ancils import NcFile  # noqa: E402
from make_standin_lbcs import ncdump_var, read_nml_list, nml_floats  # noqa: E402


def interp(xs, ys, x):   # linear, clamped to the ends (xs increasing)
    if x <= xs[0]:
        return ys[0]
    if x >= xs[-1]:
        return ys[-1]
    i = bisect.bisect_left(xs, x)
    w = (x - xs[i - 1]) / (xs[i] - xs[i - 1])
    return ys[i - 1] + w * (ys[i] - ys[i - 1])

ECMWF = os.path.join(HERE, "..", "src", "lfric_apps", "science", "gungho", "source", "kernel", "external_forcing",
                     "ecmwf_level_support_mod.F90")
G, CP, KAPPA, P0 = 9.80665, 1005.0, 287.05 / 1005.0, 1.0e5


def ecmwf_coefficients(name):
    """The A(k) or B(k) half-level coefficients of the 137-level model, from the Fortran module that holds them."""
    text = open(ECMWF).read()
    m = re.search(name + r"\(0:137\) = \[(.*?)\]", text, re.S)
    body = re.sub(r"!.*", "", m.group(1))
    return [float(x) for x in re.findall(r"([-+0-9.eE]+)_r_def", body)]


def main():
    args, opts = [], {}
    argv = sys.argv[1:]
    while argv:
        a = argv.pop(0)
        if a.startswith("--"):
            opts[a[2:]] = argv.pop(0)
        else:
            args.append(a)
    case = args[0]
    nml = os.path.join(case, "configuration.nml")
    mesh = args[1] if len(args) > 1 else os.path.join(case, re.search(r"file_prefix='([^']*)'", open(nml).read()).group(1) + ".nc")
    prefix = opts.get("prefix", "dynamics")
    nrec = int(opts.get("records", 8))
    spacing = float(opts.get("spacing", 1.0))
    nlev = int(opts.get("levels", 137))
    start = read_nml_list(nml, "time", "calendar_start").strip("'")
    # the theta profile of the case's analytic start, or (a start-dump case has none) of the namelist given by --profile-from
    pnml = opts.get("profile-from", nml)
    ph, pd = nml_floats(pnml, "initial_temperature", "profile_heights"), nml_floats(pnml, "initial_temperature", "profile_data")
    lon = [math.radians(x) for x in ncdump_var(mesh, prefix + "_face_x")]
    lat = [math.radians(x) for x in ncdump_var(mesh, prefix + "_face_y")]
    nface = len(lon)
    ak, bk = ecmwf_coefficients("ak_ec_137"), ecmwf_coefficients("bk_ec_137")
    assert len(ak) == 138 and len(bk) == 138 and nlev == 137
    times = [spacing * r for r in range(nrec)]

    def pat(i, a, b, c):   # a smooth pattern in [-1, 1] over the sphere
        return math.sin(a * lon[i] + c) * math.cos(b * lat[i] - 0.5 * c)

    def theta_profile(z):
        return interp(ph, pd, z)

    def lnsp(i, t):
        return math.log(101325.0 * (1.0 + 0.006 * pat(i, 2.0, 1.0, 0.4 + 0.05 * t) + 0.002 * pat(i, 5.0, 2.0, 1.3)))

    column = {}

    def z_of_exner(ps):
        """The height at which a column in hydrostatic balance with the case's theta profile has each exner value:
        a table (exner decreasing with z) built once for the surface pressure, integrated in 100 m steps."""
        key = round(ps, 1)
        if key not in column:
            ex, zs, e, z = [], [], (ps / P0) ** KAPPA, 0.0
            while e > 0.02 and z < 120000.0:
                ex.append(e)
                zs.append(z)
                e -= G / (CP * theta_profile(z + 50.0)) * 100.0
                z += 100.0
            column[key] = (ex[::-1], zs[::-1])
        return column[key]

    def temperature(i, k, t, p, ps):
        ex, zs = z_of_exner(ps)
        e = (p / P0) ** KAPPA
        z = interp(ex, zs, e)
        th = theta_profile(z)
        return th * e + (2.5 * pat(i, 2.3, 1.2, 0.7 + 0.1 * t) * math.exp(-z / 15000.0)
                         + 1.2 * pat(i, 3.7, 0.9, 1.9 - 0.07 * t) * math.exp(-((z - 3000.0) / 3000.0) ** 2)
                         + 0.15 * t)

    def wind_u(i, z, t):
        return (6.0 * pat(i, 2.0, 1.0, 0.3 + 0.08 * t) * math.exp(-((z - 9000.0) / 6000.0) ** 2)
                + 2.0 * pat(i, 4.0, 2.0, 0.5 * t) + 0.5 * t)

    def wind_v(i, z, t):
        return (4.0 * pat(i, 3.0, 1.5, 1.1 - 0.06 * t) * math.exp(-((z - 8000.0) / 5000.0) ** 2)
                + 1.5 * pat(i, 5.0, 3.0, 0.2 + 0.1 * t))

    tt, uu, vv = array.array("f"), array.array("f"), array.array("f")
    for k in range(nlev):                      # level index 0 is the lowest (ECMWF level 137)
        j = nlev - k                           # the ECMWF level
        for r, t in enumerate(times):
            for i in range(nface):
                ps = math.exp(lnsp(i, t))
                p = 0.5 * (ak[j - 1] + bk[j - 1] * ps + ak[j] + bk[j] * ps)
                p = max(p, 1.0)
                ex, zs = z_of_exner(ps)
                z = interp(ex, zs, (p / P0) ** KAPPA)
                tt.append(temperature(i, k, t, p, ps))
                uu.append(wind_u(i, z, t))
                vv.append(wind_v(i, z, t))
    lp = array.array("f", (lnsp(i, t) for t in times for i in range(nface)))

    nc = NcFile()
    nc.dim("time", nrec)
    nc.dim("nudging_levels", nlev)
    nc.dim("nMesh2d_face", nface)
    nc.atts = [("Conventions", "UGRID-1.0"), ("title", "Stand-in nudging reference file: synthetic data, not from any real source")]
    nc.var("Mesh2d", [], "i", [0], [("cf_role", "mesh_topology"), ("topology_dimension", 2),
                                    ("face_coordinates", "Mesh2d_face_x Mesh2d_face_y")])
    for nm, vals, std, un in (("Mesh2d_face_x", [math.degrees(x) for x in lon], "longitude", "degrees_east"),
                              ("Mesh2d_face_y", [math.degrees(x) for x in lat], "latitude", "degrees_north")):
        nc.var(nm, ["nMesh2d_face"], "d", vals, [("standard_name", std), ("units", un)])
    nc.var("time", ["time"], "d", times, [("standard_name", "time"), ("long_name", "time"),
                                          ("units", "hours since " + start), ("calendar", "gregorian")])
    face = [("mesh", "Mesh2d"), ("location", "face")]
    for name, vals, long_name, unit in (("U", uu, "Eastward wind component for Nudging", "m s-1"),
                                        ("V", vv, "Northward wind component for Nudging", "m s-1"),
                                        ("T", tt, "Air temperature for Nudging", "K")):
        nc.var(name, ("nudging_levels", "time", "nMesh2d_face"), "f", vals, [("long_name", long_name), ("units", unit)] + face)
    nc.var("LNSP", ("time", "nMesh2d_face"), "f", lp, [("long_name", "Log surface pressure for Nudging"), ("units", "Pa")] + face)
    out = os.path.join(case, "nudging", "nudging.nc")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    nc.write(out)
    print("stand-in nudging reference: %s (%d records, %d faces, %.1f MB)" % (out, nrec, nface, os.path.getsize(out) / 1e6))


if __name__ == "__main__":
    main()
