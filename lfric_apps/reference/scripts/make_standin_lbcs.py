#!/usr/bin/env python3
"""Writes a stand-in lateral-boundary-condition file for a limited-area lfric_atm case (lbc_option 'um2lfric_file').
The values are synthetic and ours: smooth analytic functions of position, height and time built from the case's own
analytic start profiles (the theta and vapour profiles of its configuration.nml), and nothing of the Met Office's data.
The file has the layout, variable names, dimensions and time axis that lfric_atm reads through the suite's
file_def_lbcs.xml (file id "lbc"): theta, exner, h_wind, upward_wind, q, qcl, qcf, qrain on the prime mesh's faces or
edges, one record per LBC time.

    make_standin_lbcs.py CASE_DIR [MESH.nc]      writes CASE_DIR/lbc/alabc_lfric.nc

The records are 150 s apart from the model's start (calendar_start of the case's configuration.nml), five of them, so
that a run of eight 60 s steps interpolates between records, crosses record boundaries (at 150, 300 and 450 s, none on
a step) and, with the case's 4-minute output_freq for the file, re-reads its window of records twice.
The files are NetCDF classic (64-bit offset) written with the standard library alone, by make_standin_ancils.NcFile.
"""
import array
import math
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from make_standin_ancils import NcFile  # noqa: E402

UM_LEVELS = os.path.join(HERE, "..", "..", "port", "src", "infrastructure", "um_levels.hpp")
G, CP, KAPPA = 9.80665, 1005.0, 287.05 / 1005.0
RECORD_SECONDS = 150
NRECORDS = 5


def ncdump_var(mesh, name):
    out = subprocess.run(["ncdump", "-v", name, mesh], check=True, capture_output=True, text=True).stdout
    body = out[out.index("data:"):]
    m = re.search(r"\b" + name + r" =\s*([^;]*);", body)
    return [float(x) for x in m.group(1).replace("\n", " ").split(",")]


def read_nml_list(path, group, key):
    text = open(path).read()
    g = re.search(r"&" + group + r"\n(.*?)\n/", text, re.S).group(1)
    m = re.search(key + r"=([^\n]*)", g)
    return m.group(1).rstrip(",").strip()


def nml_floats(path, group, key):
    return [float(x) for x in read_nml_list(path, group, key).split(",")]


def eta_levels(method):
    text = open(UM_LEVELS).read()
    m = re.search(r"um_" + method.replace("um_", "").lower() + r"\[\d+\] = \{(.*?)\};", text, re.S)
    return [float(x) for x in m.group(1).replace("\n", " ").split(",") if x.strip()]


def interp(xs, ys, x):
    if x <= xs[0]:
        return ys[0]
    for i in range(1, len(xs)):
        if x <= xs[i]:
            w = (x - xs[i - 1]) / (xs[i] - xs[i - 1])
            return ys[i - 1] + w * (ys[i] - ys[i - 1])
    return ys[-1]


def main():
    case = sys.argv[1]
    mesh = sys.argv[2] if len(sys.argv) > 2 else None
    nml = os.path.join(case, "configuration.nml")
    if mesh is None:
        mesh = os.path.join(case, re.search(r"file_prefix='([^']*)'", open(nml).read()).group(1) + ".nc")
    method = read_nml_list(nml, "extrusion", "method").strip("'")
    height = float(read_nml_list(nml, "extrusion", "domain_height"))
    eta = eta_levels(method)
    nl = len(eta) - 1
    z_full = [e * height for e in eta]                                   # Wtheta levels (surface to lid)
    z_half = [0.5 * (eta[k] + eta[k + 1]) * height for k in range(nl)]  # W3 levels
    ph, pd = nml_floats(nml, "initial_temperature", "profile_heights"), nml_floats(nml, "initial_temperature", "profile_data")
    vh, vd = nml_floats(nml, "initial_vapour", "profile_heights"), nml_floats(nml, "initial_vapour", "profile_data")
    u0 = float(read_nml_list(nml, "initial_wind", "u0"))
    start = read_nml_list(nml, "time", "calendar_start").strip("'")

    # the mesh: face centres, edge midpoints (from the nodes), and which edges are on a face's W/E and S/N sides
    fx, fy = ncdump_var(mesh, "dynamics_face_x"), ncdump_var(mesh, "dynamics_face_y")
    nx, ny = ncdump_var(mesh, "dynamics_node_x"), ncdump_var(mesh, "dynamics_node_y")
    en = [int(v) - 1 for v in ncdump_var(mesh, "dynamics_edge_nodes")]
    fe = [int(v) - 1 for v in ncdump_var(mesh, "dynamics_face_edges")]
    nface, nedge = len(fx), len(en) // 2
    ex = [0.5 * (nx[en[2 * e]] + nx[en[2 * e + 1]]) for e in range(nedge)]
    ey = [0.5 * (ny[en[2 * e]] + ny[en[2 * e + 1]]) for e in range(nedge)]
    xnormal = [False] * nedge   # W and E edges of a face carry the x-normal wind, S and N edges the y-normal
    for f in range(nface):
        xnormal[fe[4 * f]] = xnormal[fe[4 * f + 2]] = True
    cx, cy = 0.5 * (min(fx) + max(fx)), 0.5 * (min(fy) + max(fy))
    sx, sy = 0.5 * (max(fx) - min(fx)), 0.5 * (max(fy) - min(fy))

    def shape(x, y):   # a smooth pattern in [-1, 1] over the domain
        a, b = (x - cx) / sx, (y - cy) / sy
        return math.sin(2.1 * a + 0.7) * math.cos(1.6 * b - 0.3)

    times = [float(RECORD_SECONDS * r) for r in range(NRECORDS)]
    nc = NcFile()
    nc.dim("time", NRECORDS)
    nc.dim("full_levels", nl + 1)
    nc.dim("half_levels", nl)
    nc.dim("nMesh2d_face", nface)
    nc.dim("nMesh2d_edge", nedge)
    nc.atts = [("Conventions", "UGRID-1.0"), ("title", "Stand-in LBC file: synthetic data, not from any real source")]
    nc.var("Mesh2d", [], "i", [0], [("cf_role", "mesh_topology"), ("topology_dimension", 2),
                                    ("face_coordinates", "Mesh2d_face_x Mesh2d_face_y"),
                                    ("edge_coordinates", "Mesh2d_edge_x Mesh2d_edge_y")])
    for nm, dim, vals, std, un in (("Mesh2d_face_x", "nMesh2d_face", fx, "longitude", "degrees_east"),
                                   ("Mesh2d_face_y", "nMesh2d_face", fy, "latitude", "degrees_north"),
                                   ("Mesh2d_edge_x", "nMesh2d_edge", ex, "longitude", "degrees_east"),
                                   ("Mesh2d_edge_y", "nMesh2d_edge", ey, "latitude", "degrees_north")):
        nc.var(nm, [dim], "d", vals, [("standard_name", std), ("units", un)])
    nc.var("time", ["time"], "d", times, [("standard_name", "time"), ("long_name", "time"),
                                          ("units", "seconds since " + start), ("calendar", "gregorian")])

    def face_attrs(long_name, unit):
        return [("long_name", long_name), ("units", unit), ("mesh", "Mesh2d"), ("location", "face")]

    def tvar(fn, levels, positions, loc_attrs):
        vals = array.array("f")   # (single precision, as the suite's 3D time-varying ancillaries are, to keep the file small)
        for r, t in enumerate(times):
            for k in range(len(levels)):
                for (x, y, i) in positions:
                    vals.append(fn(r, t, levels[k], k, x, y, i))
        return vals

    fpos = [(fx[i], fy[i], i) for i in range(nface)]
    epos = [(ex[i], ey[i], i) for i in range(nedge)]
    ramp = lambda t: t / (RECORD_SECONDS * (NRECORDS - 1))

    def theta(r, t, z, k, x, y, i):
        return interp(ph, pd, z) + 0.3 * shape(x, y) * (1.0 - 0.5 * z / height) + 0.4 * ramp(t) + 0.05 * math.sin(r + 0.3 * k)

    column_cache = {}

    def exner_column(r, x, y, i):
        """Exner at the W3 levels from the hydrostatic balance of the column's theta and humidity (virtual effect), with
        exner 1 (1e5 Pa) at the surface: d(exner)/dz = -g / (cp theta (1 + 0.608 q)), the midpoint rule on each layer
        with the theta and q at the layer's mid-height (the half level), from the one below."""
        key = (r, i)
        if key not in column_cache:
            t = times[r]
            col, p, zprev = [], 1.0, 0.0
            for k in range(nl):
                zk = z_half[k]
                zmid = 0.5 * (zprev + zk)
                th = theta(r, t, zmid, k, x, y, i)
                qq = q(r, t, zmid, k, x, y, i)
                p -= G / (CP * th * (1.0 + 0.608 * qq)) * (zk - zprev)
                zprev = zk
                col.append(p)
            column_cache[key] = col
        return column_cache[key]

    def exner(r, t, z, k, x, y, i):
        return exner_column(r, x, y, i)[k]

    def hwind(r, t, z, k, x, y, e):
        # (the case's start wind is u0 along the mesh's x axis; its y-normal part is about zero)
        base = u0 * (1.0 + 0.15 * shape(x, y)) if xnormal[e] else 0.5 * shape(x, y)
        return base + 0.5 * ramp(t) * (0.5 + 0.5 * math.cos(2.0 * z / height))

    def wwind(r, t, z, k, x, y, i):
        return 0.0

    def q(r, t, z, k, x, y, i):
        mr = interp(vh, vd, z) * (1.0 + 0.1 * shape(x, y) + 0.05 * ramp(t))
        return mr / (1.0 + mr)

    def cloud(peak, zc, w):
        return lambda r, t, z, k, x, y, i: peak * math.exp(-((z - zc) / w) ** 2) * max(0.0, 0.5 + 0.5 * shape(x, y)) * (0.5 + ramp(t))

    nc.var("theta", ("time", "full_levels", "nMesh2d_face"), "f", tvar(theta, z_full, fpos, None),
           face_attrs("air_potential_temperature", "K"))
    nc.var("exner", ("time", "half_levels", "nMesh2d_face"), "f", tvar(exner, z_half, fpos, None),
           face_attrs("exner_pressure", "1"))
    nc.var("h_wind", ("time", "half_levels", "nMesh2d_edge"), "f", tvar(hwind, z_half, epos, None),
           [("long_name", "horizontal_wind"), ("units", "m s-1"), ("mesh", "Mesh2d"), ("location", "edge")])
    nc.var("upward_wind", ("time", "full_levels", "nMesh2d_face"), "f", tvar(wwind, z_full, fpos, None),
           face_attrs("vertical_wind", "m s-1"))
    nc.var("q", ("time", "full_levels", "nMesh2d_face"), "f", tvar(q, z_full, fpos, None), face_attrs("specific_humidity", "1"))
    nc.var("qcl", ("time", "full_levels", "nMesh2d_face"), "f", tvar(cloud(2.0e-4, 2000.0, 700.0), z_full, fpos, None),
           face_attrs("specific_humidity_cloud_liquid", "1"))
    nc.var("qcf", ("time", "full_levels", "nMesh2d_face"), "f", tvar(cloud(5.0e-5, 6000.0, 1500.0), z_full, fpos, None),
           face_attrs("specific_humidity_cloud_ice", "1"))
    nc.var("qrain", ("time", "full_levels", "nMesh2d_face"), "f", tvar(cloud(2.0e-5, 1000.0, 500.0), z_full, fpos, None),
           face_attrs("mass_fraction_of_rain_in_air", "1"))
    out = os.path.join(case, "lbc", "alabc_lfric.nc")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    nc.write(out)
    print("stand-in LBCs: %s (%d records, %.1f MB)" % (out, NRECORDS, os.path.getsize(out) / 1e6))


if __name__ == "__main__":
    main()
