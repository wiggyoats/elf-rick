#!/usr/bin/env python3
"""Writes a stand-in lateral-boundary-condition file for a limited-area lfric_atm case (lbc_option 'um2lfric_file').
The values are synthetic and ours: smooth analytic functions of position, height and time built from the case's own
analytic start profiles (the theta and vapour profiles of its configuration.nml), and nothing of the Met Office's data.
The file has the layout, variable names, dimensions and time axis that lfric_atm reads through the suite's
file_def_lbcs.xml (file id "lbc"): theta, exner, h_wind, upward_wind, q, qcl, qcf, qrain on the prime mesh's faces or
edges, one record per LBC time.

    make_standin_lbcs.py CASE_DIR [MESH.nc] [--start-dump]      writes CASE_DIR/lbc/alabc_lfric.nc

With --start-dump it also writes CASE_DIR/dump/astart_lfric.nc, a start dump for the regional tasks (every field of the read_lfric_fd_dump
group of the suite's iodef_ral.xml): the atmosphere is the boundary file's first record, on the whole domain, and the surface is synthetic
(no snow), with the land, sea and orography patterns of make_standin_ancils.py --regional. The boundary file's wind is then another one too, in both
directions well away from zero and varying over the domain and with height, so that a wrong sign or a wrong order of the edges shows.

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
import make_standin_ancils as sa  # noqa: E402
from make_standin_ancils import NcFile  # noqa: E402

UM_LEVELS = os.path.join(HERE, "..", "..", "..", "lfric_core", "infrastructure", "um_levels.hpp")
G, CP, KAPPA = 9.80665, 1005.0, 287.05 / 1005.0
RD, P_ZERO, RECIP_EPSILON = 287.05, 1.0e5, 461.51 / 287.05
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


def write_start_dump(case, fx, fy, nedge, z_full, z_half, fpos, epos, theta, exner, hwind, q, water):
    """The start dump of the regional tasks: the fields of iodef_ral.xml's read_lfric_fd_dump group, all of them."""
    F = sa.Fields(*sa.regional_position(fx, fy))
    nl, n = len(z_half), len(fx)
    nc = NcFile()
    nc.atts = [("Conventions", "UGRID-1.0"), ("title", "Stand-in start dump: synthetic data, not from any real source")]
    n_land, n_layers, n_soil = 9, 27, 4
    for name, length in (("nMesh2d_face", n), ("nMesh2d_edge", nedge), ("full_levels", nl + 1), ("half_levels", nl), ("land_tiles", n_land),
                         ("snow_layers_and_tiles", n_layers), ("soil_levels", n_soil)):
        nc.dim(name, length)
    # the atmosphere at the start: the boundary file's functions at time 0, the specific humidities as mixing ratios
    mixing, theta_full = {}, []
    for name in ("m_v", "m_cl", "m_cf", "m_r"):
        mixing[name] = []
    for k in range(nl + 1):
        for (x, y, i) in fpos:
            spec = {"m_v": q(0, 0.0, z_full[k], k, x, y, i)}
            spec.update({c: f(0, 0.0, z_full[k], k, x, y, i) for c, f in water.items()})
            dry = 1.0 - sum(spec.values())
            for c, v in spec.items():
                mixing[c].append(v / dry)
            theta_full.append(theta(0, 0.0, z_full[k], k, x, y, i))
    exner_half, rho = [], []
    for k in range(nl):
        for (x, y, i) in fpos:
            e = exner(0, 0.0, z_half[k], k, x, y, i)
            exner_half.append(e)
            # the dry density of the equation of state, with the layer's mean of theta (1 + m_v / epsilon)
            tv = [theta_full[(k + j) * n + i] * (1.0 + mixing["m_v"][(k + j) * n + i] * RECIP_EPSILON) for j in (0, 1)]
            rho.append(P_ZERO / RD * e ** ((1.0 - KAPPA) / KAPPA) / (0.5 * (tv[0] + tv[1])))
    face3 = [0.0] * ((nl + 1) * n)
    sst = [t - 0.5 for t in F.sst(0)]
    thickness = [0.1, 0.25, 0.65, 2.0]   # (m, the soil levels)
    porosity = F.soil("sat")
    soil_moisture = [(0.6 * s if s > 0.0 else 0.25) * 1000.0 * dz for dz in thickness for s in porosity]
    soil_temperature = [t for dt in (0.0, -0.5, -1.0, -2.0) for t in ([290.0 + 0.1 * dt + 2.0 * math.sin(la) for la in F.lat])]
    # (tile temperatures a little apart; nothing here is below freezing, and there is no snow)
    tile_temperature = [290.0 + 0.3 * tile + 2.0 * math.sin(la) for tile in range(n_land) for la in F.lat]
    values = {
        "h_wind": [hwind(0, 0.0, z_half[k], k, x, y, e) for k in range(nl) for (x, y, e) in epos],
        "upward_wind": face3, "theta": theta_full, "rho": rho, "exner": exner_half, **mixing,
        "zh": [500.0] * n, "z0msea": [1.0e-4] * n, "dd_mf_cb": [0.0] * n,
        "liquid_fraction": [min(1.0, v / 1.0e-4) for v in mixing["m_cl"]], "frozen_fraction": [min(1.0, v / 5.0e-5) for v in mixing["m_cf"]],
        "soil_sat_frac": [0.05 if lf > 0.0 else 0.0 for lf in F.land], "water_table": [3.0] * n, "wetness_under_soil": [0.5] * n,
        "soil_temperature": soil_temperature, "soil_moisture": soil_moisture, "surface_conductance": [2.0e-3] * n,
        "tile_canopy_water": [0.0] * (n_land * n), "tile_temperature": tile_temperature, "tstar_sea_ice": [271.35] * n,
        "sea_ice_temperature": [271.35] * n, "tile_snow_mass": [0.0] * (n_land * n), "tile_n_snow_layers": [0.0] * (n_land * n),
        "tile_snow_depth": [0.0] * (n_land * n), "tile_snow_rgrain": [50.0] * (n_land * n), "snow_soot": [0.0] * n,
        "tile_snow_under_canopy": [0.0] * (n_land * n), "tile_snowpack_density": [109.0] * (n_land * n),
        "tile_snow_layer_thickness": [0.0] * (n_layers * n), "tile_snow_layer_ice_mass": [0.0] * (n_layers * n),
        "tile_snow_layer_liq_mass": [0.0] * (n_layers * n), "tile_snow_layer_temp": [273.15] * (n_layers * n),
        "tile_snow_layer_rgrain": [50.0] * (n_layers * n),
        # (low hills: the atmosphere above was balanced over a flat surface)
        "surface_altitude": [0.03 * h for h in F.orog], "tstar": sst,
    }
    values["bulk_fraction"] = [max(a, b) for a, b in zip(values["liquid_fraction"], values["frozen_fraction"])]
    values["area_fraction"] = values["bulk_fraction"]
    dims = {"half_level_edge_grid": ("half_levels", "nMesh2d_edge"), "half_level_face_grid": ("half_levels", "nMesh2d_face"),
            "full_level_face_grid": ("full_levels", "nMesh2d_face")}
    text = open(os.path.join(sa.FILE_DEF_DIR, "iodef_ral.xml")).read()
    group = re.search(r'<field_group id="read_lfric_fd_dump_field_group".*?</field_group>', text, re.S).group(0)
    for e in re.finditer(r"<field\s+([^>]*?)/?>", group):
        a = dict(re.findall(r'(\w+)="([^"]*)"', e.group(1)))
        d = dims[a["grid_ref"]] if "grid_ref" in a else ((a["axis_ref"],) if "axis_ref" in a else ()) + ("nMesh2d_face",)
        nc.var(a["name"], d, "d", array.array("d", values[a["name"]]),
               [("long_name", a["long_name"]), ("units", a["unit"]), ("mesh", "Mesh2d"), ("location", "edge" if d[-1] == "nMesh2d_edge" else "face")])
    out = os.path.join(case, "dump", "astart_lfric.nc")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    nc.write(out)
    print("stand-in start dump: %s (%d fields, %.1f MB)" % (out, len(nc.vars), os.path.getsize(out) / 1e6))


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    case = args[0]
    mesh = args[1] if len(args) > 1 else None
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

    def hwind_of_dump(r, t, z, k, x, y, e):
        # (the wind along y is northwards, 1.5 to 4.5 m/s, and LFRic's normals on a cell's S and N sides point southwards: out of it and into it)
        a, b = (x - cx) / sx, (y - cy) / sy
        up = 1.0 + 0.3 * z / height
        if xnormal[e]:
            return (u0 * (1.0 + 0.4 * math.sin(1.3 * a - 0.9 * b + 0.4)) + 0.5 * ramp(t)) * up
        return -(3.0 * (1.0 + 0.5 * math.cos(1.1 * a + 1.7 * b - 0.2)) + 0.5 * ramp(t)) * up

    def hwind(r, t, z, k, x, y, e):
        if "--start-dump" in sys.argv:
            return hwind_of_dump(r, t, z, k, x, y, e)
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
    if "--start-dump" in sys.argv:
        write_start_dump(case, fx, fy, nedge, z_full, z_half, fpos, epos, theta, exner, hwind, q,
                         {"m_cl": cloud(2.0e-4, 2000.0, 700.0), "m_cf": cloud(5.0e-5, 6000.0, 1500.0), "m_r": cloud(2.0e-5, 1000.0, 500.0)})


if __name__ == "__main__":
    main()
