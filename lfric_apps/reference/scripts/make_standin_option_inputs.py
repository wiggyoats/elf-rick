#!/usr/bin/env python3
"""Writes stand-in input files for some options whose own files are Met Office data: synthetic values, the layout and names of the
suite's file definitions (file_def_ancil_idealised.xml, file_def_ancil_surf.xml with the snow analysis of file_def_ancil_main.xml, and
file_def_ancil_reynolds.xml).

    make_standin_option_inputs.py idealised CASE_DIR MESH.nc LEVELS
        ancil/gas_mmr.nc (the gases of ancil_option 'idealised', LEVELS full levels) and ancil/internal_flux.nc
    make_standin_option_inputs.py surf CASE_DIR MESH.nc "YYYY-MM-DD HH:MM"
        ancil/surf/{sst,sea_ice,snow}.nc: the analyses of the sources 'surf', one record at the date (the Fortran wants it within the
        24 hours before the start)
    make_standin_option_inputs.py reynolds CASE_DIR MESH.nc YYYY-MM-DD DAYS
        ancil/reynolds/{sst,sea_ice}.nc: daily records at midnight from the date
    make_standin_option_inputs.py dump_fields CASE_DIR MESH.nc DUMP.nc
        ancil/dump_fields/dump_fields.nc: the fields that the regional tasks read from their start dump and the global dump DUMP.nc does not
        have: the wind normal to the cell faces (from the dump's zonal and meridional winds), the Exner pressure (from its density and
        temperature at the level of init_eos_height, and in hydrostatic balance from there over the surface altitude written here), the surface altitude (a tenth of
        the stand-in ancillary's), the sea surface temperature (half a degree below the stand-in ancillary's of January), and, for ancil_option
        'start_dump', the ozone (nine tenths of the stand-in ancillary's)
"""
import array
import datetime
import importlib.util
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.dont_write_bytecode = True
_spec = importlib.util.spec_from_file_location("make_standin_ancils", os.path.join(HERE, "make_standin_ancils.py"))
sa = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(sa)

EPOCH = datetime.datetime(2000, 1, 1)
N_LAND, NSMAX = 9, 3

# mass fractions at the bottom of the atmosphere: an envelope of hydrogen and helium with some heavier gases (ours, not the task's)
GASES = {"h2": 0.70, "he": 0.25, "h2o": 2.0e-2, "ch4": 5.0e-3, "co": 1.0e-3, "co2": 1.0e-3, "nh3": 1.0e-3}


def var(nc, name, dims, values, unit):
    nc.var(name, dims, "d", array.array("d", values), [("long_name", name), ("units", unit), ("mesh", "Mesh2d"), ("location", "face")])


def time_var(nc, dates, unit):
    div = {"days": 86400.0, "hours": 3600.0}[unit]
    nc.dim("time", len(dates))
    nc.var("time", ["time"], "d", [(d - EPOCH).total_seconds() / div for d in dates],
           [("standard_name", "time"), ("long_name", "time"), ("units", unit + " since 2000-01-01 00:00:00"), ("calendar", "gregorian")])


def save(nc, *path):
    p = os.path.join(*path)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    nc.write(p)
    print("stand-in input:", os.path.relpath(p, path[0]))


def idealised(case, lons, lats, levels):
    F = sa.Fields(lons, lats)
    nc = sa.base_file(lons, lats)
    nc.dim("full_levels", levels)
    for i, (gas, bottom) in enumerate(GASES.items()):
        values = []
        for k in range(levels):
            fall = 1.0 - 0.4 * k / (levels - 1) if gas not in ("h2", "he") else 1.0
            values += [bottom * fall * (1.0 + 0.05 * math.sin(2.0 * lo + 0.6 * i) * math.cos(la)) for lo, la in zip(F.lon, F.lat)]
        var(nc, gas, ("full_levels", "nMesh2d_face"), values, "kg kg-1")
    save(nc, case, "ancil", "gas_mmr.nc")
    nc = sa.base_file(lons, lats)
    var(nc, "internal_flux", ("nMesh2d_face",), [6.0 + 3.0 * math.sin(la) + 1.5 * math.cos(3.0 * lo) * math.cos(la) for lo, la in zip(F.lon, F.lat)],
        "W m-2")
    save(nc, case, "ancil", "internal_flux.nc")


def surf(case, lons, lats, date):
    F = sa.Fields(lons, lats)
    month = date.month - 1
    nc = sa.base_file(lons, lats)
    time_var(nc, [date], "days")
    var(nc, "surface_temperature", ("time", "nMesh2d_face"), F.sst(month), "K")
    save(nc, case, "ancil", "surf", "sst.nc")
    nc = sa.base_file(lons, lats)
    time_var(nc, [date], "hours")
    nc.dim("sea_ice_categories", 1)
    var(nc, "sea_ice_area_fraction", ("sea_ice_categories", "time", "nMesh2d_face"), F.sea_ice_fraction(month), "1")
    var(nc, "sea_ice_thickness", ("sea_ice_categories", "time", "nMesh2d_face"), F.sea_ice_thickness(month), "m")
    save(nc, case, "ancil", "surf", "sea_ice.nc")
    # one layer of snow of 300 kg m-3 poleward of 50 degrees on every tile but the last (land ice), deeper towards the pole
    nc = sa.base_file(lons, lats)
    time_var(nc, [date], "hours")
    nc.dim("land_tiles", N_LAND)
    nc.dim("snow_layers_and_tiles", N_LAND * NSMAX)
    depth = [0.1 * max(0.0, math.degrees(abs(la)) - 50.0) / 40.0 for la in F.lat]
    fields = {"tile_snow_rgrain": lambda d: 100.0 if d > 0.0 else 50.0, "tile_snow_mass": lambda d: 300.0 * d, "snow_under_canopy": lambda d: 0.0,
              "snow_depth": lambda d: d, "snowpack_density": lambda d: 300.0 if d > 0.0 else 109.0, "n_snow_layers_real": lambda d: 1.0 if d > 0.0 else 0.0}
    units = {"tile_snow_rgrain": "microns", "tile_snow_mass": "kg m-2", "snow_under_canopy": "kg m-2", "snow_depth": "m", "snowpack_density": "kg m-3",
             "n_snow_layers_real": "1"}
    for name, f in fields.items():
        values = []
        for tile in range(N_LAND):
            values += [f(d if tile < N_LAND - 1 else 0.0) for d in depth]
        var(nc, name, ("time", "land_tiles", "nMesh2d_face"), values, units[name])
    layers = {"tile_snow_layer_thickness": (lambda d: d, 0.0, "m"), "tile_snow_layer_temp": (lambda d: 265.0, 273.15, "K"),
              "snow_layer_ice_mass": (lambda d: 300.0 * d, 0.0, "kg m-2"), "snow_layer_liq_mass": (lambda d: 0.0, 0.0, "kg m-2"),
              "snow_layer_rgrain": (lambda d: 100.0, 50.0, "microns")}
    for name, (f, none, unit) in layers.items():
        values = []
        for tile in range(N_LAND):
            for layer in range(NSMAX):  # (the layer fastest, as process_snow indexes them)
                values += [f(d) if d > 0.0 and layer == 0 and tile < N_LAND - 1 else none for d in depth]
        var(nc, name, ("time", "snow_layers_and_tiles", "nMesh2d_face"), values, unit)
    save(nc, case, "ancil", "surf", "snow.nc")


def reynolds(case, lons, lats, first, days):
    F = sa.Fields(lons, lats)
    dates = [first + datetime.timedelta(days=d) for d in range(days)]
    sst, ice = [], []
    for i, d in enumerate(dates):
        # (each day differs, so that a wrong record shows)
        sst += [v + 0.25 * i for v in F.sst(d.month - 1)]
        ice += [min(1.0, v * (1.0 - 0.02 * i)) for v in F.sea_ice_fraction(d.month - 1)]
    nc = sa.base_file(lons, lats)
    time_var(nc, dates, "days")
    var(nc, "surface_temperature", ("time", "nMesh2d_face"), sst, "K")
    save(nc, case, "ancil", "reynolds", "sst.nc")
    nc = sa.base_file(lons, lats)
    time_var(nc, dates, "hours")
    var(nc, "sea_ice_area_fraction", ("time", "nMesh2d_face"), ice, "1")
    save(nc, case, "ancil", "reynolds", "sea_ice.nc")


def dump_fields(case, lons, lats, mesh, dump):
    lbc_spec = importlib.util.spec_from_file_location("make_standin_lbcs", os.path.join(HERE, "make_standin_lbcs.py"))
    sys.path.insert(0, HERE)
    lb = importlib.util.module_from_spec(lbc_spec)
    lbc_spec.loader.exec_module(lb)
    F = sa.Fields(lons, lats)
    n = len(lons)
    nml = os.path.join(case, "configuration.nml")
    eta = lb.eta_levels(lb.read_nml_list(nml, "extrusion", "method").strip("'"))
    top = float(lb.read_nml_list(nml, "extrusion", "domain_height"))
    eta_c = min(1.0, float(lb.read_nml_list(nml, "extrusion", "stretching_height")) / top)
    nl = len(eta) - 1
    ew, ns, rho = (lb.ncdump_var(dump, v) for v in ("ew_wind", "ns_wind", "rho"))
    theta, mv = (lb.ncdump_var(dump, v) for v in ("theta", "m_v"))
    assert len(rho) == nl * n and len(theta) == (nl + 1) * n

    # --- the wind on the edges: the mean of the two cells' wind vectors along the edge's normal, which in LFRic points into the cell on its W
    # and N sides and out of it on its S and E sides (W S E N is the order of face_edges): the same way for both cells, across panels too
    nx, ny = lb.ncdump_var(mesh, "dynamics_node_x"), lb.ncdump_var(mesh, "dynamics_node_y")
    en = [int(v) - 1 for v in lb.ncdump_var(mesh, "dynamics_edge_nodes")]
    fe = [int(v) - 1 for v in lb.ncdump_var(mesh, "dynamics_face_edges")]
    nedge = len(en) // 2

    def xyz(lon_deg, lat_deg):
        lo, la = math.radians(lon_deg), math.radians(lat_deg)
        return (math.cos(la) * math.cos(lo), math.cos(la) * math.sin(lo), math.sin(la))

    def dot(a, b):
        return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]

    def cross(a, b):
        return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])

    nodes = [xyz(a, b) for a, b in zip(nx, ny)]
    normal, cells = [None] * nedge, [[] for _ in range(nedge)]
    for f in range(n):
        centre = xyz(lons[f], lats[f])
        for side in range(4):   # W S E N
            e = fe[4 * f + side]
            v = cross(nodes[en[2 * e]], nodes[en[2 * e + 1]])   # (normal to the edge's great circle: a tangent to the sphere on the edge)
            size = math.sqrt(dot(v, v))
            outward = -dot(v, centre)                           # (positive when v points out of the cell)
            s = (1.0 if outward > 0.0 else -1.0) * (1.0 if side in (1, 2) else -1.0) / size
            v = (s * v[0], s * v[1], s * v[2])
            if normal[e] is not None and dot(v, normal[e]) < 0.0:
                sys.exit("edge %d: its two cells give opposite normals" % (e + 1))
            normal[e] = v
            cells[e].append(f)
    east = [(-math.sin(lo), math.cos(lo), 0.0) for lo in F.lon]
    north = [(-math.sin(la) * math.cos(lo), -math.sin(la) * math.sin(lo), math.cos(la)) for lo, la in zip(F.lon, F.lat)]
    along = [[(f, dot(east[f], normal[e]) / len(cells[e]), dot(north[f], normal[e]) / len(cells[e])) for f in cells[e]] for e in range(nedge)]
    h_wind = array.array("d")
    for k in range(nl):
        for e in range(nedge):
            h_wind.append(sum(ew[k * n + f] * a + ns[k * n + f] * b for f, a, b in along[e]))

    # --- the Exner pressure
    altitude = [0.1 * h for h in F.orog]
    kappa, cp, g = lb.KAPPA, lb.CP, lb.G

    def height(e, h):   # eta2z_smooth
        return e * top + ((1.0 - e / eta_c) ** 2 * h if e < eta_c else 0.0)

    # (the level nearest init_eos_height, a percentage of the levels' eta, as get_nearest_level has it)
    eos = 0.01 * float(lb.read_nml_list(nml, "initialization", "init_eos_height"))
    start = min(nl - 1, min(range(len(eta)), key=lambda k: abs(eta[k] - eos)))
    exner = array.array("d", bytes(8 * nl * n))
    for f in range(n):
        tv = [theta[k * n + f] * (1.0 + mv[k * n + f] * lb.RECIP_EPSILON) for k in range(nl + 1)]
        load = [1.0 + mv[k * n + f] for k in range(nl + 1)]
        z = [height(e, altitude[f]) for e in eta]
        exner[start * n + f] = (lb.RD / lb.P_ZERO * rho[start * n + f] * 0.5 * (tv[start] + tv[start + 1])) ** (kappa / (1.0 - kappa))
        for k in range(start + 1, nl):
            exner[k * n + f] = exner[(k - 1) * n + f] - g * load[k] / (cp * tv[k]) * 0.5 * (z[k + 1] - z[k - 1])
        for k in range(start - 1, -1, -1):
            exner[k * n + f] = exner[(k + 1) * n + f] + g * load[k + 1] / (cp * tv[k + 1]) * 0.5 * (z[k + 2] - z[k])

    nc = sa.base_file(lons, lats)
    nc.dim("half_levels", nl)
    nc.dim("nMesh2d_edge", nedge)
    nc.var("h_wind", ("half_levels", "nMesh2d_edge"), "d", h_wind,
           [("long_name", "horizontal_wind"), ("units", "m s-1"), ("mesh", "Mesh2d"), ("location", "edge")])
    var(nc, "exner", ("half_levels", "nMesh2d_face"), exner, "1")
    var(nc, "surface_altitude", ("nMesh2d_face",), altitude, "m")
    nc.dim("full_levels", nl + 1)
    var(nc, "ozone", ("full_levels", "nMesh2d_face"), [0.9 * sa.ozone_profile(k, 0, la) for k in range(nl + 1) for la in F.lat], "kg kg-1")
    var(nc, "tstar", ("nMesh2d_face",), [t - 0.5 for t in F.sst(0)], "K")
    save(nc, case, "ancil", "dump_fields", "dump_fields.nc")


def main():
    if len(sys.argv) < 5:
        sys.exit(__doc__)
    what, case, mesh = sys.argv[1:4]
    lons, lats = sa.read_face_centres(mesh)
    if what == "idealised":
        idealised(case, lons, lats, int(sys.argv[4]))
    elif what == "surf":
        surf(case, lons, lats, datetime.datetime.strptime(sys.argv[4], "%Y-%m-%d %H:%M"))
    elif what == "reynolds":
        reynolds(case, lons, lats, datetime.datetime.strptime(sys.argv[4], "%Y-%m-%d"), int(sys.argv[5]))
    elif what == "dump_fields":
        dump_fields(case, lons, lats, mesh, sys.argv[4])
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
