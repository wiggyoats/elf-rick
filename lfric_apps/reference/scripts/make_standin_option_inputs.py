#!/usr/bin/env python3
"""Writes stand-in input files for three options whose own files are Met Office data: synthetic values, the layout and names of the
suite's file definitions (file_def_ancil_idealised.xml, file_def_ancil_surf.xml with the snow analysis of file_def_ancil_main.xml, and
file_def_ancil_reynolds.xml).

    make_standin_option_inputs.py idealised CASE_DIR MESH.nc LEVELS
        ancil/gas_mmr.nc (the gases of ancil_option 'idealised', LEVELS full levels) and ancil/internal_flux.nc
    make_standin_option_inputs.py surf CASE_DIR MESH.nc "YYYY-MM-DD HH:MM"
        ancil/surf/{sst,sea_ice,snow}.nc: the analyses of the sources 'surf', one record at the date (the Fortran wants it within the
        24 hours before the start)
    make_standin_option_inputs.py reynolds CASE_DIR MESH.nc YYYY-MM-DD DAYS
        ancil/reynolds/{sst,sea_ice}.nc: daily records at midnight from the date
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
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
