#!/usr/bin/env python3
"""Writes a stand-in IAU (incremental analysis update) increment file for an lfric_atm case with `iau=.true.`.
The values are synthetic and ours: smooth analytic patterns of position and height scaled to plausible analysis-increment
sizes, and nothing of the Met Office's data (reference/data-incoming is never read). The file has the layout, names and
dimensions lfric_atm reads through the suite's file_def_iau.xml (file id "iau": u_in_w3, v_in_w3, exner, q, qcf, qcl,
rho_r2 or rho, theta; one record, no time axis: operation "once"), on the prime mesh's faces.

    make_standin_iau.py CASE_DIR [MESH.nc] [--pert] [--dry-rho] [--addinf] [--bcorr] [--ainc-multi] [--surf] [--sst]

writes CASE_DIR/iau/iau_inc.nc and, with the options, the other increment files the suite's da, eda and eda_jada opts read:
  --pert        iau_pert.nc: the control-pert increments, named <field>_inc as the suite's file_def_iau.xml "iau_pert" file reads them
  --addinf      iau_addinf_start.nc (read at initialisation) and iau_addinf_01.nc, iau_addinf_02.nc (the multifile reads)
  --bcorr       iau_bcorr_start.nc and iau_bcorr_01.nc
  --ainc-multi  iau_ainc_01.nc and iau_ainc_02.nc (the multifile analysis increments)
  --surf        iau_surf.nc: land-surface increments (tile and soil temperature, soil moisture, snow layer temperature)
  --sst         iau_sst.nc: the sea surface temperature increment
The multifile files (addinf, bcorr, ainc) are read through files that lfric_atm registers itself, so their variables carry the
LFRic field names (u_in_w3_inc, ..., rho_r2_inc), which are the names of the "iau_pert" file as well. They are tendencies
(per second) for the options the suite sets iau_tendency_* for, so they are made small (see TENDENCY).
The density increment is the wet density times r squared, `rho_r2` (iau_wet_density). With --dry-rho the files also hold the
dry density increment `rho` (named rho_inc in the multifile files and the pert file): the suite's file definition has no such
field, so a case that reads dry-density increments carries a file_def_iau.xml with `rho_inc` and `rho_pert_inc` added.
The suite's file definition also lists dust1_mmr and dust2_mmr, which XIOS reads with the rest (lfric_atm does not use them).

The patterns are chosen to exercise the increment's limiters: a patch where the vapour increment is more negative than
the vapour (the q_limit_test_kernel's floor), cloud increments of both signs (positive liquid and ice, negative liquid and
ice that empty cloud), and increments through the stratosphere (the tropopause limits). The files are NetCDF classic
(64-bit offset) written with the standard library alone, by make_standin_ancils.NcFile.
"""
import array
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from make_standin_ancils import NcFile  # noqa: E402
from make_standin_lbcs import ncdump_var, read_nml_list, eta_levels  # noqa: E402

PLANET_RADIUS = 6371229.0
TENDENCY = 1.0 / 3600.0   # the size of a tendency increment (per second) against an increment of the same pattern


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    pert = "--pert" in sys.argv
    dry_rho = "--dry-rho" in sys.argv
    case = args[0]
    nml = os.path.join(case, "configuration.nml")
    mesh = args[1] if len(args) > 1 else os.path.join(case, re.search(r"file_prefix='([^']*)'", open(nml).read()).group(1) + ".nc")
    method = read_nml_list(nml, "extrusion", "method").strip("'")
    height = float(read_nml_list(nml, "extrusion", "domain_height"))
    eta = eta_levels(method)
    nl = len(eta) - 1
    z_full = [e * height for e in eta]                                   # Wtheta levels (surface to lid)
    z_half = [0.5 * (eta[k] + eta[k + 1]) * height for k in range(nl)]  # W3 levels
    lon = [math.radians(x) for x in ncdump_var(mesh, "dynamics_face_x")]
    lat = [math.radians(x) for x in ncdump_var(mesh, "dynamics_face_y")]
    nface = len(lon)

    def pat(i, a, b, c):   # a smooth pattern in [-1, 1] over the sphere
        return math.sin(a * lon[i] + c) * math.cos(b * lat[i] - 0.5 * c)

    def gauss(z, z0, w):
        return math.exp(-((z - z0) / w) ** 2)

    def q_bg(z):
        return 0.015 * math.exp(-z / 2500.0)

    def rho_ref(z):
        return 1.2 * math.exp(-z / 8500.0)

    def exner_ref(z):
        return max(0.02, 1.0 - 9.80665 * z / (1005.0 * 300.0))

    def make(seed, scale, dust=True):
        """(name, dims, values, long_name, unit) of every increment; `seed` shifts the patterns and `scale` their size."""
        def u(i, z):
            return scale * (2.0 * pat(i, 2.0, 1.0, seed + 0.3) * gauss(z, 10000.0, 7000.0) + 0.3 * pat(i, 5.0, 2.0, seed))

        def v(i, z):
            return scale * (1.5 * pat(i, 3.0, 1.5, seed + 1.1) * gauss(z, 9000.0, 6000.0) + 0.2 * pat(i, 4.0, 3.0, seed + 2.0))

        def theta(i, z):
            return scale * (0.5 * pat(i, 2.5, 1.2, seed + 0.7) * math.exp(-z / 12000.0) + 0.3 * pat(i, 3.5, 1.0, seed + 1.9) * gauss(z, 3000.0, 2500.0))

        def exner(i, z):
            return scale * 2.0e-4 * exner_ref(z) * pat(i, 2.0, 1.3, seed + 2.2) * math.exp(-z / 20000.0)

        def q(i, z):
            s = pat(i, 2.2, 1.1, seed + 0.4)
            inc = 0.25 * q_bg(z) * s
            if pat(i, 1.0, 1.0, seed + 0.9) > 0.85 and z < 4000.0:   # a patch emptied of vapour: the floor is reached
                inc = -1.5 * q_bg(z)
            return scale * inc

        def qcl(i, z):
            s = pat(i, 3.0, 1.7, seed + 0.2)
            return scale * 4.0e-5 * s * gauss(z, 2200.0, 1200.0) + scale * 1.0e-5 * pat(i, 6.0, 2.0, seed) * gauss(z, 900.0, 500.0)

        def qcf(i, z):
            s = pat(i, 2.6, 1.4, seed + 1.4)
            return scale * 2.0e-5 * s * gauss(z, 7000.0, 2500.0)

        def rho(i, z):
            return scale * 0.01 * rho_ref(z) * pat(i, 2.1, 1.2, seed + 0.5)

        def dust(i, z, k):   # (read by XIOS with the other fields of the file definition; lfric_atm does not use them)
            return scale * 1.0e-9 * k * (1.0 + pat(i, 2.0, 1.0, seed)) * gauss(z, 1500.0, 1500.0)

        fields = [("u_in_w3", u, z_half, "half_levels", "eastward_wind_inc", "m s-1"),
                  ("v_in_w3", v, z_half, "half_levels", "southward_wind_inc", "m s-1"),
                  ("exner", exner, z_half, "half_levels", "exner_pressure_inc", "kg m-1 s-2"),
                  ("q", q, z_full, "full_levels", "specific humidity_inc", "1"),
                  ("qcf", qcf, z_full, "full_levels", "specific_humidity_cloud_ice_inc", "1"),
                  ("qcl", qcl, z_full, "full_levels", "specific_humidity_cloud_liquid_inc", "1"),
                  ("theta", theta, z_full, "full_levels", "air_potential_temperature_inc", "K"),
                  ("dust1_mmr", lambda i, z: dust(i, z, 1.0), z_full, "full_levels", "dust_division_1_mass_mixing_ratio_inc", "kg kg-1"),
                  ("dust2_mmr", lambda i, z: dust(i, z, 2.0), z_full, "full_levels", "dust_division_2_mass_mixing_ratio_inc", "kg kg-1")]

        def rho_r2(i, z):
            return rho(i, z) * (PLANET_RADIUS + z) ** 2
        fields.append(("rho_r2", rho_r2, z_half, "half_levels", "density_times_r_squared_inc", "kg m-1"))
        if dry_rho:   # (a different pattern from the wet density's: the dry density has its own field)
            fields.append(("rho", lambda i, z: 0.8 * rho(i, z) * math.cos(0.7 * lon[i]), z_half, "half_levels", "density_inc", "kg m-3"))
        if not dust:
            fields = [f for f in fields if not f[0].startswith("dust")]
        out = []
        for name, fn, zs, dim, long_name, unit in fields:
            vals = array.array("d")
            for k, z in enumerate(zs):
                for i in range(nface):
                    vals.append(fn(i, z))
            out.append((name, (dim, "nMesh2d_face"), vals, long_name, unit))
        return out

    def base_nc(title):
        nc = NcFile()
        nc.dim("nMesh2d_face", nface)
        nc.atts = [("Conventions", "UGRID-1.0"), ("title", title)]
        nc.var("Mesh2d", [], "i", [0], [("cf_role", "mesh_topology"), ("topology_dimension", 2),
                                        ("face_coordinates", "Mesh2d_face_x Mesh2d_face_y")])
        for nm, vals, std, un in (("Mesh2d_face_x", [math.degrees(x) for x in lon], "longitude", "degrees_east"),
                                  ("Mesh2d_face_y", [math.degrees(x) for x in lat], "latitude", "degrees_north")):
            nc.var(nm, ["nMesh2d_face"], "d", vals, [("standard_name", std), ("units", un)])
        return nc

    def save(nc, path, what):
        os.makedirs(os.path.dirname(path), exist_ok=True)
        nc.write(path)
        print("stand-in IAU %s: %s (%.1f MB)" % (what, path, os.path.getsize(path) / 1e6))

    def write(path, fields, suffix, title):
        nc = base_nc(title)
        nc.dim("half_levels", nl)
        nc.dim("full_levels", nl + 1)
        for name, dims, vals, long_name, unit in fields:
            nc.var(name + suffix, dims, "d", vals, [("long_name", long_name), ("units", unit), ("mesh", "Mesh2d"),
                                                    ("location", "face"), ("online_operation", "once")])
        save(nc, path, "increments")

    def land(i):   # a smooth stand-in land mask: the land-surface increments are the missing-data value elsewhere
        return pat(i, 1.0, 1.0, 0.3) > -0.35

    def write_surf(path):
        nc = base_nc("Stand-in IAU land-surface increments: synthetic data, not from any real source")
        n_tiles, n_soil, n_snow = 9, 4, 27
        nc.dim("land_tiles", n_tiles)
        nc.dim("soil_levels", n_soil)
        nc.dim("snow_layers_and_tiles", n_snow)
        rmdi = -1073741824.0

        def block(axis, n, fn, name, long_name, unit):
            vals = array.array("d")
            for k in range(n):
                for i in range(nface):
                    vals.append(fn(i, k) if land(i) else rmdi)
            nc.var(name, (axis, "nMesh2d_face"), "d", vals, [("long_name", long_name), ("units", unit), ("mesh", "Mesh2d"),
                                                             ("location", "face"), ("online_operation", "once")])
        block("land_tiles", n_tiles, lambda i, k: 1.2 * pat(i, 2.0, 1.0, 0.4 + 0.3 * k), "tile_temperature",
              "land_tile_temperature_inc", "K")
        block("snow_layers_and_tiles", n_snow, lambda i, k: 1.5 * pat(i, 3.0, 1.0, 0.9 + 0.2 * k), "tile_snow_layer_temp",
              "snow_layer_temperature_on_tiles_inc", "K")

        def soil_moist(i, k):   # kg m-2: small both ways, and patches that reach the limits (wilting point's tenth, saturation)
            dz = (0.1, 0.25, 0.65, 2.0)[k]
            g = pat(i, 1.0, 1.0, 1.1)
            if g > 0.9:
                return 3000.0 * dz
            if g < -0.9:
                return -3000.0 * dz
            return 40.0 * dz * pat(i, 2.4, 1.3, 0.2 + 0.5 * k)
        block("soil_levels", n_soil, soil_moist, "soil_moisture", "soil_moisture_inc", "kg m-2")
        block("soil_levels", n_soil, lambda i, k: (1.0 - 0.15 * k) * pat(i, 1.8, 1.4, 0.6 + 0.4 * k), "soil_temperature",
              "soil_temperature_inc", "K")
        save(nc, path, "land-surface increments")

    def write_sst(path):
        nc = base_nc("Stand-in IAU sea surface temperature increment: synthetic data, not from any real source")
        vals = array.array("d", [1.5 * pat(i, 2.0, 1.5, 0.8) + 0.4 * pat(i, 5.0, 2.0, 0.1) for i in range(nface)])
        nc.var("tstar", ("nMesh2d_face",), "d", vals, [("long_name", "Sea surface temperature"), ("units", "K"), ("mesh", "Mesh2d"),
                                                         ("location", "face"), ("online_operation", "once")])
        save(nc, path, "sea surface temperature increment")

    d = os.path.join(case, "iau")
    title = "Stand-in IAU %s: synthetic data, not from any real source"
    write(os.path.join(d, "iau_inc.nc"), make(0.0, 1.0, True), "", title % "increments")
    if pert:
        write(os.path.join(d, "iau_pert.nc"), make(1.7, 0.6 * (TENDENCY if "--tendency-pert" in sys.argv else 1.0), True), "_inc",
              title % "perturbation increments")
    # the files the multifile reads (names of the LFRic fields); tendencies (per second) are made small: the suite applies
    # them with the weight dt
    for opt, seeds in (("--addinf", ("start", 2.3, "01", 3.1, "02", 4.4)), ("--bcorr", ("start", 5.2, "01", 6.1)),
                       ("--ainc-multi", ("01", 7.3, "02", 8.2))):
        if opt in sys.argv:
            kind = opt[2:].replace("-multi", "")
            for tag, seed in zip(seeds[0::2], seeds[1::2]):
                scale = 0.8 if kind == "ainc" else TENDENCY
                write(os.path.join(d, "iau_%s_%s.nc" % (kind, tag)), make(seed, scale, False), "_inc", title % (kind + " increments"))
    if "--surf" in sys.argv:
        write_surf(os.path.join(d, "iau_surf.nc"))
    if "--sst" in sys.argv:
        write_sst(os.path.join(d, "iau_sst.nc"))


if __name__ == "__main__":
    main()
