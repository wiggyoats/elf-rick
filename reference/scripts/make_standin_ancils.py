#!/usr/bin/env python3
"""Writes stand-in ancillary files for the suite's nwp_gal10-C12 task (ancil_option 'fixed' or 'updating') on the C12
mesh.  The files are synthetic, smooth in longitude, latitude, height and month, and are ours: they have the file
layout, variable names, dimensions and time axes that the Fortran reads (lfric_atm's init_ancils_mod, gungho_setup_io_mod
and the rose-stem file_def_ancil_*.xml), and nothing of the Met Office's data.

    make_standin_ancils.py CASE_DIR [MESH.nc]      writes CASE_DIR/ancil/<the paths of rose-app.conf>.nc

Variable names and the order of the axes are taken from the rose-stem file definitions, so that they cannot drift
from what XIOS reads.  The files are NetCDF classic (64-bit offset), written here with the standard library alone
(no numpy or netCDF4 needed); the 3D time-varying ones (ozone, aerosols) hold single precision, the rest double.

Mesh: the face centres are read from the mesh file with ncdump (the files are in the mesh's global cell order, as the
start dump is).
"""
import array
import math
import os
import re
import struct
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
FILE_DEF_DIR = os.path.join(HERE, "..", "src", "lfric_apps", "rose-stem", "app", "lfric_atm", "file")

# rose-app.conf paths (relative to files:ancil_directory) -> the XIOS file id of file_def_ancil_*.xml
PATHS = {
    "orography_subgrid_ancil": "orography/gmted_ramp2/qrparm.orog",
    "orography_mean_ancil": "orography/gmted_ramp2/qrparm.orog",
    "land_area_ancil": "land_sea_mask/etop01/qrparm.landfrac",
    "hydtop_ancil": "hydrol_lsh/hydrosheds/qrparm.hydtop",
    "surface_frac_ancil": "vegetation/fractions_cci/qrparm.veg.frac.fixed",
    "plant_func_ancil": "vegetation/func_type_modis/qrparm.veg.func.fixed",
    "soil_ancil": "soil_parameters/hwsd_vg/qrparm.soil.fixed",
    "soil_rough_ancil": "soil_roughness/prigent12/qrparm.soil_roughness",
    "soil_dust_ancil": "soil_dust/hwsd/qrparm.soil.dust.one_mrel",
    "sea_ancil": "general_sea/GlobColour/qrclim.sea",
    "sst_ancil": "sstice/hadisst_6190/qrclim.sstice_sst",
    "sea_ice_ancil": "sstice/hadisst_6190/qrclim.sstice_ice",
    "ozone_ancil": "ozone/sparc/1994-2005/qrclim.ozone_L70_O70",
    "aerosols_ancil": "aerosol_clims/glomap/qrclim.aerosols70.fixed",
}
# which file_def_ancil_*.xml defines each file
DEF_FILES = ["file_def_ancil_main.xml", "file_def_ancil_gal.xml", "file_def_ancil_hadisst.xml"]

AXIS_LEN = {"land_tiles": 9, "plant_func_types": 5, "dust_divisions": 6, "full_levels": 71, "time": 12,
            "sea_ice_categories": 1}
NLEV = 71
REF_DATE_HOURS = "hours since 2000-01-01 00:00:00"
REF_DATE_DAYS = "days since 2000-01-01 00:00:00"
DAYS_IN_MONTH = [31, 29, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]  # the year 2000 (a leap year)


# ----------------------------------------------------------------------------------------------------------------
# A NetCDF classic (CDF-2) writer

NC_CHAR, NC_INT, NC_FLOAT, NC_DOUBLE = 2, 4, 5, 6


def pad4(b):
    return b + b"\0" * (-len(b) % 4)


def nc_name(s):
    b = s.encode()
    return struct.pack(">i", len(b)) + pad4(b)


def nc_att(name, value):
    if isinstance(value, str):
        b = value.encode()
        return nc_name(name) + struct.pack(">ii", NC_CHAR, len(b)) + pad4(b)
    if isinstance(value, int):
        return nc_name(name) + struct.pack(">iii", NC_INT, 1, value)
    return nc_name(name) + struct.pack(">iid", NC_DOUBLE, 1, value)


def nc_att_list(atts):
    if not atts:
        return struct.pack(">ii", 0, 0)
    return struct.pack(">ii", 12, len(atts)) + b"".join(nc_att(k, v) for k, v in atts)


class NcFile:
    def __init__(self):
        self.dims = []   # (name, length)
        self.vars = []   # (name, dimnames, type char 'd','f','i', array, attrs)
        self.atts = []

    def dim(self, name, n):
        if name not in [d[0] for d in self.dims]:
            self.dims.append((name, n))

    def var(self, name, dims, kind, data, attrs=()):
        self.vars.append((name, tuple(dims), kind, data, list(attrs)))

    def write(self, path):
        dimid = {n: i for i, (n, _) in enumerate(self.dims)}
        hdr = b"CDF\x02" + struct.pack(">i", 0)
        hdr += struct.pack(">ii", 10, len(self.dims)) + b"".join(nc_name(n) + struct.pack(">i", l) for n, l in self.dims)
        hdr += nc_att_list(self.atts)
        types = {"d": NC_DOUBLE, "f": NC_FLOAT, "i": NC_INT}
        sizes = {"d": 8, "f": 4, "i": 4}
        vhdrs = []
        for (name, dims, kind, data, attrs) in self.vars:
            n = 1
            for d in dims:
                n *= dict(self.dims)[d]
            assert len(data) == n, (name, len(data), n)
            vsize = n * sizes[kind]
            vsize += -vsize % 4
            vhdrs.append((name, dims, kind, attrs, vsize))
        # header size: every var entry is fixed width except its name, dims and attributes (all known)
        def var_entry(v, begin):
            name, dims, kind, attrs, vsize = v
            return (nc_name(name) + struct.pack(">i", len(dims)) + b"".join(struct.pack(">i", dimid[d]) for d in dims)
                    + nc_att_list(attrs) + struct.pack(">ii", types[kind], min(vsize, 2**32 - 1)) + struct.pack(">q", begin))
        vlist_len = 8 + sum(len(var_entry(v, 0)) for v in vhdrs)
        offset = len(hdr) + vlist_len
        entries, begins = [], []
        for v in vhdrs:
            begins.append(offset)
            offset += v[4]
        body = struct.pack(">ii", 11, len(vhdrs)) + b"".join(var_entry(v, b) for v, b in zip(vhdrs, begins))
        with open(path, "wb") as f:
            f.write(hdr + body)
            for (name, dims, kind, data, attrs) in self.vars:
                a = array.array(kind, data) if not isinstance(data, array.array) else data
                if sys.byteorder == "little":
                    a = array.array(a.typecode, a)
                    a.byteswap()
                b = a.tobytes()
                f.write(b + b"\0" * (-len(b) % 4))


# ----------------------------------------------------------------------------------------------------------------
# The mesh and the rose-stem file definitions

def read_face_centres(mesh):
    out = subprocess.run(["ncdump", "-v", "dynamics_face_x,dynamics_face_y", mesh], check=True, capture_output=True,
                         text=True).stdout
    res = {}
    for name in ("dynamics_face_x", "dynamics_face_y"):
        m = re.search(name + r" =\s*([^;]*);", out[out.index("data:"):])
        res[name] = [float(x) for x in m.group(1).replace("\n", " ").split(",")]
    return res["dynamics_face_x"], res["dynamics_face_y"]


def read_file_defs():
    """file id -> (list of field dicts); fields keep id, name, unit, long_name, grid_ref, axis_ref, domain_ref."""
    files = {}
    for fn in DEF_FILES:
        text = open(os.path.join(FILE_DEF_DIR, fn)).read()
        for fm in re.finditer(r'<file id="(\w+)"[^>]*>(.*?)</file>', text, re.S):
            fields = []
            for e in re.finditer(r"<field\s+([^>]*?)/?>", fm.group(2)):
                attrs = dict(re.findall(r'(\w+)="([^"]*)"', e.group(1)))
                fields.append(attrs)
            files[fm.group(1)] = fields
    return files


# ----------------------------------------------------------------------------------------------------------------
# The synthetic fields: functions of the position (radians), the height index and the month

PI = math.pi


def smoothstep(x):
    x = min(max(x, 0.0), 1.0)
    return x * x * (3.0 - 2.0 * x)


# Smooth round "continents": (latitude, longitude, radius) in degrees of arc.  They are placed well inside the
# Earth's land, because the start dump the case reads holds land state (tile temperatures, soil, snow) only where
# the real coast puts land, and sea-ice state only off the real land: a stand-in coast outside those would read
# the dump's missing-data values.  They are our own shapes (circles, no coastline), not the Earth's.
CONTINENTS = [(47.0, -100.0, 17.0), (-12.0, -60.0, 15.0), (6.0, 22.0, 16.0), (52.0, 45.0, 15.0),
              (52.0, 100.0, 21.0), (-25.0, 133.0, 10.0)]
SOUTH_CAP = -77.0  # the polar continent (bare soil: the land-ice tile is not used) poleward of this latitude


def arc_degrees(lon1, lat1, lon2, lat2):
    c = math.sin(lat1) * math.sin(lat2) + math.cos(lat1) * math.cos(lat2) * math.cos(lon1 - lon2)
    return math.degrees(math.acos(min(1.0, max(-1.0, c))))


def land_fraction(lon, lat):
    f = 0.0
    for (la, lo, r) in CONTINENTS:
        d = arc_degrees(lon, lat, math.radians(lo), math.radians(la))
        f = max(f, smoothstep((r + 3.0 - d) / 6.0))
    if lat < math.radians(SOUTH_CAP):
        f = 1.0
    return f


def ice_allowed(lon, lat):
    """Where the stand-in puts sea ice: the polar oceans, off the real continents' coasts (see above)."""
    lat_d, lon_d = math.degrees(lat), math.degrees(lon)
    if lat_d <= -58.0 and lat_d >= -67.0:
        return True
    if lat_d >= 78.0:
        return True
    return lat_d >= 72.0 and (lon_d >= 140.0 or lon_d <= -150.0)


def mountains(lon, lat):
    """Height (m) of smooth mountains on land."""
    m = (max(0.0, math.sin(2.0 * lon + 1.1) * math.cos(2.0 * lat)) ** 2 * 1400.0
         + max(0.0, math.cos(3.0 * lon - 0.5) * math.sin(lat + 0.3)) ** 2 * 700.0)
    return m * smoothstep(land_fraction(lon, lat) * 2.0)


def season(month, hemisphere):
    """+1 in the hemisphere's summer, -1 in its winter."""
    return hemisphere * math.cos(2.0 * PI * (month - 6.5) / 12.0)


class Fields:
    def __init__(self, lons_deg, lats_deg):
        self.lon = [math.radians(x) for x in lons_deg]
        self.lat = [math.radians(x) for x in lats_deg]
        self.n = len(self.lon)
        R = 6371229.0
        self.land = [land_fraction(a, b) for a, b in zip(self.lon, self.lat)]
        self.orog = [mountains(a, b) for a, b in zip(self.lon, self.lat)]
        d = 1.0e-4
        self.grad_x, self.grad_y = [], []
        for a, b in zip(self.lon, self.lat):
            self.grad_x.append((mountains(a + d, b) - mountains(a - d, b)) / (2.0 * d * R * math.cos(b)))
            self.grad_y.append((mountains(a, b + d) - mountains(a, b - d)) / (2.0 * d * R))
        self.sd_orog = [0.0 if lf == 0.0 else 15.0 + 0.2 * h for lf, h in zip(self.land, self.orog)]

    def each(self, f):
        return [f(i, self.lon[i], self.lat[i], self.land[i]) for i in range(self.n)]

    # --- time independent ---------------------------------------------------------------------------------------
    def tile_fractions(self):
        """9 land tiles (5 plant types, urban, lake, bare soil, ice): per tile, a list over the cells."""
        out = [[0.0] * self.n for _ in range(9)]
        for i in range(self.n):
            lon, lat, lf = self.lon[i], self.lat[i], self.land[i]
            if lf == 0.0:
                continue
            al = abs(lat)
            wet = 0.5 + 0.5 * math.cos(2.5 * lat + 0.8 * math.sin(2.0 * lon))
            w = [0.05 + 0.9 * smoothstep(1.0 - al / math.radians(30.0)) * wet,              # broadleaf tree
                 0.02 + 0.8 * smoothstep((al - math.radians(40.0)) / math.radians(20.0)) * wet,  # needleleaf tree
                 0.15 + 0.3 * wet * (1.0 - smoothstep(1.0 - al / math.radians(30.0))),      # C3 grass
                 0.02 + 0.3 * smoothstep(1.0 - al / math.radians(25.0)) * (1.0 - wet),      # C4 grass
                 0.05 + 0.4 * (1.0 - wet) * smoothstep(al / math.radians(25.0)),            # shrub
                 0.0,                                                                       # urban
                 0.01 + 0.03 * wet,                                                         # lake
                 0.03 + 0.6 * (1.0 - wet) * smoothstep(al / math.radians(20.0)),            # bare soil
                 0.0]                                                                       # land ice
            if lat < -math.radians(72.0):
                w = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0]
            s = sum(w)
            for k in range(9):
                out[k][i] = w[k] / s
        return out

    def soil(self, which):
        def f(i, lon, lat, lf):
            if lf == 0.0:
                return 0.0
            wet = 0.5 + 0.5 * math.cos(2.5 * lat + 0.8 * math.sin(2.0 * lon))
            clay = 0.5 + 0.5 * math.sin(lon + 2.0 * lat)
            return {
                "albedo": 0.08 + 0.25 * (1.0 - wet) * (0.6 + 0.4 * math.cos(lon)),
                "thermal_cond": 0.25 + 1.6 * (1.0 - clay) * 0.5 + 0.4 * (1.0 - wet),
                "wilt": 0.08 + 0.12 * clay,
                "crit": 0.22 + 0.10 * clay,
                "sat": 0.38 + 0.08 * clay + 0.01 * wet,
                "cond_sat": 0.001 + 0.012 * (1.0 - clay),
                "thermal_cap": 1.2e6 + 1.1e6 * wet,
                "suction": 0.08 + 0.4 * clay,
                "clapp_horn": 3.5 + 7.0 * clay,
                "topidx": 6.5 + 2.5 * wet + 0.5 * math.sin(3.0 * lon),
                "topidx_sd": 1.0 + 1.2 * wet,
                "roughness": 1.0e-3 + 3.0e-3 * (0.5 + 0.5 * math.sin(2.0 * lon) * math.cos(lat)),
                "clay": 0.1 + 0.4 * clay,
                "sand": 0.55 - 0.35 * clay + 0.1 * (1.0 - wet),
            }[which]
        return self.each(f)

    def dust_mrel(self):
        """6 dust divisions: the mass fractions, summing to one."""
        out = [[0.0] * self.n for _ in range(6)]
        for i in range(self.n):
            lon, lat, lf = self.lon[i], self.lat[i], self.land[i]
            c = 0.5 + 0.5 * math.sin(lon + 2.0 * lat)
            w = [0.02 + 0.03 * c, 0.05 + 0.1 * c, 0.15 + 0.1 * c, 0.3 - 0.1 * c, 0.3 - 0.05 * c, 0.18 - 0.08 * c]
            s = sum(w)
            for k in range(6):
                out[k][i] = w[k] / s if lf > 0.0 else 0.0
        return out

    def orog_field(self, which):
        if which == "surface_altitude":
            return list(self.orog)
        if which == "sd_orog":
            return list(self.sd_orog)
        if which == "grad_x_orog":
            return list(self.grad_x)
        if which == "grad_y_orog":
            return list(self.grad_y)
        if which == "grad_xx_orog":
            return [g * g for g in self.grad_x]
        if which == "grad_xy_orog":
            return [a * b for a, b in zip(self.grad_x, self.grad_y)]
        if which == "grad_yy_orog":
            return [g * g for g in self.grad_y]
        if which == "peak_to_trough_orog":
            return [2.0 * s for s in self.sd_orog]
        if which == "silhouette_area_orog":
            return [s / 4000.0 for s in self.sd_orog]
        raise KeyError(which)

    # --- monthly ------------------------------------------------------------------------------------------------
    def sst(self, month):
        def f(i, lon, lat, lf):
            t = 271.5 + 29.0 * math.cos(lat) ** 2 - 2.0 * math.cos(2.0 * lon - lat) * math.cos(lat)
            return t + 2.5 * season(month, math.sin(lat)) * math.cos(lat) ** 2
        return self.each(f)

    def sea_ice_fraction(self, month):
        def f(i, lon, lat, lf):
            if lf > 0.0 or not ice_allowed(lon, lat):
                return 0.0
            ice_edge = math.radians(70.0) - math.radians(6.0) * season(month, 1.0) * (1.0 if lat > 0.0 else -1.0)
            x = (abs(lat) - ice_edge) / math.radians(5.0) + 0.1 * math.sin(3.0 * lon)
            v = smoothstep(x + 0.2) * 0.9
            return v if v > 0.005 else 0.0
        return self.each(f)

    def sea_ice_thickness(self, month):
        fr = self.sea_ice_fraction(month)
        return [0.0 if x == 0.0 else 0.6 + 2.2 * x for x in fr]

    def chlorophyll(self, month):
        def f(i, lon, lat, lf):
            return 1.0e-7 + 5.0e-7 * (0.5 + 0.5 * math.cos(3.0 * lat + lon)) * (1.0 + 0.5 * season(month, math.sin(lat)))
        return self.each(f)

    def canopy_height(self, tile, month):
        base = [20.0, 15.0, 0.5, 0.7, 1.5][tile]
        return self.each(lambda i, lon, lat, lf: 0.0 if lf == 0.0 else base * (0.9 + 0.1 * season(month, math.sin(lat))
                                                                              + 0.05 * math.sin(lon + tile)))

    def lai(self, tile, month):
        base = [5.0, 4.0, 2.2, 2.0, 1.4][tile]
        amp = [0.3, 0.1, 0.5, 0.5, 0.3][tile]
        return self.each(lambda i, lon, lat, lf: 0.0 if lf == 0.0 else
                         max(0.1, base * (1.0 + amp * season(month, math.copysign(1.0, lat)) + 0.1 * math.sin(lon - tile))))


# 3D (levels 1..71): height (m) of full level k from the surface up to the 80 km model top
def level_height(k):
    return 80000.0 * (k / 70.0) ** 2


def ozone_profile(k, month, lat):
    z = level_height(k)
    peak = 28000.0 + 4000.0 * math.cos(lat) * 0 + 6000.0 * (1.0 - math.cos(lat) ** 2)
    return 3.0e-8 + 9.0e-6 * math.exp(-((z - peak) / 9000.0) ** 2) * (1.0 + 0.1 * math.sin(lat) * season(month, 1.0))


# GLOMAP-mode climatology: (variable id, particle diameter (m) of the mode, mass mixing ratio at the surface (kg/kg),
# the vertical scale height (m) of the layer, density (kg/m3)); number (per molecule of air) from the mean mass
AIR_MOLECULE_MASS = 28.97e-3 / 6.02214076e23  # kg per molecule of air
AEROSOL_MODES = {
    # mode: (diameter, density)
    "ait_sol": (4.0e-8, 1769.0),
    "acc_sol": (1.5e-7, 1769.0),
    "cor_sol": (1.0e-6, 1800.0),
    "ait_ins": (4.0e-8, 1500.0),
}
AEROSOL_COMPONENTS = {  # component: (surface mmr, fraction in the stratosphere's layer)
    "su": 2.0e-10, "bc": 2.0e-11, "om": 1.0e-10, "ss": 4.0e-10,
}


def aerosol_mmr(comp, mode, k, month, lon, lat):
    z = level_height(k)
    base = AEROSOL_COMPONENTS[comp]
    if mode == "cor_sol":
        base *= 5.0 if comp == "ss" else 0.5
    if mode == "ait_sol" and comp == "ss":
        return None
    if comp == "su":
        h = 8000.0 if z < 16000.0 else 3000.0
        h_scale = math.exp(-z / h) + 0.15 * math.exp(-((z - 20000.0) / 4000.0) ** 2)
    else:
        h_scale = math.exp(-z / 3000.0)
    pattern = 1.0 + 0.4 * math.sin(lon + month * 0.3) * math.cos(lat) + 0.2 * math.cos(2.0 * lat)
    return base * h_scale * pattern * (1.0 + 0.1 * season(month, math.sin(lat)))


# ----------------------------------------------------------------------------------------------------------------
# Writing the files

MONTH_HOURS = [int((sum(DAYS_IN_MONTH[:m]) + DAYS_IN_MONTH[m] / 2.0) * 24) for m in range(12)]  # mid-month, in hours
MONTH_DAYS = [sum(DAYS_IN_MONTH[:m]) + DAYS_IN_MONTH[m] // 2 for m in range(12)]


def dims_of(field):
    """The netCDF dimensions of the field's variable, slowest first (the reverse of the XIOS grid order)."""
    grid, axis = field.get("grid_ref"), field.get("axis_ref")
    if grid == "pft_monthly_grid":
        return ("plant_func_types", "time", "nMesh2d_face")
    if grid == "variable_3D_monthly_grid":
        return ("time", "full_levels", "nMesh2d_face")
    if grid == "full_level_face_grid":
        return ("full_levels", "nMesh2d_face")
    if axis == "monthly_climatology":
        return ("time", "nMesh2d_face")
    if axis:
        return (axis, "nMesh2d_face")
    return ("nMesh2d_face",)


def base_file(mesh_lons, mesh_lats, time_units=None):
    nc = NcFile()
    n = len(mesh_lons)
    nc.dim("nMesh2d_face", n)
    nc.atts = [("Conventions", "UGRID-1.0"), ("title", "Stand-in ancillary: synthetic data, not from any real source")]
    nc.var("Mesh2d", [], "i", [0], [("cf_role", "mesh_topology"), ("long_name", "Topology data of 2D unstructured mesh"),
                                    ("topology_dimension", 2), ("face_coordinates", "Mesh2d_face_x Mesh2d_face_y")])
    nc.var("Mesh2d_face_x", ["nMesh2d_face"], "d", mesh_lons,
           [("standard_name", "longitude"), ("long_name", "Characteristic longitude of mesh faces."),
            ("units", "degrees_east")])
    nc.var("Mesh2d_face_y", ["nMesh2d_face"], "d", mesh_lats,
           [("standard_name", "latitude"), ("long_name", "Characteristic latitude of mesh faces."),
            ("units", "degrees_north")])
    return nc


def main():
    case = sys.argv[1]
    mesh = sys.argv[2] if len(sys.argv) > 2 else os.path.join(case, "mesh_C12.nc")
    lons, lats = read_face_centres(mesh)
    F = Fields(lons, lats)
    defs = read_file_defs()
    root = os.path.join(case, "ancil")

    def kind_for(fid):
        return "f" if fid in ("ozone_ancil", "aerosols_ancil") else "d"

    written = {}
    total = 0
    for fid, rel in PATHS.items():
        if rel in written:
            continue
        # (the orography file serves both orography_mean_ancil and orography_subgrid_ancil)
        fields = list(defs[fid])
        if fid == "orography_subgrid_ancil":
            fields += defs["orography_mean_ancil"]
        nc = base_file(lons, lats)
        kind = kind_for(fid)
        timed = any(f.get("axis_ref") == "monthly_climatology" or "monthly" in f.get("grid_ref", "") for f in fields)
        if timed:
            nc.dim("time", 12)
        # axis dimensions
        for f in fields:
            for d in dims_of(f):
                if d != "nMesh2d_face":
                    nc.dim(d, AXIS_LEN[d])
        for f in fields:
            fid_ = f["id"]
            name = f["name"]
            dims = dims_of(f)
            attrs = [("long_name", f.get("long_name", name)), ("units", f.get("unit", "1")), ("mesh", "Mesh2d"),
                     ("location", "face")]
            if fid_.endswith("_time"):
                # the time axis: values in the file's units (read_time_data), mid-month of a year
                days = fid == "aerosols_ancil"
                vals = [float(x) for x in (MONTH_DAYS if days else MONTH_HOURS)]
                if days:
                    vals = [float(d) for d in MONTH_DAYS]
                nc.var("time", ["time"], "d", vals, [("standard_name", "time"), ("long_name", "time"),
                                                     ("units", REF_DATE_DAYS if days else REF_DATE_HOURS),
                                                     ("calendar", "gregorian")])
                continue
            data = field_data(F, fid, fid_, dims, kind)
            nc.var(name, dims, kind, data, attrs)
        path = os.path.join(root, rel + ".nc")
        os.makedirs(os.path.dirname(path), exist_ok=True)
        nc.write(path)
        written[rel] = path
        total += os.path.getsize(path)
    print("stand-in ancillaries: %d files, %.1f MB in %s" % (len(written), total / 1e6, root))


def field_data(F, fileid, fid, dims, kind):
    """The values of the XIOS field `fid` (the LFRic field name with _data for the time-varying ones)."""
    n = F.n
    base = fid[:-5] if fid.endswith("_data") else fid
    out = array.array(kind)

    def extend(vals):
        out.extend(vals)

    if fileid in ("orography_subgrid_ancil", "orography_mean_ancil"):
        extend(F.orog_field(base))
    elif fileid == "land_area_ancil":
        extend(F.land)
    elif fileid == "hydtop_ancil":
        extend(F.soil("topidx" if base == "mean_topog_index" else "topidx_sd"))
    elif fileid == "surface_frac_ancil":
        for t in F.tile_fractions():
            extend(t)
    elif fileid == "soil_ancil":
        key = {"soil_albedo": "albedo", "soil_thermal_cond": "thermal_cond", "soil_moist_wilt": "wilt",
               "soil_moist_crit": "crit", "soil_moist_sat": "sat", "soil_cond_sat": "cond_sat",
               "soil_thermal_cap": "thermal_cap", "soil_suction_sat": "suction", "clapp_horn_b": "clapp_horn"}[base]
        extend(F.soil(key))
    elif fileid == "soil_rough_ancil":
        extend(F.soil("roughness"))
    elif fileid == "soil_dust_ancil":
        if base == "soil_clay":
            extend(F.soil("clay"))
        elif base == "soil_sand":
            extend(F.soil("sand"))
        else:
            for d in F.dust_mrel():
                extend(d)
    elif fileid == "plant_func_ancil":
        for tile in range(5):
            for m in range(12):
                extend(F.canopy_height(tile, m) if base == "canopy_height" else F.lai(tile, m))
    elif fileid == "sea_ancil":
        for m in range(12):
            extend(F.chlorophyll(m))
    elif fileid == "sst_ancil":
        for m in range(12):
            extend(F.sst(m))
    elif fileid == "sea_ice_ancil":
        for m in range(12):
            extend(F.sea_ice_thickness(m) if base == "sea_ice_thickness" else F.sea_ice_fraction(m))
    elif fileid == "ozone_ancil":
        for m in range(12):
            for k in range(NLEV):
                extend([ozone_profile(k, m, la) for la in F.lat])
    elif fileid == "aerosols_ancil":
        # variable ids are <mode>_<comp> (mass) or n_<mode> (number)
        if base.startswith("n_"):
            mode = base[2:]
            diam, dens = AEROSOL_MODES[mode]
            pmass = dens * PI / 6.0 * diam ** 3
            comps = [c for c in ("su", "bc", "om", "ss") if aerosol_mmr(c, mode, 0, 0, 0.0, 0.0) is not None
                     and (mode, c) in MODE_COMPONENTS]
            for m in range(12):
                for k in range(NLEV):
                    vals = []
                    for lo, la in zip(F.lon, F.lat):
                        mass = sum(aerosol_mmr(c, mode, k, m, lo, la) for c in comps)
                        vals.append(mass * AIR_MOLECULE_MASS / pmass)
                    extend(vals)
        else:
            mode, comp = base.rsplit("_", 1)
            for m in range(12):
                for k in range(NLEV):
                    extend([aerosol_mmr(comp, mode, k, m, lo, la) for lo, la in zip(F.lon, F.lat)])
    else:
        raise KeyError(fileid)
    return out


# which components each mode holds (the ancillary's variables)
MODE_COMPONENTS = {("ait_sol", "su"), ("ait_sol", "bc"), ("ait_sol", "om"),
                   ("acc_sol", "su"), ("acc_sol", "bc"), ("acc_sol", "om"), ("acc_sol", "ss"),
                   ("cor_sol", "su"), ("cor_sol", "bc"), ("cor_sol", "om"), ("cor_sol", "ss"),
                   ("ait_ins", "bc"), ("ait_ins", "om")}

if __name__ == "__main__":
    main()
