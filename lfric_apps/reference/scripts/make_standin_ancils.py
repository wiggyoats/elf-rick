#!/usr/bin/env python3
"""Writes stand-in ancillary files for the suite's nwp_gal10-C12 task (ancil_option 'fixed' or 'updating') on the C12
mesh.  The files are synthetic, smooth in longitude, latitude, height and month, and are ours: they have the file
layout, variable names, dimensions and time axes that the Fortran reads (lfric_atm's init_ancils_mod, gungho_setup_io_mod
and the rose-stem file_def_ancil_*.xml), and nothing of the Met Office's data.

    make_standin_ancils.py CASE_DIR [MESH.nc] [--ukca-emissions]
                                                   writes CASE_DIR/ancil/<the paths of rose-app.conf>.nc

With --chem-start it writes CASE_DIR/ancil/chem_start/chem_start.nc, a stand-in for the chemistry part of the suite's
chemistry start dump (the StratTrop tracers of the `read_lfric_fd_dump` field group of iodef_gal_clim_chem.xml; the real
dump is not available and the NWP dump the cases read has none of them).

With --glomap-emissions it writes the thirteen GLOMAP-mode emission files that the suite's `climate` opt reads with
glomap_mode 'ukca' and ancil_option 'updating' (BC, OC and SO2 time series 2020-2022, DMS, monoterpene, ocean DMS and
natural SO2); the time-series files hold 36 monthly records so that a run in 2021 falls inside them.

With --gc3-emissions it writes the three files that the GC3 emission set adds (emiss_so2_high, and the 3D emiss_bc_biomass and
emiss_om_biomass, monthly climatologies; the GC5 set has the _high/_low time series in their place).

With --horizon the orography file also holds the horizon angles and directions of the regional files (radiation topography
'horizon': horizon_angle and horizon_aspect, 16 directions).

With --regional the files are the regional tasks' (file_def_ancil_ral.xml in place of file_def_ancil_gal.xml, with the horizon fields) and the
patterns are those of a window of the globe (REGION) stretched over the mesh, so that a small limited area has land, sea and coasts. The
paths are the same.

With --albedo, --oxidants, --easy-aerosol, --cdnc and --murk it writes the stand-ins of the other 'updating' paths
(l_albedo_obs: albedo_vis/albedo_nir; the offline oxidants h2o2_limit, ho2, no3, o3, oh; easyaerosol_sw/lw: six band-resolved
climatologies; easyaerosol_cdnc; murk_prognostic: the murk emission).

With --coarse=MESH_NAME (e.g. --coarse=multigrid_l2) it writes only the ozone and aerosol files, on the faces of that mesh of the mesh file,
under CASE_DIR/ancil/coarse (files:coarse_ancil_directory of coarse_ozone_ancil and coarse_aerosol_ancil, the suite's coarse_aero opt).

With --ukca-emissions it also writes the twelve StratTrop emission files that the suite's `chemistry` opt reads
(emiss_c2h6_ancil ... emiss_no_aircrft_ancil, at the opt's paths, which end in .nc.ugrid; XIOS adds .nc).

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
# StratTrop emission files (rose-stem opt chemistry): XIOS file id -> path under ancil_directory
EMISSION_PATHS = {
    "emiss_c2h6_ancil": "ukca_emiss_fixed/cmip5/2000/v2/ukca_emiss_C2H6.nc.ugrid",
    "emiss_c3h8_ancil": "ukca_emiss_fixed/cmip5/2000/v2/ukca_emiss_C3H8.nc.ugrid",
    "emiss_c5h8_ancil": "ukca_emiss_fixed/biogenic/MEGAN-MACC_biogenic_C5H8_clim_2001-2010.nc.ugrid",
    "emiss_ch4_ancil": "ukca_emiss_fixed/cmip5/2000/v2/ukca_emiss_CH4.nc.ugrid",
    "emiss_co_ancil": "ukca_emiss_fixed/cmip5/2000/v2/ukca_emiss_CO.nc.ugrid",
    "emiss_hcho_ancil": "ukca_emiss_fixed/cmip5/2000/v2/ukca_emiss_HCHO.nc.ugrid",
    "emiss_me2co_ancil": "ukca_emiss_fixed/cmip5/2000/v2/ukca_emiss_Me2CO.nc.ugrid",
    "emiss_mecho_ancil": "ukca_emiss_fixed/cmip5/2000/v2/ukca_emiss_MeCHO.nc.ugrid",
    "emiss_meoh_ancil": "ukca_emiss_fixed/biogenic/MEGAN-MACC_biogenic_MeOH_clim_2001-2010.nc.ugrid",
    "emiss_nh3_ancil": "ukca_emiss_fixed/cmip5/2000/v2/ukca_emiss_NH3.nc.ugrid",
    "emiss_no_ancil": "ukca_emiss_fixed/cmip5/2000/v2/ukca_emiss_NO.nc.ugrid",
    "emiss_no_aircrft_ancil": "ukca_emiss_fixed/cmip5/2000/v2/ukca_emiss_NO_aircrft.nc.ugrid",
}
# surface emission (kg m-2 s-1): (peak, where: 'land', 'sea' or 'all')
EMISSION_SCALE = {
    "emiss_c2h6_ancil": (3.0e-12, "land"), "emiss_c3h8_ancil": (2.0e-12, "land"),
    "emiss_c5h8_ancil": (4.0e-11, "land"), "emiss_ch4_ancil": (2.0e-10, "all"),
    "emiss_co_ancil": (8.0e-11, "land"), "emiss_hcho_ancil": (5.0e-13, "land"),
    "emiss_me2co_ancil": (1.0e-12, "land"), "emiss_mecho_ancil": (1.0e-12, "land"),
    "emiss_meoh_ancil": (1.5e-11, "land"), "emiss_nh3_ancil": (6.0e-12, "land"),
    "emiss_no_ancil": (2.0e-12, "land"), "emiss_no_aircrft_ancil": (1.0e-15, "all"),
}
# GLOMAP-mode (glomap_mode 'ukca', emissions GC5) emission files of the climate opt: XIOS file id -> (path, peak, kind);
# kind 'series' = a monthly time series (axis emiss_axis, 36 records), 'clim' = 12 monthly climatology records, 'nat3d' = one
# 3D record (natural SO2)
GLOMAP_EMISSION_PATHS = {
    "emiss_bc_biofuel_ancil": ("ukca_emiss/cmip6/timeseries_1849-2015/BC_biofuel_anthropogenic_1849_2015_time_series", 2.0e-12, "series"),
    "emiss_bc_fossil_ancil": ("ukca_emiss/cmip6/timeseries_1849-2015/BC_fossil_anthropogenic_1849_2015_time_series", 3.0e-12, "series"),
    "emiss_bc_biomass_hi_ancil": ("ukca_emiss/cmip6/timeseries_1849-2015/BC_biomass_high_1849_2015_time_series", 1.0e-13, "series"),
    "emiss_bc_biomass_lo_ancil": ("ukca_emiss/cmip6/timeseries_1849-2015/BC_biomass_low_1849_2015_time_series", 1.0e-12, "series"),
    "emiss_om_biofuel_ancil": ("ukca_emiss/cmip6/timeseries_1849-2015/OC_biofuel_anthropogenic_1849_2015_time_series", 6.0e-12, "series"),
    "emiss_om_fossil_ancil": ("ukca_emiss/cmip6/timeseries_1849-2015/OC_fossil_anthropogenic_1849_2015_time_series", 4.0e-12, "series"),
    "emiss_om_biomass_hi_ancil": ("ukca_emiss/cmip6/timeseries_1849-2015/OC_biomass_high_1849_2015_time_series", 5.0e-13, "series"),
    "emiss_om_biomass_lo_ancil": ("ukca_emiss/cmip6/timeseries_1849-2015/OC_biomass_low_1849_2015_time_series", 5.0e-12, "series"),
    "emiss_so2_low_ancil": ("ukca_emiss/cmip6/timeseries_1849-2015/SO2_all_low_anthropogenic_1849_2015_time_series", 2.0e-11, "series"),
    "emiss_dms_land_ancil": ("ukca_emiss/biogenic/DMS_land_spiro1992", 3.0e-13, "clim"),
    "dms_conc_ocean_ancil": ("classic_aerosol/lana/qrclim.sulpdms", 6.0, "clim"),
    "emiss_monoterp_ancil": ("ukca_emiss/biogenic/ukca_emiss_Monoterp", 2.0e-12, "clim"),
    "emiss_so2_nat_ancil": ("ukca_emiss/aerocom/ukca_emiss_SO2_nat", 1.0e-13, "nat3d"),
}
# GC3 emissions (aerosol emissions 'GC3', flag --gc3-emissions): the high-level SO2 (2D, monthly climatology) and the 3D biomass-burning
# BC and OC (monthly climatology), which GC5 replaces by the _high/_low time series; the other GC5 files are as above
GC3_EMISSION_PATHS = {
    "emiss_so2_high_ancil": ("ukca_emiss/cmip6/clim/SO2_high_clim", 3.0e-12, "clim"),
    "emiss_bc_biomass_ancil": ("ukca_emiss/cmip6/clim/BC_biomass_clim_3d", 1.0e-13, "clim3d"),
    "emiss_om_biomass_ancil": ("ukca_emiss/cmip6/clim/OC_biomass_clim_3d", 5.0e-13, "clim3d"),
}
ALL_EMISSION_PATHS = {**GLOMAP_EMISSION_PATHS, **GC3_EMISSION_PATHS}
SERIES_RECORDS = 36   # monthly, 2020-01 to 2022-12
SERIES_DAYS = []       # mid-month day numbers since 2000-01-01
_d = 0
for _y in range(2000, 2023):
    for _m in range(12):
        _dim = [31, 29 if (_y % 4 == 0) else 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31][_m]
        if _y >= 2020:
            SERIES_DAYS.append(float(_d + _dim // 2))
        _d += _dim

# StratTrop tracers (mass fraction, kg/kg) for the stand-in chemistry start: name -> (surface value, stratospheric
# value); a smooth vertical blend about 12 km, a horizontal pattern of a few per cent.  The values are rough orders of
# magnitude, ours, chosen only to give the chemistry non-trivial and well-behaved input.
CHEM_TRACERS = {
    "o3": (5.0e-8, 6.0e-6), "ch4": (1.0e-6, 3.0e-7), "co": (1.0e-7, 1.0e-8), "n2o": (4.9e-7, 1.0e-8),
    "hcho": (2.0e-10, 1.0e-11), "h2o2": (3.0e-10, 1.0e-11), "no2": (3.0e-11, 2.0e-9), "hono2": (1.0e-10, 2.0e-9),
    "no": (1.0e-11, 5.0e-10), "n2o5": (1.0e-13, 1.0e-10), "ho2no2": (1.0e-12, 1.0e-10), "lumped_n": (5.0e-11, 2.5e-9),
    "oh": (1.0e-14, 5.0e-14), "ho2": (1.0e-13, 5.0e-13), "cfcl3": (1.8e-9, 1.0e-10), "cf2cl2": (3.0e-9, 5.0e-10),
    "hcl": (1.0e-12, 8.0e-10), "clono2": (1.0e-13, 6.0e-10), "mebr": (5.0e-12, 1.0e-13), "c2h6": (3.0e-10, 2.0e-11),
    "c3h8": (1.0e-10, 1.0e-12), "me2co": (5.0e-10, 1.0e-11), "mecho": (1.0e-10, 1.0e-12), "pan": (1.0e-10, 1.0e-12),
    "meoh": (4.0e-10, 1.0e-11), "h2": (3.0e-8, 3.0e-8), "nh3": (1.0e-10, 1.0e-13), "c5h8": (1.0e-10, 1.0e-14),
    "csul": (1.5e-9, 1.0e-10), "cs2": (1.0e-11, 1.0e-13), "h2s": (1.0e-11, 1.0e-13), "msa": (1.0e-12, 1.0e-13),
    "passive_o3": (5.0e-8, 6.0e-6), "age_of_air": (0.0, 1.0e7),
}
# the other updating paths (flags --albedo --oxidants --easy-aerosol --cdnc --murk): XIOS file id -> path under ancil_directory
# (the easy aerosol files sit under ea_ancil_directory in the Fortran; the stand-ins keep them under ancil_directory)
EXTRA_PATHS = {
    "albedo": {"albedo_vis_ancil": "albedo/standin/qrclim.albedo_vis", "albedo_nir_ancil": "albedo/standin/qrclim.albedo_nir"},
    "oxidants": {"h2o2_limit_ancil": "oxidants/standin/ukca_oxid_clim_H2O2", "ho2_ancil": "oxidants/standin/ukca_oxid_clim_HO2",
                 "no3_ancil": "oxidants/standin/ukca_oxid_clim_NO3", "o3_ancil": "oxidants/standin/ukca_oxid_clim_O3",
                 "oh_ancil": "oxidants/standin/ukca_oxid_clim_OH"},
    "easy-aerosol": {"easy_asymmetry_sw_ancil": "easy/standin/volc_aer_asymmetry_sw", "easy_absorption_sw_ancil": "easy/standin/volc_aer_absorption_sw",
                     "easy_extinction_sw_ancil": "easy/standin/volc_aer_extinction_sw", "easy_asymmetry_lw_ancil": "easy/standin/volc_aer_asymmetry_lw",
                     "easy_absorption_lw_ancil": "easy/standin/volc_aer_absorption_lw", "easy_extinction_lw_ancil": "easy/standin/volc_aer_extinction_lw"},
    "cdnc": {"cloud_drop_no_conc_ancil": "easy/standin/n96e_PI_clim_easy_cdnc"},
    "murk": {"emiss_murk_ancil": "aerosol_clims/murk/qrclim.murk_L70_O70.ugrid"},
}
# the time axis of these files is in days (the others' in hours)
DAYS_TIME_FILES = {"albedo_vis_ancil", "albedo_nir_ancil"}
# which file_def_ancil_*.xml defines each file
DEF_FILES = ["file_def_ancil_main.xml", "file_def_ancil_gal.xml", "file_def_ancil_hadisst.xml"]

SW_BANDS, LW_BANDS = 6, 9     # the GA9 spectral files
N_HORIZ_ANG = 16   # the suite's n_horiz_ang (with n_horiz_layer 1)
AXIS_LEN = {"horizon_angles": N_HORIZ_ANG, "horizon_aspects": N_HORIZ_ANG, "land_tiles": 9, "plant_func_types": 5, "dust_divisions": 6, "full_levels": 71, "time": 12,
            "sea_ice_categories": 1, "sw_bands": SW_BANDS, "lw_bands": LW_BANDS}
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

def read_face_centres(mesh, mesh_name="dynamics"):
    names = (mesh_name + "_face_x", mesh_name + "_face_y")
    out = subprocess.run(["ncdump", "-v", ",".join(names), mesh], check=True, capture_output=True,
                         text=True).stdout
    res = {}
    for name in names:
        m = re.search(name + r" =\s*([^;]*);", out[out.index("data:"):])
        res[name] = [float(x) for x in m.group(1).replace("\n", " ").split(",")]
    return res[names[0]], res[names[1]]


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


# the window of the globe (degrees) whose patterns a regional mesh gets: one round continent in the middle, sea around it, no sea ice
REGION = {"lon": (-10.0, 54.0), "lat": (-26.0, 38.0)}


def regional_position(lons, lats):
    """The longitudes and latitudes of a limited area stretched linearly over REGION."""
    def stretch(v, window):
        lo, hi = min(v), max(v)
        return [window[0] + (window[1] - window[0]) * (x - lo) / (hi - lo) for x in v]
    return stretch(lons, REGION["lon"]), stretch(lats, REGION["lat"])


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
        if which in ("horizon_angle", "horizon_aspect"):
            # topography 'horizon' (--horizon): N_HORIZ_ANG directions, clockwise from north, in the file's order (the direction axis
            # slowest). The horizon zenith angle is pi/2 less the elevation of the terrain in that direction: none over the sea, a
            # few degrees over land, more where the standard deviation of the orography is larger and toward one side of each continent
            out = []
            for k in range(N_HORIZ_ANG):
                a = 2.0 * PI * k / N_HORIZ_ANG
                for lo, sd in zip(self.lon, self.sd_orog):
                    if which == "horizon_aspect":
                        out.append(a)
                    else:
                        elev = 0.0 if sd == 0.0 else min(0.6, 0.0035 * sd * (1.0 + 0.6 * math.sin(a + 3.0 * lo)))
                        out.append(PI / 2.0 - elev)
            return out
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

    # --- the other updating paths ------------------------------------------------------------------------------
    def albedo(self, month, visible):
        """Observed snow-free surface albedo (the file's name: surface_diffuse_albedo ... assuming_no_snow), visible or near infrared."""
        def f(i, lon, lat, lf):
            wet = 0.5 + 0.5 * math.cos(2.5 * lat + 0.8 * math.sin(2.0 * lon))
            if lf == 0.0:
                return 0.04 if visible else 0.03
            if visible:
                return 0.06 + 0.12 * (1.0 - wet) * (0.7 + 0.3 * math.cos(lon)) + 0.015 * season(month, math.sin(lat))
            return 0.20 + 0.22 * (1.0 - wet) * (0.7 + 0.3 * math.cos(lon)) + 0.03 * season(month, math.sin(lat))
        return self.each(f)

    def easy_aerosol(self, kind, which, band, month, k):
        """EasyAerosol stratospheric (volcanic-like) aerosol: absorption or extinction (m-1) and asymmetry, per band, month and level."""
        z = level_height(k)
        g = math.exp(-((z - 21000.0) / 4500.0) ** 2)
        tr = math.exp(-z / 2500.0)
        bf = 0.6 + 0.12 * band
        out = []
        for lo, la in zip(self.lon, self.lat):
            pat = 1.0 + 0.4 * math.sin(lo + 0.3 * month) * math.cos(la) + 0.2 * math.cos(2.0 * la)
            ext = (3.0e-7 * g * pat * (1.0 + 0.2 * season(month, math.sin(la))) + 4.0e-9 * tr * (0.5 + 0.5 * math.cos(la))) * bf
            if kind == "lw":
                ext *= 0.2
            if which == "extinction":
                out.append(ext)
            elif which == "absorption":
                out.append(ext * (0.02 + 0.015 * band + 0.01 * math.cos(la)))
            else:
                out.append(0.62 + 0.025 * band + 0.06 * g - 0.03 * (1.0 if kind == "lw" else 0.0) * band)
        return out

    def oxidant(self, name, month, k):
        """Offline oxidant mass mixing ratios (H2O2 as the limit): smooth, positive, our own."""
        z = level_height(k)
        out = []
        for lo, la in zip(self.lon, self.lat):
            sea = season(month, math.sin(la))
            pat = 1.0 + 0.3 * math.sin(lo + 0.5 * month) * math.cos(la) + 0.2 * sea
            if name == "H2O2":
                v = 4.0e-10 * math.exp(-z / 6000.0) * pat + 1.0e-12
            elif name == "HO2":
                v = 6.0e-13 * math.exp(-((z - 4000.0) / 9000.0) ** 2) * pat + 1.0e-15
            elif name == "NO3":
                v = 2.0e-13 * math.exp(-z / 4000.0) * (1.2 + math.sin(2.0 * lo)) * pat + 1.0e-16
            elif name == "O3":
                v = ozone_profile(k, month, la) * (1.0 + 0.1 * math.sin(lo)) * 0.9
            else:  # OH
                v = 8.0e-14 * math.exp(-((z - 3000.0) / 8000.0) ** 2) * pat + 1.0e-16
            out.append(v)
        return out

    def cdnc(self, month, k):
        z = level_height(k)
        return [1.0e6 + 2.0e8 * math.exp(-z / 2000.0) * (0.6 + 0.4 * math.cos(la)) * (1.0 + 0.2 * math.sin(lo + 0.4 * month))
                * (1.0 if lf == 0.0 else 0.6) for lo, la, lf in zip(self.lon, self.lat, self.land)]

    def murk_source(self, month, k):
        z = level_height(k)
        return [2.0e-3 * (0.15 + lf) * math.exp(-z / 1200.0) * (0.7 + 0.3 * math.sin(2.0 * lo + la)) * (1.0 + 0.2 * season(month, math.sin(la)))
                for lo, la, lf in zip(self.lon, self.lat, self.land)]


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
    if grid in ("variable_3D_monthly_grid", "3D_monthly_grid"):
        return ("time", "full_levels", "nMesh2d_face")
    if grid in ("full_level_face_grid_sw_bands_monthly", "full_level_face_grid_lw_bands_monthly"):
        b = "sw_bands" if "_sw_" in grid else "lw_bands"
        return (b, "time", "full_levels", "nMesh2d_face")
    if grid == "full_level_face_grid":
        return ("full_levels", "nMesh2d_face")
    if axis == "monthly_climatology":
        return ("time", "nMesh2d_face")
    if axis == "emiss_axis":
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


def chem_start_fields():
    """(name, long_name, unit) of the chemistry fields of the suite's read_lfric_fd_dump_field_group (iodef_gal_clim_chem.xml)."""
    text = open(os.path.join(FILE_DEF_DIR, "iodef_gal_clim_chem.xml")).read()
    sect = text[text.index("<!-- Chemistry fields -->"):]
    sect = sect[:sect.index("</field_group>")]
    out = []
    for e in re.finditer(r"<field\s+([^>]*?)/?>", sect):
        a = dict(re.findall(r'(\w+)="([^"]*)"', e.group(1)))
        out.append((a["name"], a.get("long_name", a["name"]), a.get("unit", "kg kg-1")))
    return out


def write_chem_start(path, lons, lats):
    F = Fields(lons, lats)
    nc = base_file(lons, lats)
    nc.dim("full_levels", NLEV)
    for name, long_name, unit in chem_start_fields():
        surf, strat = CHEM_TRACERS.get(name, (1.0e-14, 1.0e-14))
        vals = array.array("d")
        for k in range(NLEV):
            z = level_height(k)
            w = smoothstep((z - 9000.0) / 6000.0)   # 0 in the troposphere, 1 in the stratosphere
            for lo, la in zip(F.lon, F.lat):
                pat = 1.0 + 0.08 * math.sin(2.0 * lo + la) * math.cos(la) + 0.05 * math.cos(3.0 * la)
                v = ((1.0 - w) * surf + w * strat) * pat
                if name == "age_of_air":
                    v = 0.0
                vals.append(v)
        nc.var(name, ("full_levels", "nMesh2d_face"), "d", vals,
               [("long_name", long_name), ("units", unit), ("mesh", "Mesh2d"), ("location", "face"),
                ("online_operation", "once")])
    os.makedirs(os.path.dirname(path), exist_ok=True)
    nc.write(path)
    print("stand-in chemistry start: %s (%d fields)" % (path, len(nc.vars) - 3))


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    emissions = "--ukca-emissions" in sys.argv
    glomap = "--glomap-emissions" in sys.argv
    gc3 = "--gc3-emissions" in sys.argv
    case = args[0]
    mesh = args[1] if len(args) > 1 else os.path.join(case, "mesh_C12.nc")
    coarse = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--coarse=")), None)
    lons, lats = read_face_centres(mesh, coarse or "dynamics")
    regional = "--regional" in sys.argv
    F = Fields(*(regional_position(lons, lats) if regional else (lons, lats)))
    if regional:
        DEF_FILES[DEF_FILES.index("file_def_ancil_gal.xml")] = "file_def_ancil_ral.xml"
    defs = read_file_defs()
    if "--horizon" in sys.argv:
        # topography 'horizon': the regional orography file's horizon angle and aspect fields (file_def_ancil_ral.xml) in the file
        text = open(os.path.join(FILE_DEF_DIR, "file_def_ancil_ral.xml")).read()
        fm = re.search(r'<file id="orography_subgrid_ancil"[^>]*>(.*?)</file>', text, re.S)
        for e in re.finditer(r"<field\s+([^>]*?)/?>", fm.group(1)):
            attrs = dict(re.findall(r'(\w+)="([^"]*)"', e.group(1)))
            if attrs["id"].startswith("horizon_"):
                defs["orography_subgrid_ancil"].append(attrs)
    root = os.path.join(case, "ancil", "coarse") if coarse else os.path.join(case, "ancil")
    if "--chem-start" in sys.argv:
        write_chem_start(os.path.join(root, "chem_start", "chem_start.nc"), lons, lats)

    def kind_for(fid):
        return "f" if fid in ("ozone_ancil", "aerosols_ancil") else "d"

    written = {}
    total = 0
    paths = dict(PATHS)
    if emissions:
        paths.update(EMISSION_PATHS)
    if glomap:
        paths.update({k: v[0] for k, v in GLOMAP_EMISSION_PATHS.items()})
    if gc3:
        paths.update({k: v[0] for k, v in GC3_EMISSION_PATHS.items()})
    for flag, extra in EXTRA_PATHS.items():
        if "--" + flag in sys.argv:
            paths.update(extra)
    if coarse:   # (the files gungho_setup_io takes from coarse_ancil_directory)
        paths = {k: PATHS[k] for k in ("ozone_ancil", "aerosols_ancil")}
    for fid, rel in paths.items():
        if rel in written or (regional and fid not in defs):   # (the regional definitions have no soil_rough_ancil)
            continue
        # (the orography file serves both orography_mean_ancil and orography_subgrid_ancil)
        fields = list(defs[fid])
        if fid == "orography_subgrid_ancil":
            fields += defs["orography_mean_ancil"]
        nc = base_file(lons, lats)
        kind = kind_for(fid)
        timed = any(f.get("axis_ref") == "monthly_climatology" or "monthly" in f.get("grid_ref", "") for f in fields)
        series = fid in ALL_EMISSION_PATHS and ALL_EMISSION_PATHS[fid][2] == "series"
        ntime = SERIES_RECORDS if series else 12
        if timed or series:
            nc.dim("time", ntime)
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
                days = fid == "aerosols_ancil" or series or fid in DAYS_TIME_FILES
                vals = [float(x) for x in (MONTH_DAYS if days else MONTH_HOURS)]
                if days:
                    vals = [float(d) for d in (SERIES_DAYS if series else MONTH_DAYS)]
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
    elif fileid in ("albedo_vis_ancil", "albedo_nir_ancil"):
        for m in range(12):
            extend(F.albedo(m, fileid == "albedo_vis_ancil"))
    elif fileid in ("h2o2_limit_ancil", "ho2_ancil", "no3_ancil", "o3_ancil", "oh_ancil"):
        name = {"h2o2_limit_ancil": "H2O2", "ho2_ancil": "HO2", "no3_ancil": "NO3", "o3_ancil": "O3", "oh_ancil": "OH"}[fileid]
        for m in range(12):
            for k in range(NLEV):
                extend(F.oxidant(name, m, k))
    elif fileid.startswith("easy_"):
        which, kind = fileid.split("_")[1], fileid.split("_")[2]
        for b in range(SW_BANDS if kind == "sw" else LW_BANDS):
            for m in range(12):
                for k in range(NLEV):
                    extend(F.easy_aerosol(kind, which, b, m, k))
    elif fileid == "cloud_drop_no_conc_ancil":
        for m in range(12):
            for k in range(NLEV):
                extend(F.cdnc(m, k))
    elif fileid == "emiss_murk_ancil":
        for m in range(12):
            for k in range(NLEV):
                extend(F.murk_source(m, k))
    elif fileid in ALL_EMISSION_PATHS:
        _, peak, kind_ = ALL_EMISSION_PATHS[fileid]
        pat_phase = 0.7 * (list(ALL_EMISSION_PATHS).index(fileid) + 1)
        if kind_ == "clim3d":
            for m in range(12):
                for k in range(NLEV):
                    zk = level_height(k)
                    prof = math.exp(-zk / 2500.0)
                    extend([peak * prof * (0.2 + 0.8 * math.cos(la) ** 2) * (1.0 + 0.3 * math.sin(3.0 * lo + pat_phase))
                            * (1.0 + 0.3 * season(m, math.sin(la))) for lo, la in zip(F.lon, F.lat)])
        elif kind_ == "nat3d":
            for k in range(NLEV):
                zk = level_height(k)
                prof = math.exp(-zk / 1500.0)
                extend([peak * prof * (0.2 + 0.8 * math.cos(la) ** 2) * (1.0 + 0.3 * math.sin(3.0 * lo + pat_phase))
                        for lo, la in zip(F.lon, F.lat)])
        else:
            for m in range(SERIES_RECORDS if kind_ == "series" else 12):
                vals = []
                for lo, la, lf in zip(F.lon, F.lat, F.land):
                    w = (1.0 - lf) if fileid == "dms_conc_ocean_ancil" else (0.1 + lf)
                    pat = 0.55 + 0.45 * math.sin(2.0 * lo + 1.1 * la + pat_phase) * math.cos(la)
                    vals.append(peak * w * pat * (1.0 + 0.3 * season(m % 12, math.sin(la))))
                extend(vals)
    elif fileid in EMISSION_SCALE:
        peak, where = EMISSION_SCALE[fileid]
        for m in range(12):
            if fileid == "emiss_no_aircrft_ancil":
                for k in range(NLEV):
                    zk = level_height(k)
                    prof = math.exp(-((zk - 10500.0) / 1800.0) ** 2)
                    extend([peak * prof * (0.3 + 0.7 * math.cos(la) ** 2) * (1.0 + 0.2 * math.sin(2.0 * lo + 0.3 * m))
                            for lo, la in zip(F.lon, F.lat)])
            else:
                vals = []
                for lo, la, lf in zip(F.lon, F.lat, F.land):
                    w = lf if where == "land" else (1.0 - lf if where == "sea" else 1.0)
                    pat = 0.55 + 0.45 * math.sin(2.0 * lo + 1.3 * la) * math.cos(la)
                    vals.append(peak * (0.05 + w) * pat * (1.0 + 0.3 * season(m, math.sin(la))))
                extend(vals)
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
