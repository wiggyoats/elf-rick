#!/usr/bin/env python3
"""Generates the device (CUDA) copy of the explicit JULES surface scheme, kernel jules_exp.

The host code (interfaces/jules_interface/kernel/jules_exp.cpp and the JULES and UM routines it calls) is the translation of the
Fortran and stays exactly as it is: the CPU build never sees the generated file. This script copies the same function bodies into one
header, namespace lfric::physics::sdev, with the changes a CUDA thread needs and nothing else:

  * one column per thread: the chunk of columns of jules_exp_code is one column (n = 1, t_i_length = t_j_length = 1);
  * the arrays A1..A4, B1 and the views V1..V4 are those of support/farray_column.hpp (one-element arrays on the thread's stack,
    longer ones in an arena interleaved between the threads of a warp), std::vector work arrays are its Buf, and the raw
    pointers to them its eptr. A function that has such arrays opens a ColumnScope, which returns their memory;
  * the four winds and the land fraction the coastal stencil reads from neighbouring cells are whole-domain fields. The host builds
    them (surface_host::whole_domain, the same lines of jules_exp_code) and the device reads them (GV2);
  * throw becomes LFRIC_SDEV_FAIL() (a trap). REFUSALS has the condition the host tests for each one before a launch;
  * std::exp, log, ... become lfric::dlibm (glibc's algorithms ported to the device);
  * module variables resolve to a replica namespace lfric::physics::sdev::<module>: constants are the host's constexprs, run-time
    variables are __constant__ copies that sdev::upload() fills, std::vectors are Tables of fixed capacity.

It stops, with --check too, when the host code has something it does not know: a refusal without a host-side condition
(tools/device_traps.py), a call not known to run on the device, a module variable without a replica or written by the device code
(tools/device_checks.py), or a line of PATCHES that is no longer there.

usage: gen_surface_device.py [<lfric_apps>]   (writes interfaces/jules_interface/kernel/jules_exp_device_gen.hpp)
       gen_surface_device.py --check          (fails when the committed file differs)
"""
import os
import re
import sys

from device_checks import check_bodies, func_name, split_commas, stop_on, strip_comments, undefined_modules, unknown_namespaces
from device_traps import SAME, RunDevice, Traps, Unreachable
from gen_mphys_device import scan, split_toplevel, strip_namespaces

J = "../jules/jules"
UM = "science/physics_schemes/um"
KERNEL = "interfaces/jules_interface/kernel/jules_exp.cpp"
OUT = "interfaces/jules_interface/kernel/jules_exp_device_gen.hpp"

FILES = [J + "/physiol_util.hpp"] + [J + "/" + f for f in """albpft.cpp albpft_jls_mod.cpp calc_air_dens_jls_mod.cpp
calc_direct_albsoil_mod.cpp cancap.cpp cn_utils.cpp dewpnt_jls.cpp elevate.cpp fcdch.cpp heat_con_jls_mod.cpp
ice_formdrag_lupkes_mod.cpp jules_griddiag_sf_explicit_jls.cpp jules_gridinit_sf_explicit_jls.cpp jules_land_sf_explicit_jls.cpp
jules_ssi_sf_explicit_jls.cpp leaf.cpp leaf_limits.cpp leaf_lit.cpp microbe.cpp phi_m_h.cpp phi_m_h_vol.cpp physiol_jls.cpp raero.cpp
root_frac.cpp sea_rough_int.cpp set_soil_alb_components.cpp sf_flux_mod.cpp sf_resist_jls.cpp sf_rib.cpp sf_stom.cpp sfl_int_mod.cpp
smc_ext.cpp snowtherm_mod.cpp soil_evap.cpp sparm_jls.cpp stdev1.cpp surf_couple_explicit_mod.cpp tilepts_jls.cpp
urbanz0_jls.cpp""".split()] + [UM + "/buoy_tq.cpp", UM + "/dust_srce.cpp", UM + "/qsat_mod.cpp"]
# functions of these files that the kernel does not call (or that are for the host)
SKIP = {"physiol_init", "qsat_mix_real32"}
# where the struct definitions come from
STRUCTS = [(J + "/modules/jules_exp_types_mod.hpp", ["ainfo_type", "coastal_type", "forcing_type", "fluxes_type", "jules_vars_type",
                                                     "progs_type"]),
           (J + "/sf_diags_mod.hpp", ["strnewsfdiag"]), (J + "/land_state.hpp", ["LandState"]),
           (J + "/surf_couple_explicit_mod.hpp", ["SurfCoupleExplicitFields"])]
MODULE_DIRS = [UM + "/modules", "interfaces/jules_interface/modules", J + "/modules", J + "/host"]
TABLE = 32  # capacity of the device copy of a std::vector module variable

# (file, old, new): changes to the host text before the generic ones; each must match exactly once
PATCHES = [
    (J + "/jules_gridinit_sf_explicit_jls.cpp",
     "V2<double> flandg_all, V2<double> u_1_all,\n                                V2<double> v_1_all, V2<double> u_0_all, "
     "V2<double> v_0_all)",
     "GV2<double> flandg_all, GV2<double> u_1_all,\n                                GV2<double> v_1_all, GV2<double> u_0_all, "
     "GV2<double> v_0_all)"),
    (J + "/jules_gridinit_sf_explicit_jls.cpp",
     """    const bool whole = flandg_all.p != nullptr;
    const V2<double> flandg_m = whole ? flandg_all : flandg;
    const V2<double> u_1_m = whole ? u_1_all : u_1_px, v_1_m = whole ? v_1_all : v_1_px;
    const V2<double> u_0_m = whole ? u_0_all : u_0_px, v_0_m = whole ? v_0_all : v_0_px;
""", """    // (a column is always a chunk of the domain: the whole-domain fields)
    const GV2<double> flandg_m = flandg_all;
    const GV2<double> u_1_m = u_1_all, v_1_m = v_1_all;
    const GV2<double> u_0_m = u_0_all, v_0_m = v_0_all;
"""),
    # the only array that is assigned from another function's: its memory has to be the caller's
    (J + "/jules_land_sf_explicit_jls.cpp", "  L.rib_surft = rib_surft;\n",
     "  L.rib_surft.copy_values(rib_surft);  // (allocated by jules_exp_column)\n"),
    (J + "/jules_land_sf_explicit_jls.cpp", "  auto LN = [&](auto& a) -> A2<double>& { return a; };\n  (void)LN;\n", ""),
    # the module's array is contiguous constant memory, a view is of the column's own arrays
    (J + "/physiol_jls.cpp", "  V1<double> dzsoil{jules_soil_mod::dzsoil, 1};\n",
     "  A1<double> dzsoil_copy(1, jules_soil_mod::sm_levels);\n"
     "  for (int k = 1; k <= jules_soil_mod::sm_levels; ++k) dzsoil_copy(k) = jules_soil_mod::dzsoil[k - 1];\n"
     "  V1<double> dzsoil = dzsoil_copy.view();\n"),
    # a dead write of a module variable
    (J + "/sparm_jls.cpp", "  dust_parameters_mod::z0_soil = nvegparm::z0_nvg[soil - npft - 1];\n",
     "  // (dust_parameters_mod::z0_soil is set here on the host and never read)\n"),
    (J + "/urbanz0_jls.cpp",
     "namespace {\nconstexpr double kappa2 = 0.16;  // urban_param_mod: von Karman constant squared\n}\n",
     "constexpr double kappa2 = 0.16;  // urban_param_mod: von Karman constant squared\n"),
    (J + "/albpft_jls_mod.cpp", '  const std::string routinename = "ALBPFT";\n', ""),
    (J + "/albpft_jls_mod.cpp", "  std::string errmsg;\n", ""),
    (J + "/albpft_jls_mod.cpp", '      errmsg = "invalid call to albpft_jls, needs l_albedo_obs and l_spec_albedo";\n', ""),
    # ---- the kernel
    (KERNEL, "    LS.wt_ext_surft = A3<double>(1, lf, 1, sm_levels, 1, n_land_tile);\n",
     "    LS.wt_ext_surft = A3<double>(1, lf, 1, sm_levels, 1, n_land_tile);\n"
     "    LS.rib_surft = Z2(lf, n_land_tile);  // (the host's is assigned in jules_land_sf_explicit_land)\n"),
    (KERNEL, "    LS.z0h_z0m = z0h_z0m_tiles();\n", ""),
    (KERNEL, 'if (radiation_config_mod::topography == "horizon") {', "if (tables::topography_horizon) {"),
    (KERNEL, "  theta_field_sizes::t_i_length = n;  // um_sizes_init(ncells)\n  theta_field_sizes::t_j_length = 1;\n", ""),
    (KERNEL, "  if (have_land) f.land = &LS;\n", "  if (have_land) f.land = &LS;  // (a pointer into this thread's stack)\n"),
]

SF_DIAGS = "sf_diag's switches are set in jules_exp_code, all but suv10m_n, l_z0m_gb and the refused z0h_eff and chr10m are false"
F = "jules_surface_mod::"
V = "jules_vegetation_mod::"
S = "jules_sea_seaice_mod::"
X = "jules_science_fixes_mod::"
LAND = "land && "  # (device_options_ok's argument: the domain has land points)
OPTIONAL = 'if (opt(r, "z0h_eff") || opt(r, "chr10m")) return false;'
LAND_DIAG = ("sf_diag.l_tau_1 || sf_diag.l_tau_surft || sf_diag.l_ra || sf_diag.su10 || sf_diag.sv10 || sf_diag.st1p5 || sf_diag.sq1p5 || "
             "sf_diag.l_et_stom || sf_diag.l_et_stom_surft")
CAN_RAD = V + "can_rad_mod != 5 && " + V + "can_rad_mod != 6"
RP2B = "stochastic_physics_run_mod::l_rp2 && stochastic_physics_run_mod::i_rp_scheme == stochastic_physics_run_mod::i_rp2b"
# the refusals of the host code: message -> (condition in the code, what tests it before a launch); see device_traps.py
REFUSALS = {
    "albpft: albpft_call must be 0, 1 or 2": ("albpft_call < 0 || albpft_call > 2", Unreachable("physiol calls this version with 0")),
    "albpft: albpft_call /= 0 (l_albedo_obs) not ported": ("albpft_call != 0", Unreachable("physiol calls this version with 0")),
    "albpft: orient other than spherical / horizontal not ported":
        ("else", "land && any_of(pftparm::orient, [](const int x) { return x != 0 && x != 1; })"),
    "albpft: error exit (ereport)": ("else", Unreachable("physiol calls it with 2, only with l_albedo_obs and l_spec_albedo")),
    "cancap: l_red not ported": ("l_red", LAND + V + "l_red"),
    "cancap: l_crop not ported": ("l_crop", LAND + V + "l_crop"),
    "get_can_ave_fac: l_leaf_n_resp_fix not ported": ("l_leaf_n_resp_fix", LAND + V + "l_leaf_n_resp_fix"),
    "nleaf_from_lai: l_trait_phys not ported": ("l_trait_phys", LAND + V + "l_trait_phys"),
    "nleaf_from_lai: l_crop not ported": ("l_crop", LAND + V + "l_crop"),
    "fcdch: cor_mo_iter /= improved not ported":
        ("cor_mo_iter != Improve_Initial_Guess", F + "cor_mo_iter != " + F + "Improve_Initial_Guess"),
    "fcdch: l_vegdrag not ported": ("l_vegdrag", Unreachable("every caller passes false")),
    "fcdch: i_modiscopt off not ported": ("i_modiscopt != on", F + "i_modiscopt != " + F + "on"),
    "fcdch: srf_ex_cnv_gust off not ported":
        ("srf_ex_cnv_gust != IP_SrfExWithCnv && srf_ex_cnv_gust != 0",
         F + "srf_ex_cnv_gust != " + F + "IP_SrfExWithCnv && " + F + "srf_ex_cnv_gust != 0"),
    "jules_griddiag_sf_explicit: formdrag = effective_z0 not ported": (F + "formdrag == " + F + "effective_z0", SAME),
    "jules_griddiag_sf_explicit: sf_diag%l_ra not ported": ("sf_diag.l_ra", Unreachable(SF_DIAGS)),
    "jules_gridinit_sf_explicit: sf_diag%l_tau_1 not ported": ("sf_diag.l_tau_1", Unreachable(SF_DIAGS)),
    "jules_land_sf_explicit: land points not ported":
        ("land_pts > 0", Unreachable("surf_couple_explicit calls this version without land points")),
    "jules_land_sf_explicit: land diagnostics not ported": (LAND_DIAG, Unreachable(SF_DIAGS)),
    "jules_land_sf_explicit: l_flake_model not ported": (F + "l_flake_model", LAND + F + "l_flake_model"),
    "jules_land_sf_explicit: formdrag = effective_z0 not ported": (F + "formdrag == " + F + "effective_z0", SAME),
    "jules_land_sf_explicit: ctile_orog_fix not ported":
        (X + "ctile_orog_fix != " + X + "correct_sea_only", LAND + X + "ctile_orog_fix != " + X + "correct_sea_only"),
    "jules_land_sf_explicit: i_fix_neg_snow not ported":
        (X + "i_fix_neg_snow != " + X + "ip_fix_neg_snow_none", LAND + X + "i_fix_neg_snow != " + X + "ip_fix_neg_snow_none"),
    "jules_land_sf_explicit: l_elev_land_ice not ported":
        (F + "l_elev_land_ice && L.l_lice_point(l)", Unreachable("jules_exp_code leaves l_lice_point false")),
    "jules_ssi_sf_explicit: l_icerough_prognostic not ported": ("l_icerough_prognostic", S + "l_icerough_prognostic"),
    "jules_ssi_sf_explicit: .not. l_iceformdrag_lupkes not ported": ("!l_iceformdrag_lupkes", "!" + S + "l_iceformdrag_lupkes"),
    "jules_ssi_sf_explicit: iseasurfalg other than coare and fixed not ported":
        ("iseasurfalg != ip_ss_coare_mq && iseasurfalg != ip_ss_fixed",
         S + "iseasurfalg != " + S + "ip_ss_coare_mq && " + S + "iseasurfalg != " + S + "ip_ss_fixed"),
    "jules_ssi_sf_explicit: optional sea/sea-ice diagnostics not ported":
        ("sf_diag.l_tau_1 || sf_diag.l_tau_surft || sf_diag.l_cd_ssi || sf_diag.l_ch_ssi || sf_diag.l_radnet_sea || sf_diag.sfme || "
         "sf_diag.l_t10m || sf_diag.l_q10m", RunDevice(OPTIONAL)),  # (l_t10m and l_q10m: chr10m)
    "jules_ssi_sf_explicit: i_modiscopt off not ported": (F + "i_modiscopt != " + F + "on", SAME),
    "jules_ssi_sf_explicit: l_mr_physics false not ported": ("else", "!gen_phys_inputs_mod::l_mr_physics"),
    "leaf: l_o3_damage not ported": ("l_o3_damage", LAND + V + "l_o3_damage"),
    "leaf: photo_farquhar not ported": ("pft_photo_model != photo_collatz", Unreachable("sf_stom sets photo_collatz or refuses")),
    "leaf_limits: stomata_model not ported":
        ("stomata_model != stomata_jacobs", LAND + V + "stomata_model != " + V + "stomata_jacobs"),
    "leaf_limits: photo_farquhar not ported":
        ("pft_photo_model != photo_collatz", Unreachable("sf_stom sets photo_collatz or refuses")),
    "physiol: nsoilt /= 1 not ported": ("nsoilt != 1", Unreachable("LandState has 1")),
    "physiol: sm_levels /= 4 not ported": ("sm_levels != jules_soil_mod::sm_levels", Unreachable("jules_exp_code passes that one")),
    "physiol: l_triffid not ported": ("l_triffid", LAND + V + "l_triffid"),
    "physiol: l_crop not ported": ("l_crop", LAND + V + "l_crop"),
    "physiol: l_use_pft_psi not ported": ("l_use_pft_psi", LAND + V + "l_use_pft_psi"),
    "physiol: l_co2_interactive not ported": ("l_co2_interactive", Unreachable("its caller passes false")),
    "physiol: can_rad_mod 1 and 4 not ported": ("can_rad_mod != 5 && can_rad_mod != 6", LAND + CAN_RAD),
    "physiol: l_aggregate not ported": (F + "l_aggregate", SAME),
    "physiol: MORUSES canyon emissivity (urbanemis) not ported":
        ("jules_urban_mod::l_moruses_emissivity && surft_pts(jules_surface_types_mod::urban_canyon) > 0 && "
         "!l_emis_surft_set(jules_surface_types_mod::urban_canyon)", Unreachable("jules_exp_code sets l_emis_surft_set for every tile")),
    "sea_rough_int: iseasurfalg other than coare not ported":
        ("iseasurfalg != ip_ss_coare_mq", Unreachable("fcdch calls it for coare and the options jules_ssi_sf_explicit refuses")),
    "sea_rough_int: .not. l_10m_neut not ported": ("!l_10m_neut", S + "iseasurfalg == " + S + "ip_ss_coare_mq && !" + S + "l_10m_neut"),
    "sf_flux: l_vegdrag not ported": ("l_vegdrag", Unreachable("every caller passes false")),
    "sf_resist: l_soil_evap_irrig_separate not ported": ("l_soil_evap_irrig_separate", Unreachable("constexpr false there")),
    "sf_stom: photo_farquhar not ported":
        (("pft_photo_model != photo_collatz", "pp::c3[i] == 1"),
         LAND + V + "photo_model == " + V + "photo_farquhar && any_of(pftparm::c3, [](const int x) { return x == 1; })"),
    "sf_stom: photo_model not ported":
        ("else", LAND + V + "photo_model != " + V + "photo_collatz && " + V + "photo_model != " + V + "photo_farquhar && " + V +
         "photo_model != " + V + "photo_sox_collatz"),
    "sf_stom: l_trait_phys not ported": ("l_trait_phys", LAND + V + "l_trait_phys"),
    "sf_stom: l_co2_interactive not ported": ("l_co2_interactive", Unreachable("physiol's caller passes false")),
    "sf_stom: can_rad_mod 1 and 4 not ported": ("can_rad_mod != 5 && can_rad_mod != 6", LAND + CAN_RAD),
    "sf_stom: stomata_model not ported": ("stomata_model != stomata_jacobs", LAND + V + "stomata_model != " + V + "stomata_jacobs"),
    "sf_stom: l_o3_damage not ported": ("l_o3_damage", LAND + V + "l_o3_damage"),
    "sf_stom: l_sugar not ported": ("l_sugar", LAND + V + "l_sugar"),
    "sf_stom: l_red not ported": ("l_red", LAND + V + "l_red"),
    "sf_stom: l_bvoc_emis not ported": ("l_bvoc_emis", LAND + V + "l_bvoc_emis"),
    "sf_stom: l_crop not ported": ("l_crop", LAND + V + "l_crop"),
    "sfl_int: iscrntdiag = decpl1 not ported":
        ("iscrntdiag == ip_scrndecpl1", Unreachable("only under st1p5 or sq1p5, which are false, or decpl2 or decpl3")),
    "sfl_int: eff_int not ported": ("eff_int", F + "eff_int"),
    "smc_ext: fsmc_shape /= 0 not ported": ("fsmc_shape != 0", LAND + V + "fsmc_shape != 0"),
    "smc_ext: stomata_model sox not ported": ("stomata_model == stomata_sox", LAND + V + "stomata_model == " + V + "stomata_sox"),
    "pft_sparm: l_vegdrag_pft (can_drag_z0) not ported":  # (sparm runs without land points too)
        (V + "l_vegdrag_pft[ipft - 1]",
         "!" + V + "l_spec_veg_z0 && any_of(" + V + "l_vegdrag_pft, [](const bool x) { return x; })"),
    "sparm: l_aggregate not ported": (F + "l_aggregate", SAME),
    "sparm: random parameters with MORUSES not ported": ("jules_urban_mod::l_moruses", RP2B + " && jules_urban_mod::l_moruses"),
    "buoy_tq: l_mr_physics false not ported": ("!gen_phys_inputs_mod::l_mr_physics", SAME),
    "dust_calc_emiss_frac: ntiles == 1 not ported": ("ntiles == 1", LAND + "jules_control_init_mod::n_land_tile == 1"),
    "jules_exp: anthrop_heat flanner / use_wrr not ported":
        ("jules_urban_mod::anthrop_heat_flanner || jules_urban_mod::l_anthrop_heat_use_wrr",
         "jules_urban_mod::l_urban2t && jules_urban_mod::l_anthrop_heat_src && "
         "(jules_urban_mod::anthrop_heat_flanner || jules_urban_mod::l_anthrop_heat_use_wrr)"),
    "jules_exp: flux_bc_opt = specified_fluxes_cd not ported":
        ("bl_option_mod::flux_bc_opt == bl_option_mod::specified_fluxes_cd", SAME),
    "jules_exp: z0h_eff diagnostic not ported": ("z0h_eff_wanted", RunDevice(OPTIONAL)),
    "jules_exp: chr10m diagnostic not ported": ("chr10m_wanted", RunDevice(OPTIONAL)),
    "jules_exp: nice_use /= n_sea_ice_tile":
        ("nice_use != n_sea_ice_tile", S + "nice_use != jules_control_init_mod::n_sea_ice_tile"),
}


def replace_throws(t):
    out, i = [], 0
    pat = re.compile(r"throw\s+std::runtime_error\s*\(")
    while True:
        m = pat.search(t, i)
        if not m:
            return "".join(out) + t[i:]
        out += [t[i:m.start()], "LFRIC_SDEV_FAIL()"]
        i = scan(t, m.end() - 1, "(", ")")


def generic(t):
    t = replace_throws(t)
    t = re.sub(r"\bstd::vector<", "Buf<", t)
    t = re.sub(r"std::find\((\w+)\.begin\(\), \1\.end\(\), (\w+)\) != \1\.end\(\)", r"\1.has(\2)", t)
    t = re.sub(r"\bstatic const\b", "const", t)
    t = t.replace("L.z0h_z0m[", "tables::z0h_z0m[")
    t = re.sub(r"(?<![&\w)\]])&((?:\w+->)?\w[\w.]*)\(", r"\1.at(", t)  # the address of an array's element
    t = re.sub(r"\b(\w+)\.v\.data\(\)", r"\1.data()", t)
    for fn in ("exp", "log", "log10", "sin", "cos", "acos", "asin", "atan", "tan", "pow", "tanh"):
        t = re.sub(r"\bstd::%s\(" % fn, "lfric::dlibm::%s(" % fn, t)
    return t


# ---- the modules

class Module:
    """The variables of one namespace: name -> 'constant', 'variable', 'array' (constexpr), 'vector', 'std::array', 'alias:<ns>'."""

    def __init__(self):
        self.headers = []
        self.names = {}
        self.types = {}
        self.functions = set()


def parse_module_header(path, include, modules):
    t = re.sub(r"^\s*#[^\n]*", "", strip_comments(open(path).read()), flags=re.M)
    parse_namespace(t, "", include, modules)


def parse_namespace(body, ns, include, modules):
    """The declarations of `body`, the text of namespace ns."""
    name = ns[len("lfric::physics::"):] if ns.startswith("lfric::physics::") else None
    mod = modules.setdefault(name, Module()) if name else Module()
    if include not in mod.headers:
        mod.headers.append(include)
    i = cur = 0
    while i < len(body):
        c = body[i]
        if c == '"':
            i = re.compile(r'"(?:[^"\\]|\\.)*"').match(body, i).end()
            continue
        if c == "{":
            j = scan(body, i, "{", "}")
            pre = body[cur:i]
            inner = re.fullmatch(r"\s*namespace ([\w:]+)\s*", pre)
            if inner:
                parse_namespace(body[i + 1:j - 1], (ns + "::" if ns else "") + inner.group(1), include, modules)
                cur = j
            elif "=" not in pre.split("(")[0] and ("(" in pre or re.match(r"\s*(template|struct|enum|class)\b", pre)):
                f = re.search(r"(\w+)\s*\(", pre)
                if f:
                    mod.functions.add(f.group(1))
                s = re.match(r"\s*struct (\w+)\s*$", pre)
                if s:
                    mod.names[s.group(1)] = "constant"  # (a using-declaration gives the type)
                k = re.match(r"\s*;", body[j:])
                j += k.end() if k else 0
                cur = j
            i = j
            continue
        if c == ";":
            statement(body[cur:i].strip(), mod)
            cur = i + 1
        i += 1


def statement(s, mod):
    if s.startswith("using ::"):
        ns, nm = re.fullmatch(r"using ::lfric::physics::([\w:]+)::(\w+)", s).groups()
        mod.names[nm] = "alias:" + ns
        return
    m = re.match(r"((?:inline|extern|constexpr|const|thread_local)\s+)+", s)
    if not m or re.match(r"(static_assert|using|struct|template|enum)\b", s):
        return
    const = "constexpr" in m.group(0) or "const " in m.group(0)
    rest = s[m.end():]
    head = rest.split("=")[0]
    if "(" in head and "(&" not in head and "{" not in head and not rest.startswith("std::vector"):
        mod.functions.add(re.search(r"(\w+)\s*\(", head).group(1))
        return
    ty = re.match(r"((?:std::)?\w+(?:<[\w:, ]+>)?)\s*", rest)
    for d in split_commas(rest[ty.end():]):
        dm = re.match(r"\s*&?\s*(\w+)\s*(\[[^\]]*\])?", d)
        if not dm:
            continue
        nm, dim = dm.groups()
        t = ty.group(1)
        if t.startswith("std::vector"):
            kind = "vector"
        elif t in ("Rp", "RpPft"):
            kind = "vector"
        elif t.startswith("std::"):
            kind = "unsupported"
        elif const and not dim:
            kind = "constant"
        else:
            kind = "variable"
        if "thread_local" in m.group(0):
            kind = "unsupported"
        mod.names[nm] = kind
        mod.types[nm] = re.sub(r"std::vector<(\w+)>", r"\1", t) if t.startswith("std::vector") else "double"


def device_struct(text, name):
    a = text.index("struct %s {" % name)
    body = text[a:scan(text, text.index("{", a), "{", "}")] + ";\n"
    body = re.sub(r"^\s*//[^\n]*\n", "", body, flags=re.M)
    if name == "coastal_type":
        body, k = re.subn(r"V2<double> (flandg_all, u_1_all, v_1_all, u_0_all, v_0_all);", r"GV2<double> \1;", body)
        assert k == 1
    if name == "LandState":
        body, k = re.subn(r"  std::vector<double> z0h_z0m;\n", "", body)
        assert k == 1
    assert "std::" not in body, name
    return body


def member_names(text):
    """The array members of the struct definitions (called with parentheses)."""
    out = set()
    for m in re.finditer(r"^\s*(?:A\d<\w+>|V\d<\w+>|GV2<\w+>|B1)\s+([^;]*);", strip_comments(text), re.M):
        out |= {x.strip() for x in m.group(1).split(",")}
    return out


def file_constants(others):
    """The file-scope constexpr declarations: [(names, text)]."""
    out = []
    for o in others:
        o = strip_comments(o).strip()
        if o.startswith(("constexpr", "inline constexpr")):
            ty = re.match(r"(?:inline )?constexpr\s+\w+\s+", o)
            names = [re.match(r"\s*(\w+)", d).group(1) for d in split_commas(o[ty.end():].rstrip(";"))]
            out.append((names, re.sub(r"^inline ", "", o).rstrip(";") + ";"))
        elif o not in ("", ";") and not o.startswith("using namespace"):
            raise SystemExit("unhandled top-level item: " + o[:100])
    return out


def with_constants(body, consts):
    """Puts the file-scope constants a body uses into it (all the files end up in one namespace)."""
    need, text = [], strip_comments(body)
    for names, decl in reversed(consts):
        if any(re.search(r"(?<![\w.:])%s\b" % n, text) for n in names):
            need.insert(0, "  " + decl)
            text += decl
    return "{" + ("\n" + "\n".join(need) if need else "") + body[1:]


OWNING = r"\b(?:A[1-4]|Buf)<\w+>|\bB1\b"


def device_sig(sig, kernel=False):
    template = re.match(r"template <[^>]*>\s*", sig)
    pre = template.group(0).strip() + "\n" if template else ""
    sig = re.sub(r"^((inline|static)\s+)+", "", sig[template.end():] if template else sig)
    if not kernel:
        sig = re.sub(r"\b(const )?(double|int)\* ?(\w+)", lambda m: "eptr<%s%s> %s" % (m.group(1) or "", m.group(2), m.group(3)), sig)
    return pre, sig


def split_kernel(text):
    """jules_exp_code: (parameter list, whole-domain part, body of the chunk loop, the part of the prologue the device needs)."""
    a = text.index("void jules_exp_code(")
    pend = scan(text, text.index("(", a), "(", ")")
    params = text[text.index("(", a) + 1:pend - 1]
    b = text.index("{", pend)
    body = text[b + 1:scan(text, b, "{", "}") - 1]
    mark = "  // The columns are independent: they are processed in fixed chunks"
    assert body.count(mark) == 1
    prologue, rest = body.split(mark)
    lam = re.search(r'  for_column_chunks\("jules_exp", n_all, \[&\]\(const int c0, const int n\) \{\n', rest)
    end = scan(rest, lam.end() - 2, "{", "}")
    assert rest[end:].strip() == ");", rest[end:]
    chunk = rest[lam.end():end - 1]
    dom = prologue.index("  // buddy_sea: the coastal stencil indexes the whole-domain")
    return params, prologue, chunk, prologue[:dom]


MAXSIZES = ["tile_maxsize", "u_maxsize", "v_maxsize", "sea_u_maxsize", "sea_v_maxsize"]
WHOLE = ["flandg_all", "u_1_all", "v_1_all", "u_0_all", "v_0_all"]


def kernel_function(params, chunk, prologue):
    for nm in MAXSIZES:
        prologue, k = re.subn(r"  const int %s = max_of\(\w+, nh_all\);\n" % nm, "  const int %s = w.%s;\n" % (nm, nm), prologue)
        assert k == 1, nm
    prologue, k = re.subn(r"  auto max_of = \[\].*?\n  \};\n", "", prologue, flags=re.S)
    assert k == 1
    body = "{\n  constexpr int n = 1;  // one column per thread: column c0 + 1 of the domain\n" + prologue
    body += "".join("  const GV2<double> %s{w.%s, nh_all};\n" % (x, x) for x in WHOLE) + chunk + "}"
    return "void jules_exp_column(const WholeDomain& w, const int c0, " + params.strip() + ")", body


def kernel_arguments(text, params):
    """[(type, name, call expression)] of jules_exp_code, from its parameters and the call in run()."""
    call = text.index("  jules_exp_code(\n        r.")
    args = [x.strip() for x in split_commas(text[text.index("(", call) + 1:scan(text, text.index("(", call), "(", ")") - 1])]
    ps = [re.fullmatch(r"\s*(const \w+\*|\w+\*|\w+)\s+(\w+)\s*", p, re.S).groups() for p in split_commas(params)]
    assert len(args) == len(ps), (len(args), len(ps))
    return [(ty, nm, ex) for (ty, nm), ex in zip(ps, args)]


def runner(arguments):
    """The functor of the launch, and the function that fills it from the record."""
    fields = "\n".join("  %s %s;" % (ty, nm) for ty, nm, _ in arguments)
    out = ["// One thread per column: jules_exp_code's arguments, on the device.\nstruct JulesExpDevice {\n  WholeDomain whole;\n"
           "  int first;\n" + fields,
           "  KOKKOS_INLINE_FUNCTION void operator()(const int c) const {\n    jules_exp_column(whole, first + c, "
           + ", ".join(nm for _, nm, _ in arguments) + ");\n  }\n};\n"]
    out.append("// Names the kernel's arguments to `arrays` (support/device_run.hpp) and reads the scalars (host).\n"
               "[[maybe_unused]] static void bind_arguments(kcap::Record& r, devrun::DeviceArrays& arrays, JulesExpDevice& f) {")
    for ty, nm, ex in arguments:
        m = re.fullmatch(r'r\.(r8|i4|r8s|i4s)\("(\w+)"\)', ex)
        o = re.fullmatch(r'opt\(r, "(\w+)"\)', ex)
        if o:
            assert ty == "double*"
            out.append('  f.%s = nullptr;\n  if (r.get("%s").count() > 1) arrays.inout("%s", f.%s);' % (nm, o.group(1), o.group(1), nm))
        elif m and m.group(1) in ("r8s", "i4s"):
            assert "*" not in ty
            out.append("  f.%s = %s;" % (nm, ex))
        else:
            assert m and "*" in ty, (ty, nm, ex)
            out.append('  arrays.%s("%s", f.%s);' % ("in" if ty.startswith("const") else "inout", m.group(2), nm))
    return "\n".join(out + ["}\n"])


PRELUDE = r'''// GENERATED by tools/gen_surface_device.py from the host JULES surface sources; do not edit. See that script.
//
// The device copy of the explicit surface scheme: the same function bodies as the host translation, in namespace
// lfric::physics::sdev, callable from a CUDA thread (one column per thread). CUDA builds only.
#pragma once

#include <Kokkos_Core.hpp>

#include <cfloat>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <type_traits>
#include <vector>

#include "support/column_chunks.hpp"
#include "support/dev_column.hpp"
#include "support/device_libm.hpp"
#include "support/device_run.hpp"
#include "support/farray.hpp"
#include "support/farray_column.hpp"
#include "support/fortran.hpp"
#include "jules/urbanz0_jls.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/qsat_inline.hpp"
@@INCLUDES@@

#ifdef KOKKOS_ENABLE_CUDA

#pragma nv_diag_suppress 20091  // (a __constant__ replica named in the host pass of a host-device function: never run there)
#pragma nv_diag_error 20011, 20014  // (a call of a host function from this code: nvcc would drop the code after it)

#define LFRIC_SDEV_FAIL() ::lfric::physics::devarena::fail()

namespace lfric::physics::sdev {

using lfric::physics::colarr::A1;
using lfric::physics::colarr::A2;
using lfric::physics::colarr::A3;
using lfric::physics::colarr::A4;
using lfric::physics::colarr::B1;
using lfric::physics::colarr::Buf;
using lfric::physics::colarr::eptr;
using lfric::physics::colarr::GV2;
using lfric::physics::colarr::uninit_value;
using lfric::physics::colarr::V1;
using lfric::physics::colarr::V2;
using lfric::physics::colarr::V3;
using lfric::physics::colarr::V4;
using lg = unsigned char;  // (f2c's logical)

// What jules_exp_code computes once for the whole domain (surface_host::whole_domain), the fields in device memory.
struct WholeDomain {
  int tile_maxsize, u_maxsize, v_maxsize, sea_u_maxsize, sea_v_maxsize;
  const double *flandg_all, *u_1_all, *v_1_all, *u_0_all, *v_0_all;  // null unless buddy_sea is on
};

'''

HELPERS = set("""fipow frpow fsign fmax2 fmin2 uninit_value LFRIC_SDEV_FAIL A1 A2 A3 A4 B1 V1 V2 V3 V4 devarena::ColumnScope
qsat_wat_mix_point qsat_wat_point lfric::dlibm::exp lfric::dlibm::log lfric::dlibm::log10 lfric::dlibm::pow
lfric::dlibm::atan""".split())
METHODS = {"at", "view", "data", "size", "has", "copy_values"}
ARRAY_TYPES = [r"A[1-4]<\w+>", r"V[1-4]<\w+>", r"GV2<\w+>", "B1", r"Buf<\w+>", r"eptr<(?:const )?\w+>"]


class Replicas:
    """The device copies of the module variables the generated functions `parts` name."""


def replicate_modules(apps, parts, namespace, skip=(), capacity=TABLE):
    modules = {}
    for d in MODULE_DIRS:
        for f in sorted(os.listdir(os.path.join(apps, d))):
            if f.endswith(".hpp") and not (d.startswith(UM) and f.startswith("jules_")):  # (the UM side has some of its own)
                inc = os.path.normpath(os.path.join(d, f)).replace("../jules/", "")
                parse_module_header(os.path.join(apps, d, f), inc, modules)
    code = "\n".join(strip_comments(s + "\n" + b) for _, s, b, _ in parts)
    words = set(re.findall(r"\w+", code))
    used = [m for m in modules if re.search(r"(?<![\w])%s\b(?=::|;)" % re.escape(m), code) and m not in skip]
    for m in list(used):  # what the used ones alias
        used += [k[6:] for n, k in modules[m].names.items() if k.startswith("alias:") and n in words]
    used = sorted(set(used), key=lambda m: (m.startswith("jules_host::"), m))
    includes, replica, uploads, tables, runtime, constants = [], [], [], [], set(), set()
    for m in used:
        mod, last = modules[m], m.split("::")[-1]
        includes += ['#include "%s"' % h for h in mod.headers]
        lines = ["namespace %s {" % m]
        for nm in sorted(set(mod.names) & words):
            kind = mod.names[nm]
            if kind.startswith("alias:"):
                lines.append("using lfric::physics::%s::%s::%s;" % (namespace, kind[6:], nm))
                runtime.add((last, nm))
            elif kind == "constant":
                lines.append("using lfric::physics::%s::%s;" % (m, nm))
                constants.add((last, nm))
            elif kind == "vector":
                lines.append("__constant__ colarr::Table<%s, %d> %s;" % (mod.types[nm], capacity, nm))
                tables.append((m, nm, mod.types[nm]))
                runtime.add((last, nm))
            elif kind == "variable":
                lines.append("__constant__ std::remove_cv_t<std::remove_reference_t<decltype(lfric::physics::%s::%s)>> %s;" % (m, nm, nm))
                uploads.append((m, nm))
                runtime.add((last, nm))
        replica.append("\n".join(lines + ["}  // namespace %s" % m]))
    r = Replicas()
    r.used, r.includes, r.replica, r.uploads, r.tables, r.runtime, r.constants = used, includes, replica, uploads, tables, runtime, constants
    r.updates = ["  cache.update(%s::%s::%s, lfric::physics::%s::%s);" % (namespace, m, nm, m, nm) for m, nm in uploads]
    r.updates += ["  cache.update(%s::%s::%s, colarr::table_of<%s, %d>(lfric::physics::%s::%s));" % (namespace, m, nm, ty, capacity, m, nm)
                  for m, nm, ty in tables]
    return r


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    apps = os.path.abspath(args[0] if args else os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
    read = lambda rel: open(os.path.join(apps, rel)).read()  # noqa: E731

    def patched(rel):
        t = read(rel)
        for p, old, new in PATCHES:
            if p == rel:
                if t.count(old) != 1:
                    raise SystemExit("%s: a patched line is not there once: %r" % (rel, old[:90]))
                t = t.replace(old, new)
        return t

    # ---- the functions
    traps = Traps(REFUSALS)
    parts = []  # (file, signature, body, template prefix)
    for rel in FILES:
        text = patched(rel)
        if rel.endswith("jules_ssi_sf_explicit_jls.cpp"):  # (physiol_util.hpp has a col too)
            text = re.sub(r"(?<!\w)col\(", "ssi_col(", text)
        if rel.endswith("physiol_jls.cpp"):  # the host's set-up from the namelist
            a = text.index("void physiol_init(")
            text = text[:a] + text[scan(text, text.index("{", a), "{", "}"):]
        if rel.endswith("qsat_mod.cpp"):  # the real64 routines
            text = text[:text.index("namespace {\n// qsat_mix_real32_1D")]
        traps.collect(rel, text)
        items = split_toplevel(generic(strip_namespaces(text)))
        consts = file_constants([x for k, x in items if k != "func"])
        for kind, item in items:
            if kind == "func" and func_name(item[0]) not in SKIP:
                pre, sig = device_sig(strip_leading_comments(item[0]))
                if not re.match(r"[A-Za-z]", sig):
                    raise SystemExit("%s: not a function: %r" % (rel, sig[:80]))
                parts.append((rel, sig, with_constants(item[1], consts), pre))
    ktext = patched(KERNEL)
    params, whole, chunk, prologue = split_kernel(ktext)
    traps.collect(KERNEL, chunk)
    traps.collect(KERNEL, prologue)
    sig, body = kernel_function(params, chunk, prologue)
    parts.append((KERNEL, sig, generic(body), ""))
    traps.finish(read(KERNEL))
    # a function that owns arrays gives their memory back when it returns
    parts = [(rel, sig, "{\n  const devarena::ColumnScope scope;" + body[1:] if re.search(OWNING, strip_comments(body)) else body, pre)
             for rel, sig, body, pre in parts]

    structs = "\n".join(device_struct(read(p), nm) for p, names in STRUCTS for nm in names)

    # ---- the modules
    mods = replicate_modules(apps, parts, "sdev", skip=("theta_field_sizes",))
    used, includes, replica, tables, runtime, constants = mods.used, mods.includes, mods.replica, mods.tables, mods.runtime, mods.constants
    replica.append("namespace theta_field_sizes {  // um_sizes_init(1): one column\nconstexpr int t_i_length = 1, t_j_length = 1;\n}")
    constants |= {("theta_field_sizes", "t_i_length"), ("theta_field_sizes", "t_j_length")}
    replica.append("namespace tables {  // not module variables: c_z0h_z0m's ratios (z0h_z0m_tiles of jules_exp.cpp), topography == 'horizon'\n"
                   "__constant__ colarr::Table<double, %d> z0h_z0m;\n__constant__ bool topography_horizon;\n}" % TABLE)

    # ---- the checks
    checked = [(rel, pre + sig, body) for rel, sig, body, pre in parts]
    stop_on(check_bodies(checked, runtime, HELPERS, METHODS, ARRAY_TYPES, member_names(structs)) +
            undefined_modules(checked, runtime, constants) +
            unknown_namespaces(checked, {x for m in used for x in m.split("::")} |
                               {"theta_field_sizes", "tables", "devarena", "std", "numeric_limits", "lfric", "dlibm"}), "gen_surface_device.py")

    # ---- the header
    out = [PRELUDE.replace("@@INCLUDES@@", "\n".join(sorted(set(includes))))]
    out.append("// ---- replica of the module variables the device code reads\n")
    out.append("\n".join(replica))
    out.append("\n// The run-time module variables, copied to the device when they changed (call before a launch, on the host). static:\n"
               "// the __constant__ replicas belong to the translation unit, so this function must too.\n"
               "[[maybe_unused]] static void upload(cudaStream_t stream, const std::vector<double>& z0h_z0m, const bool topography_horizon) {\n"
               "  static devarena::ConstantCache cache;\n  cache.begin(stream);")
    out += mods.updates
    out.append("  cache.update(sdev::tables::z0h_z0m, colarr::table_of<double, %d>(z0h_z0m));\n"
               "  cache.update(sdev::tables::topography_horizon, topography_horizon);\n  cache.end();\n}\n" % TABLE)
    out.append("// ---- the derived types, with the device's arrays\n")
    out.append(structs)
    out.append("// ---- forward declarations\n")
    defaults = default_arguments(apps)
    for rel, sig, body, pre in parts:
        out.append(pre + "KOKKOS_INLINE_FUNCTION " + defaults.get((rel, func_name(sig)), sig) + ";")
    cur = None
    for rel, sig, body, pre in parts:
        if rel != cur:
            out.append("\n// ---- from %s\n" % rel.replace("../", ""))
            cur = rel
        out.append(pre + "KOKKOS_INLINE_FUNCTION " + sig + " " + body + "\n")
    out.append("// ---- the launch\n")
    out.append(runner(kernel_arguments(ktext, params)))
    out.append("}  // namespace lfric::physics::sdev\n\nnamespace lfric::physics::surface_host {\n")
    out.append("// jules_exp_code's lines before the loop over the chunks of columns: what it computes for the whole domain.\n"
               "struct WholeDomainHost {\n  sdev::WholeDomain w{};\n  A2<double> flandg_all, u_1_all, v_1_all, u_0_all, v_0_all;\n};\n")
    out.append("[[maybe_unused]] static WholeDomainHost whole_domain(" + re.sub(r"\b(const )?(\w+)(\*?) (\w+)(?=,|$)",
               lambda m: "[[maybe_unused]] " + m.group(0), re.sub(r"\s+", " ", params.strip())) + ") {" + whole +
               "  WholeDomainHost h;\n" + "".join("  h.w.%s = %s;\n" % (x, x) for x in MAXSIZES) +
               "".join("  h.%s = std::move(%s);\n" % (x, x) for x in WHOLE) +
               "  (void)k_blend_tq;\n  (void)n_all;\n  return h;\n}\n")
    out.append("// whole_domain with the arguments of the record (as run() calls jules_exp_code).\n"
               "[[maybe_unused]] static WholeDomainHost whole_domain(kcap::Record& r) {\n"
               "  const auto opt = [](kcap::Record& rec, const char* name) -> double* {\n"
               "    kcap::Array& a = rec.get(name);\n    return a.count() <= 1 ? nullptr : a.r8();\n  };\n  return whole_domain("
               + ", ".join(ex for _, _, ex in kernel_arguments(ktext, params)) + ");\n}\n")
    out.append("template <class V, class F>\nstatic bool any_of(const V& v, F f) {\n  for (const auto x : v)\n    if (f(x)) return true;\n"
               "  return false;\n}\n")
    out.append(traps.emit("device_options_ok", args="const bool land"))
    out.append("// True when every std::vector of the modules fits its device copy.\n[[maybe_unused]] static bool tables_fit(const std::vector<double>& z0h_z0m) {\n"
               "  std::size_t most = z0h_z0m.size();")
    out += ["  most = std::max<std::size_t>(most, %s::%s.size());" % (m, nm) for m, nm, _ in tables]
    out.append("  return most <= %d;\n}\n" % TABLE)
    out.append("}  // namespace lfric::physics::surface_host\n\n#endif  // KOKKOS_ENABLE_CUDA\n")
    text = re.sub(r"\n{3,}", "\n\n", "\n".join(out))
    dest = os.path.join(apps, OUT)
    if "--check" in sys.argv:
        if not os.path.exists(dest) or open(dest).read() != text:
            print(os.path.basename(OUT) + " is out of date: run tools/gen_surface_device.py")
            sys.exit(1)
        print(os.path.basename(OUT) + " is up to date")
        return
    open(dest, "w").write(text)
    print("wrote", dest, len(text.splitlines()), "lines")


def strip_leading_comments(sig):
    return re.sub(r"^(\s*//[^\n]*\n)+", "", sig).strip()


def default_arguments(apps, files=FILES):
    """(file, function) -> the signature with default arguments, from the host's header, for the functions that have some."""
    out = {}
    for rel in files:
        h = os.path.join(apps, rel[:-4] + ".hpp") if rel.endswith(".cpp") else None
        if not h or not os.path.exists(h):
            continue
        t = strip_comments(open(h).read())
        for m in re.finditer(r"^(?:void|bool|double|int) (\w+)\(", t, re.M):
            end = scan(t, m.end() - 1, "(", ")")
            decl = t[m.start():end]
            if "=" in decl:
                out[(rel, m.group(1))] = device_sig(decl)[1]
    return out


if __name__ == "__main__":
    main()
