#!/usr/bin/env python3
"""Generates the device (CUDA) copy of the JULES snow and hydrology step, kernel jules_extra. The method: tools/surface_kernels.py.

Two things are the whole domain's, not a column's: whether it has land points (without any, the kernel leaves every output alone) and
whether it has soil points (hydrol then takes the soil branch at the land-ice points too). The host counts them, with the lines of
jules_extra_code before its loop over the chunks of columns (extradev_host::domain_points), and the device takes them as arguments.

usage: gen_surface_extra_device.py [<lfric_apps>]
       gen_surface_extra_device.py --check          (fails when the committed file differs)
"""
import re

from device_traps import SAME, Unreachable
from gen_mphys_device import scan
from surface_kernels import J, function_text, generate

KERNEL = "interfaces/jules_interface/kernel/jules_extra.cpp"
OUT = "interfaces/jules_interface/kernel/jules_extra_device_gen.hpp"
FILES = [J + "/" + f for f in """tilepts_jls.cpp sparm_jls.cpp infiltration_rate_jls.cpp canopysnow_jls.cpp layersnow_jls.cpp snowtherm_mod.cpp
tridag_jls.cpp snowpack_jls.cpp snowgrain_jls.cpp compactsnow_jls.cpp relayersnow_jls.cpp snow_jls.cpp frunoff_jls.cpp sieve_jls.cpp
surf_hyd_jls.cpp calc_baseflow_jules_jls.cpp hyd_con_ch_jls.cpp darcy_ch_jls.cpp gauss_jls.cpp soil_hyd_jls.cpp calc_zw_jls.cpp
soil_hyd_wt_jls.cpp heat_con_jls_mod.cpp soil_htc_jls.cpp ice_htc_jls.cpp soilmc_jls.cpp hydrol_jls.cpp""".split()]
STRUCTS = [(J + "/sf_diags_mod.hpp", ["strnewsfdiag"])]

PATCHES = [
    (J + "/hydrol_jls.cpp", "  const V1<double> dzsoil{jules_soil_mod::dzsoil, 1, jules_soil_mod::sm_levels};\n",
     "  A1<double> dzsoil_copy(1, jules_soil_mod::sm_levels);  // (the module's array is contiguous constant memory)\n"
     "  for (int k = 1; k <= jules_soil_mod::sm_levels; ++k) dzsoil_copy(k) = jules_soil_mod::dzsoil[k - 1];\n"
     "  const V1<double> dzsoil = dzsoil_copy.view();\n"),
    # a dead write of a module variable
    (J + "/sparm_jls.cpp", "  dust_parameters_mod::z0_soil = nvegparm::z0_nvg[soil - npft - 1];\n",
     "  // (dust_parameters_mod::z0_soil is set here on the host and never read)\n"),
    (KERNEL, "  theta_field_sizes::t_i_length = seg_len;\n  theta_field_sizes::t_j_length = 1;\n", ""),
]

F, V, B = "jules_surface_mod::", "jules_vegetation_mod::", "jules_soil_biogeochem_mod::"
RP2B = "stochastic_physics_run_mod::l_rp2 && stochastic_physics_run_mod::i_rp_scheme == stochastic_physics_run_mod::i_rp2b"
DIAGS = "jules_extra_code sets no switch of sf_diag"
SN = "jules_snow_mod::"
# the refusals of the host code: message -> (condition in the code, what tests it before a launch); see device_traps.py. The host reaches
# them only with land, and run_device tests them only then.
REFUSALS = {
    "pft_sparm: l_vegdrag_pft (can_drag_z0) not ported":
        (V + "l_vegdrag_pft[ipft - 1]", "!" + V + "l_spec_veg_z0 && any_of(" + V + "l_vegdrag_pft, [](const bool x) { return x; })"),
    "sparm: l_aggregate not ported": (F + "l_aggregate", SAME),
    "sparm: random parameters with MORUSES not ported": ("jules_urban_mod::l_moruses", RP2B + " && jules_urban_mod::l_moruses"),
    "relayersnow: Unrecognised option for relayering the snowpack (relayersnow_mod.f90:393)":
        ("i_relayer_opt != ip_relayer_linear && i_relayer_opt != ip_relayer_rgrain_inv",
         SN + "i_relayer_opt != " + SN + "ip_relayer_linear && " + SN + "i_relayer_opt != " + SN + "ip_relayer_rgrain_inv"),
    "snow: l_flake_model not ported": ("l_flake_model", F + "l_flake_model"),
    "snow: sf_diag%l_snice not ported": ("sf_diag.l_snice", Unreachable(DIAGS)),
    "snowpack: l_flake_model not ported": (F + "l_flake_model", SAME),
    "snowpack: l_elev_land_ice not ported": (F + "l_elev_land_ice", SAME),
    "snowpack: sf_diag%l_snice not ported": ("sf_diag.l_snice", Unreachable(DIAGS)),
    "surf_hyd: l_pdm (pdm) not ported": ("soil_pts > 0 && l_pdm", "jules_hydrology_mod::l_pdm"),
    "hyd_con_ic: l_vg_soil (hyd_con_vg) not ported": ("jules_soil_mod::l_vg_soil", SAME),
    "darcy_ic: l_vg_soil (darcy_vg) not ported": ("jules_soil_mod::l_vg_soil", SAME),
    "soil_htc: l_bedrock (bedrock) not ported": ("jules_soil_mod::l_bedrock", SAME),
    "soil_htc: l_bgc_heat not ported": (B + "l_bgc_heat", SAME),
    "hydrol: nsoilt /= 1 not ported": ("nsoilt != 1", Unreachable("jules_extra_code has 1")),
    "hydrol: sm_levels /= 4 not ported": ("sm_levels != jules_soil_mod::sm_levels", Unreachable("jules_extra_code passes that one")),
    "hydrol: l_wetland_unfrozen (calc_zw_inund) not ported": ("l_wetland_unfrozen", "jules_hydrology_mod::l_wetland_unfrozen"),
    "hydrol: l_elev_land_ice (elev_htc) not ported": ("else", F + "l_elev_land_ice"),
    "hydrol: l_nitrogen with 4pool (n_leach) not ported":
        ("soil_bgc_model == soil_model_4pool && jules_vegetation_mod::l_nitrogen",
         B + "soil_bgc_model == " + B + "soil_model_4pool && " + V + "l_nitrogen"),
}

MARK = "  // The columns are independent: they are processed in fixed chunks"
RETURN = "  if (land_pts_domain == 0) return;\n"
SOIL = "  const int soil_pts_domain = any_soil_domain ? 1 : 0;  // only whether it is zero matters\n"


def split(body):
    """(the lines for the whole domain, the body of the loop over the chunks)"""
    assert body.count(MARK) == 1 and body.count(RETURN) == 1 and body.count(SOIL) == 1
    prologue, rest = body.split(MARK)
    lam = re.search(r'  for_column_chunks\("jules_extra", seg_len, \[&\]\(const int c0, const int seg_len\) \{\n', rest)
    end = scan(rest, lam.end() - 2, "{", "}")
    assert rest[end:].strip() == ");", rest[end:]
    return prologue, rest[lam.end():end - 1]


def column(params, body):
    prologue, chunk = split(body)
    lines = "  using jules_control_init_mod::n_land_tile;  // nsurft\n  const int nsurft = n_land_tile;\n"
    assert prologue.startswith("\n" + lines) or lines in prologue
    return lines + chunk


def host_code(text):
    """jules_extra_code's lines for the whole domain, as a function of the host."""
    _, body = function_text(text, "jules_extra_code")
    prologue, _ = split(body)
    prologue = prologue.replace(RETURN, "").replace(SOIL, "")
    return ("// The land points of the domain, and whether it has a soil point: jules_extra_code's lines before the loop over the chunks.\n"
            "struct DomainPoints {\n  int land;\n  bool soil;\n};\n"
            "[[maybe_unused]] static DomainPoints domain_points(const int32_t seg_len, const double* tile_fraction, const double* soil_moist_sat,\n"
            "                                                  const int32_t* map_tile, const int32_t ndf_tile, const int32_t* map_2d,\n"
            "                                                  const int32_t ndf_2d) {" + prologue +
            "  return {land_pts_domain, any_soil_domain};\n}\n")


if __name__ == "__main__":
    generate("gen_surface_extra_device.py", KERNEL, "jules_extra_code", column, FILES, STRUCTS, REFUSALS, "extradev", "JulesExtraDevice", OUT,
             patches=PATCHES, local_names=("col", "cols"), extra=[("int", "soil_pts_domain")], numbered=True, host_code=host_code)
