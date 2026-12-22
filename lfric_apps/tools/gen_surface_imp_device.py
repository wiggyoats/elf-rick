#!/usr/bin/env python3
"""Generates the device (CUDA) copy of the implicit JULES surface scheme, kernel jules_imp. The method: tools/surface_kernels.py.

The 1.5 m diagnostics are left out: they run the cloud scheme over the whole domain, and a call that wants one goes to the host.

usage: gen_surface_imp_device.py [<lfric_apps>]
       gen_surface_imp_device.py --check          (fails when the committed file differs)
"""
from device_traps import SAME, RunDevice, Unreachable
from surface_kernels import J, QSAT, generate

KERNEL = "interfaces/jules_interface/kernel/jules_imp.cpp"
OUT = "interfaces/jules_interface/kernel/jules_imp_device_gen.hpp"
FILES = [J + "/" + f for f in """tilepts_jls.cpp im_sf_pt2_jls.cpp jules_grid_update_implicit_jls.cpp sf_evap_jls.cpp sf_melt_jls.cpp
jules_land_sf_implicit_jls.cpp sice_htf_jls.cpp jules_ssi_sf_implicit_jls.cpp screen_tq_jls.cpp jules_griddiag_sf_implicit_jls.cpp
surf_couple_implicit_mod.cpp""".split()] + [QSAT]
STRUCTS = [(J + "/modules/jules_exp_types_mod.hpp", ["ainfo_type", "coastal_type", "forcing_type", "fluxes_type", "jules_vars_type",
                                                     "progs_type"]),
           (J + "/sf_diags_mod.hpp", ["strnewsfdiag"]), (J + "/land_state.hpp", ["LandState"]),
           (J + "/im_sf_pt2_jls.hpp", ["ImSfPt2Land"]), (J + "/screen_tq_jls.hpp", ["ScreenTqLand"]),
           (J + "/surf_couple_implicit_mod.hpp", ["SurfCoupleImplicitFields"])]

PATCHES = [
    (KERNEL, "  theta_field_sizes::t_i_length = n;  // um_sizes_init(ncells)\n  theta_field_sizes::t_j_length = 1;\n", ""),
    # run() has set it
    (KERNEL, "    if (rad_input_mod::co2_mmr != gas_calc_all_mod::co2_mix_ratio_now)\n"
             "      rad_input_mod::co2_mmr = gas_calc_all_mod::co2_mix_ratio_now;\n", ""),
    (KERNEL, 'if (radiation_config_mod::topography == "horizon") {', "if (l_horizon) {"),
    (KERNEL, "      ainfo.surft_pts = LS.surft_pts;\n",
     "      for (int nn = 1; nn <= ntype; ++nn) ainfo.surft_pts(nn) = LS.surft_pts(nn);  // (arrays do not copy)\n"),
    (KERNEL, "  double r_gamma = bl_option_mod::alpha_cd(1);\n", "  double r_gamma = 2.0;  // bl_option_mod::alpha_cd(1)\n"),
]
CUTS = [(KERNEL, "      if (want_screen) {", "      // (the 1.5 m diagnostics: run_device sends a call that wants one to the host)\n")]

F, V, S, X = "jules_surface_mod::", "jules_vegetation_mod::", "jules_sea_seaice_mod::", "jules_science_fixes_mod::"
LAND = "land && "  # (device_options_ok's argument: the domain has land points)
DIAGS = "sf_diag's switches are set in jules_imp_code: only sq1p5, and l_screen_store with the 1.5 m diagnostics"
SNOW = X + "i_fix_neg_snow != " + X + "ip_fix_neg_snow_none"
NEW_ICE = "nice_use == 1 && nice == 1 follows l_tstar_sice_new; jules_imp_code has nice_use == nice"
# the refusals of the host code: message -> (condition in the code, what tests it before a launch); see device_traps.py
REFUSALS = {
    "im_sf_pt2: i_fix_neg_snow other than none not ported": (X + "i_fix_neg_snow != 0 && land_pts > 0", LAND + X + "i_fix_neg_snow != 0"),
    "im_sf_pt2: land tiles not ported": ("surft_pts(n) > 0 && !L", Unreachable("surf_couple_implicit passes the land state with land points")),
    "jules_land_sf_implicit: land points not ported":
        ("land_pts > 0", Unreachable("surf_couple_implicit calls this version without land points")),
    "jules_land_sf_implicit: l_flake_model not ported": (F + "l_flake_model", LAND + F + "l_flake_model"),
    "jules_land_sf_implicit: snow melt diagnostic not ported": ("sf_diag.smlt", Unreachable(DIAGS)),
    "jules_ssi_sf_implicit: old sea-ice temperature code not ported":
        (("!l_sice_new_code", "else"), "loop == 1 && !(" + S + "nice > 1 || (" + S + "nice == 1 && " + S + "l_tstar_sice_new))"),
    "screen_tq: land points not ported": ("land_pts > 0 && !L", Unreachable("surf_couple_implicit passes the land state with land points")),
    "screen_tq: iscrntdiag other than decoupled_trans not ported":
        (F + "iscrntdiag != " + F + "ip_scrndecpl2", "loop == 1 && " + F + "iscrntdiag != " + F + "ip_scrndecpl2"),
    "screen_tq: l_mr_physics = .false. not ported": ("!l_mr_physics", "loop == 1 && !gen_phys_inputs_mod::l_mr_physics"),
    "sf_evap: i_fix_neg_snow /= none not ported": (SNOW, LAND + SNOW),
    "sf_evap: l_flake_model not ported": (F + "l_flake_model", LAND + F + "l_flake_model"),
    "sf_evap: et_stom diagnostics not ported": ("sf_diag.l_et_stom || sf_diag.l_et_stom_surft", Unreachable(DIAGS)),
    "sf_melt: i_fix_neg_snow /= none not ported": (SNOW, SAME),  # (the sea ice melts through it too)
    "sice_htf: sf_diag%simlt not ported": ("sf_diag.simlt", Unreachable(DIAGS)),
    "jules_imp: nice_use /= nice not ported":
        ("nice_use != n_sea_ice_tile || nice != n_sea_ice_tile",
         S + "nice_use != jules_control_init_mod::n_sea_ice_tile || " + S + "nice != jules_control_init_mod::n_sea_ice_tile"),
    "jules_imp: optional diagnostics not ported":
        ("snomlt_surf_htf || soil_evap || soil_surf_ht_flux || t10m_ssi || q10m_ssi || surf_sw_net || surf_radnet || surf_lw_up || "
         "surf_lw_down", RunDevice("if (jules_imp_wants_host(r)) return false;")),
    "jules_imp: coupled ocean points not ported":
        ("else", RunDevice("if (jules_imp_wants_host(r)) return false;")),
}


def column(params, body):
    return body


if __name__ == "__main__":
    generate("gen_surface_imp_device.py", KERNEL, "jules_imp_code", column, FILES, STRUCTS, REFUSALS, "impdev", "JulesImpDevice", OUT,
             patches=PATCHES, cuts=CUTS, local_names=("col",), extra=[("bool", "l_horizon")], eligibility_args="const bool land, const int loop")
