// Mirror of pc2_constants_mod (UM): the parameters used so far.
#pragma once

namespace lfric::physics::pc2_constants_mod {

constexpr double cloud_rounding_tol = 1.0e-12;
constexpr double one_over_qcf0 = 1.0e4;
constexpr double min_in_cloud_qcf = 1.0e-6;
constexpr double one_over_min_in_cloud_qcf = 1.0e6;
constexpr double condensate_limit = 1.0e-10;
constexpr double wcgrow = 5.0e-4;

// PC2 homogeneous forcing / turbulence (pc2_homog_plus_turb)
constexpr int i_pc2_homog_g_cf = 1;
constexpr int i_pc2_homog_g_width = 2;
constexpr int i_pc2_homog_g_rev = 4;
constexpr double pdf_merge_power = 0.5;
constexpr double pdf_power = 0.0;
constexpr double dbsdtbs_exp = 10.05;

// PC2 erosion (pc2_hom_conv)
constexpr int pc2eros_exp_rh = 1;
constexpr int pc2eros_hybrid_sidesonly = 3;
constexpr int i_pc2_erosion_explicit = 1;
constexpr int i_pc2_erosion_implicit = 2;
constexpr int i_pc2_erosion_analytic = 3;

// PC2 initiation (pc2_initiation_ctl, pc2_bm_initiate, bm_ez_diagnosis)
constexpr double bm_tiny = 1.0e-10;
constexpr double bm_negative_init = -999.0;
constexpr int pc2init_smith = 1;
constexpr int pc2init_bimodal = 2;
constexpr int pc2init_logic_original = 1;
constexpr int pc2init_logic_simplified = 2;
constexpr int pc2init_logic_smooth = 3;
constexpr int pc2init_logic_smooth_fix = 4;

// PC2 boundary layer ice forcing (pc2_bl_inhom_ice)
constexpr double ls_bl0 = 1.0e-4;
constexpr double max_in_cloud_qcf = 2.0e-3;


// (added for conv_gr)
constexpr int i_cld_pc2 = 2;

constexpr int acf_off = 0, acf_cusack = 1, acf_brooks = 2;  // i_cld_area options

}  // namespace lfric::physics::pc2_constants_mod
