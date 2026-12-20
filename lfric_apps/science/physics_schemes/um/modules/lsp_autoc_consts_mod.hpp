// Mirror of lsp_autoc_consts_mod (UM): the parameters (the tapering variables are only set
// when l_droplet_tpr, which is not ported).
#pragma once

namespace lfric::physics::lsp_autoc_consts_mod {

constexpr double inhomog_rate = 1.0, inhomog_lim = 1.0, r_thresh = 7.0e-6, r_auto = 20.0e-6, n_auto = 1000.0;
constexpr double power_droplet_auto = -0.33333, power_qcl_auto = 2.33333, power_rho_auto = 1.33333;
constexpr double consts_auto = 5907.24, n0_clark = 500.0e6, m0_clark = 1.4584e-8, power_murk = 0.5;
constexpr double auto_graup_qcf_thresh = 3.0e-4, auto_graup_t_thresh = -4.0, auto_graup_coeff = 0.5;
constexpr double z_low_nd = 2000.0, min_drop_alt = 100.0e6;
constexpr double aut_pref = 1350.0, aut_nc = -1.79;

}  // namespace lfric::physics::lsp_autoc_consts_mod
