// Mirror of lsprec_mod (UM large_scale_precipitation): the single-precision (real_lsprec = real32)
// copies of the physics constants the large-scale precipitation works with.
#pragma once

#include "science/physics_schemes/um/modules/cderived_mod.hpp"
#include "science/physics_schemes/um/modules/cloud_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/conversions_mod.hpp"
#include "science/physics_schemes/um/modules/fsd_parameters_mod.hpp"
#include "science/physics_schemes/um/modules/lsp_autoc_consts_mod.hpp"
#include "science/physics_schemes/um/modules/lsp_dif_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_constants_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_ice_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_radar_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/rad_input_mod.hpp"
#include "science/physics_schemes/um/modules/timestep_mod.hpp"
#include "science/physics_schemes/um/modules/water_constants_mod.hpp"

namespace lfric::physics::lsprec_mod {

using rl = float;  // real_lsprec

constexpr rl zero = 0.0f, half = 0.5f, one = 1.0f, two = 2.0f, ten = 10.0f;
constexpr rl small_number = 1.0842021724855044e-19f;  // sqrt(tiny(zero)) = 2**-63

constexpr rl cpwr = rl(lsp_dif_mod::cpwr), tw1 = rl(lsp_dif_mod::tw1), tw2 = rl(lsp_dif_mod::tw2);
constexpr rl tw3 = rl(lsp_dif_mod::tw3), tw4 = rl(lsp_dif_mod::tw4), tw5 = rl(lsp_dif_mod::tw5);
constexpr rl tcor1 = rl(lsp_dif_mod::tcor1), tcor2 = rl(lsp_dif_mod::tcor2);

constexpr rl auto_graup_qcf_thresh = rl(lsp_autoc_consts_mod::auto_graup_qcf_thresh);
constexpr rl auto_graup_t_thresh = rl(lsp_autoc_consts_mod::auto_graup_t_thresh);
constexpr rl auto_graup_coeff = rl(lsp_autoc_consts_mod::auto_graup_coeff);
constexpr rl inhomog_rate = rl(lsp_autoc_consts_mod::inhomog_rate), inhomog_lim = rl(lsp_autoc_consts_mod::inhomog_lim);
constexpr rl r_thresh = rl(lsp_autoc_consts_mod::r_thresh), r_auto = rl(lsp_autoc_consts_mod::r_auto);
constexpr rl n_auto = rl(lsp_autoc_consts_mod::n_auto);
constexpr rl power_droplet_auto = rl(lsp_autoc_consts_mod::power_droplet_auto);
constexpr rl power_qcl_auto = rl(lsp_autoc_consts_mod::power_qcl_auto);
constexpr rl power_rho_auto = rl(lsp_autoc_consts_mod::power_rho_auto);
constexpr rl consts_auto = rl(lsp_autoc_consts_mod::consts_auto);
constexpr rl aut_pref = rl(lsp_autoc_consts_mod::aut_pref), aut_nc = rl(lsp_autoc_consts_mod::aut_nc);

constexpr rl acc_pref = rl(mphys_constants_mod::acc_pref), acc_qc = rl(mphys_constants_mod::acc_qc);
constexpr rl acc_qr = rl(mphys_constants_mod::acc_qr);
constexpr rl mprog_min = rl(mphys_constants_mod::mprog_min), mprog_abs = rl(mphys_constants_mod::mprog_abs);
constexpr rl ntot_land = rl(mphys_constants_mod::ntot_land), ntot_sea = rl(mphys_constants_mod::ntot_sea);
constexpr rl max_as_enh = rl(mphys_constants_mod::max_as_enh);

constexpr rl zerodegc = rl(conversions_mod::zerodegc), pi = rl(conversions_mod::pi);

constexpr rl m0 = rl(mphys_ice_mod::m0), t_scaling = rl(mphys_ice_mod::t_scaling), qcf0 = rl(mphys_ice_mod::qcf0);
constexpr rl t_agg_min = rl(mphys_ice_mod::t_agg_min), qcfmin = rl(mphys_ice_mod::qcfmin);
constexpr rl thomo = rl(mphys_ice_mod::thomo);

constexpr rl lc = rl(water_constants_mod::lc), lf = rl(water_constants_mod::lf);
constexpr rl rv = rl(planet_constants_mod::rv);
constexpr rl wind_shear_factor = rl(1.5e-4);  // pc2_constants_mod

constexpr rl kliq = rl(mphys_radar_mod::kliq), kice = rl(mphys_radar_mod::kice), mm6m3 = rl(mphys_radar_mod::mm6m3);
constexpr rl ref_lim = rl(mphys_radar_mod::ref_lim), ref_lim_lin = rl(mphys_radar_mod::ref_lim_lin);
constexpr rl mr_lim = rl(mphys_constants_mod::mprog_min), cf_lim = rl(mphys_radar_mod::cf_lim);
constexpr rl nd_lim = rl(mphys_radar_mod::nd_lim), ref_mom = rl(mphys_radar_mod::ref_mom);

inline rl lcrcp, lfrcp, cp, r, repsilon, recip_epsilon, one_minus_epsilon, g;
inline rl timestep;
inline rl ice_width, cff_spread_rate;
inline rl delta_lambda, delta_phi;
inline rl f_cons[4], fsd_eff_lam, fsd_eff_phi, two_d_fsd_factor;  // f_cons(1:3) is f_cons[1..3]
inline rl timestep_mp, cx[201], constp[201], qclmin_rime, area_ratio_prefac, area_ratio_expn, rho_q_veloc;
inline rl lam_evap_enh, ec_auto, tnuc;
inline rl apb1, apb2, apb3, apb4, apb5, apb6;
inline rl ai, bi, nscalesf, aut_qc;

// lsprec_set_reals
inline void lsprec_set_reals() {
  lcrcp = rl(planet_constants_mod::lcrcp);
  lfrcp = rl(planet_constants_mod::lfrcp);
  cp = rl(planet_constants_mod::cp);
  r = rl(planet_constants_mod::r);
  repsilon = rl(planet_constants_mod::repsilon);
  recip_epsilon = rl(planet_constants_mod::recip_epsilon);
  one_minus_epsilon = rl(1.0 - planet_constants_mod::repsilon);
  g = rl(planet_constants_mod::g);
  timestep = rl(timestep_mod::timestep);
  ice_width = rl(cloud_inputs_mod::ice_width);
  cff_spread_rate = rl(cloud_inputs_mod::cff_spread_rate);
  delta_lambda = rl(cderived_mod::delta_lambda);
  delta_phi = rl(cderived_mod::delta_phi);
  for (int n = 1; n <= 3; ++n) f_cons[n] = rl(fsd_parameters_mod::f_cons[n - 1]);
  fsd_eff_lam = rl(fsd_parameters_mod::fsd_eff_lam);
  fsd_eff_phi = rl(fsd_parameters_mod::fsd_eff_phi);
  two_d_fsd_factor = rl(rad_input_mod::two_d_fsd_factor);
  timestep_mp = rl(mphys_constants_mod::timestep_mp);
  for (int n = 0; n < 201; ++n) {
    cx[n] = rl(mphys_constants_mod::cx[n]);
    constp[n] = rl(mphys_constants_mod::constp[n]);
  }
  qclmin_rime = rl(mphys_constants_mod::qclmin_rime);
  area_ratio_prefac = rl(mphys_constants_mod::area_ratio_prefac);
  area_ratio_expn = rl(mphys_constants_mod::area_ratio_expn);
  rho_q_veloc = rl(mphys_constants_mod::rho_q_veloc);
  lam_evap_enh = rl(mphys_constants_mod::lam_evap_enh);
  ec_auto = rl(mphys_constants_mod::ec_auto);
  tnuc = rl(mphys_constants_mod::tnuc);
  apb1 = rl(lsp_dif_mod::apb1);
  apb2 = rl(lsp_dif_mod::apb2);
  apb3 = rl(lsp_dif_mod::apb3);
  apb4 = rl(lsp_dif_mod::apb4);
  apb5 = rl(lsp_dif_mod::apb5);
  apb6 = rl(lsp_dif_mod::apb6);
  ai = rl(mphys_inputs_mod::ai);
  bi = rl(mphys_inputs_mod::bi);
  nscalesf = rl(mphys_inputs_mod::nscalesf);
  aut_qc = rl(mphys_inputs_mod::aut_qc);
}

}  // namespace lfric::physics::lsprec_mod
