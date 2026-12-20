// smith_kernel_mod (HoC boundary layer and Smith cloud), ported from the preprocessed Fortran by hoc/f2c/f2c.py
#include "science/physics_schemes/hoc/gen/smith_kernel_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/nlsizes_namelist_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/water_constants_mod.hpp"
#include "science/physics_schemes/um/modules/gen_phys_inputs_mod.hpp"
#include "science/physics_schemes/hoc/gen/ls_arcld.hpp"

namespace lfric::physics::hoc {

// smith_code (smith_kernel_mod.f90 lines 95-273)
void smith_code(int nlayers, int seg_len, double* theta_in_wth_p, double* exner_in_w3_p, double* exner_in_wth_p, double* rh_crit_wth_p, int* ntml_2d_p, int* cumulus_2d_p, double* m_v_p, double* m_cl_p, double* m_cf_p, double* cf_area_p, double* cf_ice_p, double* cf_liq_p, double* cf_bulk_p, double* theta_inc_p, int ndf_wth, int undf_wth, int* map_wth_p, int ndf_w3, int undf_w3, int* map_w3_p, int ndf_2d, int undf_2d, int* map_2d_p) {
  using nlsizes_namelist_mod::bl_levels;
  using planet_constants_mod::p_zero;
  using planet_constants_mod::kappa;
  using planet_constants_mod::cp;
  using water_constants_mod::lc;
  using gen_phys_inputs_mod::l_mr_physics;
  V1<double> theta_in_wth{theta_in_wth_p, 1};
  V1<double> exner_in_w3{exner_in_w3_p, 1};
  V1<double> exner_in_wth{exner_in_wth_p, 1};
  V1<double> rh_crit_wth{rh_crit_wth_p, 1};
  V1<int> ntml_2d{ntml_2d_p, 1};
  V1<int> cumulus_2d{cumulus_2d_p, 1};
  V1<double> m_v{m_v_p, 1};
  V1<double> m_cl{m_cl_p, 1};
  V1<double> m_cf{m_cf_p, 1};
  V1<double> cf_area{cf_area_p, 1};
  V1<double> cf_ice{cf_ice_p, 1};
  V1<double> cf_liq{cf_liq_p, 1};
  V1<double> cf_bulk{cf_bulk_p, 1};
  V1<double> theta_inc{theta_inc_p, 1};
  V2<int> map_wth{map_wth_p, 1, (ndf_wth), 1, (seg_len)};
  V2<int> map_w3{map_w3_p, 1, (ndf_w3), 1, (seg_len)};
  V2<int> map_2d{map_2d_p, 1, (ndf_2d), 1, (seg_len)};
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] A1<double> dmv1(1, seg_len);
  [[maybe_unused]] A3<double> cf_inout(1, seg_len, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> cfl_inout(1, seg_len, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> cff_inout(1, seg_len, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> area_cloud_fraction(1, seg_len, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> rhcpt(1, seg_len, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> qt(1, seg_len, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> qcl_out(1, seg_len, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> qcf_in(1, seg_len, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> tl(1, seg_len, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<double> p_rho_minus_one(1, seg_len, 1, 1, 0, nlayers);
  [[maybe_unused]] A3<double> p_theta_levels(1, seg_len, 1, 1, 0, nlayers);
  [[maybe_unused]] A2<double> fv_cos_theta_latitude(1, seg_len, 1, 1);
  [[maybe_unused]] A2<lg> cumulus(1, seg_len, 1, 1);
  [[maybe_unused]] A2<int> ntml(1, seg_len, 1, 1);
  [[maybe_unused]] int errorstatus = uninit_value<int>();
  [[maybe_unused]] int large_levels = uninit_value<int>();
  [[maybe_unused]] int levels_per_level = uninit_value<int>();
  levels_per_level = 3;
  large_levels = (((((nlayers - 2)) * levels_per_level)) + 2);
  { const int _e1 = seg_len;
  for (i = 1; i <= _e1; ++i) {
    cumulus(i, 1) = ((cumulus_2d(map_2d(1, i)) == 1));
    ntml(i, 1) = ntml_2d(map_2d(1, i));
  } }
  errorstatus = 0;
  { const int _e2 = seg_len;
  for (i = 1; i <= _e2; ++i) {
    { const int _e3 = nlayers;
    for (k = 1; k <= _e3; ++k) {
      tl(i, 1, k) = (((theta_in_wth((map_wth(1, i) + k)) * exner_in_wth((map_wth(1, i) + k)))) - (((lc * m_cl((map_wth(1, i) + k)))) / cp));
      qt(i, 1, k) = (m_v((map_wth(1, i) + k)) + m_cl((map_wth(1, i) + k)));
      qcf_in(i, 1, k) = m_cf((map_wth(1, i) + k));
      cf_inout(i, 1, k) = cf_bulk((map_wth(1, i) + k));
      cff_inout(i, 1, k) = cf_ice((map_wth(1, i) + k));
      cfl_inout(i, 1, k) = cf_liq((map_wth(1, i) + k));
      area_cloud_fraction(i, 1, k) = cf_area((map_wth(1, i) + k));
      rhcpt(i, 1, k) = rh_crit_wth((map_wth(1, i) + k));
    } }
  } }
  { const int _e4 = seg_len;
  for (i = 1; i <= _e4; ++i) {
    p_theta_levels(i, 1, 0) = (p_zero * frpow((exner_in_wth((map_wth(1, i) + 0))), ((1.0 / kappa))));
    p_rho_minus_one(i, 1, 0) = (p_zero * frpow((exner_in_wth((map_wth(1, i) + 0))), ((1.0 / kappa))));
    { const int _e5 = (nlayers - 1);
    for (k = 1; k <= _e5; ++k) {
      p_theta_levels(i, 1, k) = (p_zero * frpow((exner_in_wth((map_wth(1, i) + k))), ((1.0 / kappa))));
      p_rho_minus_one(i, 1, k) = (p_zero * frpow((exner_in_w3((map_w3(1, i) + k))), ((1.0 / kappa))));
    } }
    p_theta_levels(i, 1, nlayers) = (p_zero * frpow((exner_in_wth((map_wth(1, i) + nlayers))), ((1.0 / kappa))));
    p_rho_minus_one(i, 1, nlayers) = 0.0;
  } }
  ls_arcld(ptr(p_theta_levels), ptr(rhcpt), ptr(p_rho_minus_one), seg_len, 1, bl_levels, levels_per_level, large_levels, ptr(fv_cos_theta_latitude), ptr(ntml), ptr(cumulus), l_mr_physics, ptr(qcf_in), ptr(tl), ptr(qt), ptr(qcl_out), ptr(area_cloud_fraction), ptr(cf_inout), ptr(cfl_inout), ptr(cff_inout), errorstatus);
  { const int _e6 = seg_len;
  for (i = 1; i <= _e6; ++i) {
    dmv1(i) = m_v((map_wth(1, i) + 1));
  } }
  { const int _e7 = nlayers;
  for (k = 1; k <= _e7; ++k) {
    { const int _e8 = seg_len;
    for (i = 1; i <= _e8; ++i) {
      theta_inc((map_wth(1, i) + k)) = ((tl(i, 1, k) / exner_in_wth((map_wth(1, i) + k))) - theta_in_wth((map_wth(1, i) + k)));
      m_v((map_wth(1, i) + k)) = qt(i, 1, k);
      m_cl((map_wth(1, i) + k)) = qcl_out(i, 1, k);
      cf_bulk((map_wth(1, i) + k)) = cf_inout(i, 1, k);
      cf_liq((map_wth(1, i) + k)) = cfl_inout(i, 1, k);
      cf_ice((map_wth(1, i) + k)) = cff_inout(i, 1, k);
      cf_area((map_wth(1, i) + k)) = area_cloud_fraction(i, 1, k);
    } }
  } }
  { const int _e9 = seg_len;
  for (i = 1; i <= _e9; ++i) {
    theta_inc((map_wth(1, i) + 0)) = theta_inc((map_wth(1, i) + 1));
    m_v((map_wth(1, i) + 0)) = ((m_v((map_wth(1, i) + 0)) + m_v((map_wth(1, i) + 1))) - dmv1(i));
    m_cl((map_wth(1, i) + 0)) = m_cl((map_wth(1, i) + 1));
    cf_bulk((map_wth(1, i) + 0)) = cf_bulk((map_wth(1, i) + 1));
    cf_liq((map_wth(1, i) + 0)) = cf_liq((map_wth(1, i) + 1));
    cf_ice((map_wth(1, i) + 0)) = cf_ice((map_wth(1, i) + 1));
    cf_area((map_wth(1, i) + 0)) = cf_area((map_wth(1, i) + 1));
  } }
}

}  // namespace lfric::physics::hoc
