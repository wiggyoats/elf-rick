// casim_reflec_mod (casim_reflec_mod.f90)
#include "casim/casim_reflec_mod.hpp"

#include "casim/casim_stph.hpp"
#include "casim/distributions.hpp"

#include "casim/mphys_constants.hpp"
#include "casim/mphys_parameters.hpp"
#include "casim/mphys_switches.hpp"
#include "casim/special.hpp"

namespace lfric::physics::casim {

// setup_reflec_constants (casim_reflec_mod.f90)
void setup_reflec_constants() {
  using mphys_parameters::cloud_params;
  using mphys_parameters::graupel_params;
  using mphys_parameters::rain_params;
  using mphys_constants::pi;  // special's pi is mphys_constants' pi
  using namespace casim_reflec_mod;

  constexpr double s_ice_density = 900.0;  // [kg m-3]

  kclw = (kliq / 0.93) * fipow((6.0 / pi) / cloud_params.density, 2);
  krain = (kliq / 0.93) * fipow((6.0 / pi) / rain_params.density, 2);
  kgraup = (kice / 0.93) * fipow((6.0 / pi) / graupel_params.density, 2);
  kice_a = (kice / 0.93) * fipow((6.0 / pi) / s_ice_density, 2);
  kice_c = (kice / 0.93) * fipow((6.0 / pi) / s_ice_density, 2);
}

// casim_reflec (casim_reflec_mod.f90): the radar reflectivity of one column, in total and by hydrometeor [dBZ].
void casim_reflec(int ixy_inner, int points, int, V1<double> rho, V2<double> qfields, V2<double> cffields,
                  V1<double> dbz_tot_c, V1<double> dbz_g_c, V1<double> dbz_i_c, V1<double> dbz_i2_c,
                  V1<double> dbz_l_c, V1<double> dbz_r_c) {
  using namespace casim_reflec_mod;
  using namespace mphys_parameters;
  using distributions::dist_lambda;
  using distributions::dist_mu;
  using distributions::dist_n0;
  using mphys_constants::pi;
  using mphys_switches::l_g;
  using mphys_switches::l_warm;
  if (casim_stph::l_rp2_casim) throw std::runtime_error("casim_reflec: l_rp2_casim not ported");
  // (with l_cfrac_casim_diag_scheme the Fortran warns, once, that the cloud fraction is taken as 1)
  // local prefactors: those of setup_reflec_constants
  const double k_clw = (kliq / 0.93) * fipow((6.0 / pi) / cloud_params.density, 2);
  const double k_graup = (kice / 0.93) * fipow((6.0 / pi) / graupel_params.density, 2);
  const double k_ice = (kice / 0.93) * fipow((6.0 / pi) / 900.0, 2);

  for (int i = 1; i <= points; ++i) {
    dbz_tot_c(i) = ref_lim;
    dbz_g_c(i) = ref_lim;
    dbz_i_c(i) = ref_lim;
    dbz_r_c(i) = ref_lim;
    dbz_i2_c(i) = ref_lim;
    dbz_l_c(i) = ref_lim;
  }

  query_distributions(ixy_inner, cloud_params, qfields, cffields);
  query_distributions(ixy_inner, rain_params, qfields, cffields);
  if (!l_warm) {
    query_distributions(ixy_inner, ice_params, qfields, cffields);
    query_distributions(ixy_inner, snow_params, qfields, cffields);
    if (l_g) query_distributions(ixy_inner, graupel_params, qfields, cffields);
  }

  // the linear reflectivity of a species [mm6 m-3]
  const auto linear = [&](const int i, const hydro_params& s, const double prefactor, const int i_cf) {
    if (!(qfields(i, s.i_1m) > mr_lim)) return 0.0;
    const double arg2 = 1.0 + dist_mu(i, s.id) + s.p2;
    const double arg3 = 2.0 * s.d_x + dist_mu(i, s.id) + 1.0;
    return rho(i) * mm6m3 * prefactor * fipow(s.c_x, 2) *
           (dist_n0(i, s.id) * frpow(dist_lambda(i, s.id), arg2) / gammafunc(arg2)) / frpow(dist_lambda(i, s.id), arg3) *
           gammafunc(arg3) * cffields(i, i_cf);
  };
  for (int i = 1; i <= points; ++i) {
    double ze_i = 0.0, ze_i2 = 0.0, ze_g = 0.0;
    const double ze_l = linear(i, cloud_params, k_clw, mphys_switches::i_cfl);
    if (ze_l > ref_lim_lin) dbz_l_c(i) = 10.0 * std::log10(ze_l);
    const double ze_r = linear(i, rain_params, k_clw, mphys_switches::i_cfr);  // (kclw: the Fortran's, for the rain too)
    if (ze_r > ref_lim_lin) dbz_r_c(i) = 10.0 * std::log10(ze_r);
    if (!l_warm) {
      ze_i = linear(i, ice_params, k_ice, mphys_switches::i_cfi);
      if (ze_i > ref_lim_lin) dbz_i_c(i) = 10.0 * std::log10(ze_i);
      ze_i2 = linear(i, snow_params, k_ice, mphys_switches::i_cfs);
      if (ze_i2 > ref_lim_lin) dbz_i2_c(i) = 10.0 * std::log10(ze_i2);
      if (l_g) ze_g = linear(i, graupel_params, k_graup, mphys_switches::i_cfg);
      if (ze_g > ref_lim_lin) dbz_g_c(i) = 10.0 * std::log10(ze_g);
    }
    const double ze_tot = ze_g + ze_i + ze_i2 + ze_r + ze_l;
    if (ze_tot > ref_lim_lin) dbz_tot_c(i) = 10.0 * std::log10(ze_tot);
  }
}

}  // namespace lfric::physics::casim
