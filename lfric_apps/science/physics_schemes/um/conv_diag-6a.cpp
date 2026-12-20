// conv_diag_6a (UM convection/conv_diag-6a.f90), ported for l_extra_call = false and l_jules_flux = true.
#include "science/physics_schemes/um/conv_diag-6a.hpp"

#include <stdexcept>

#include "support/fortran.hpp"
#include "science/physics_schemes/um/conv_diag_comp-6a.hpp"
#include "science/physics_schemes/um/modules/bl_option_mod.hpp"
#include "science/physics_schemes/um/modules/cv_run_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"

namespace lfric::physics {

void conv_diag_6a(int n, int bl_levels, V3<double> p, V3<double> P_theta_lev, V3<double> exner_rho,
                  V3<double> rho_theta, V3<double> z_full, V3<double> z_half, V3<double> r_theta_levels,
                  V3<double> qcf, V3<double> qcl, V3<double> cloud_fraction, V2<double> pstar, V3<double> q,
                  V3<double> theta, V3<double> exner_theta_levels, V1<double> frac_land, V3<double> w_copy,
                  V1<double> fb_surf, V1<double> ustar, V1<double> zh, V1<double> zhpar, V1<double> dzh,
                  V1<double> qcl_inv_top, V1<double> z_lcl, V1<double> z_lcl_uv, V1<double> delthvu, V1<double> ql_ad,
                  V1<int> ntml, V1<int> ntpar, V1<int> nlcl, V1<int> cumulus, V1<int> l_shallow,
                  V1<int> l_congestus, V1<int> l_congestus2, V1<int> conv_type, V1<double> cin, V1<double> cape,
                  V1<double> entrain_coef, V1<double> qsat_lcl) {
  using namespace bl_option_mod;
  using planet_constants_mod::c_virtual;
  using planet_constants_mod::g;
  if (!cv_run_mod::l_jules_flux) throw std::runtime_error("conv_diag_6a: l_jules_flux false not ported");
  // l_progn_tnuc: tnuc_nlcl is set by the caller (bl_exp) from nlcl
  if (cv_run_mod::cnv_cold_pools > 0) throw std::runtime_error("conv_diag_6a: cold pools not ported");
  const int rows = 1;

  // 2-D views of the (row_length) arrays as (row_length, rows)
  auto v2i = [&](V1<int> a) { return V2<int>{a.p, a.lo, n, 1}; };
  auto v2d = [&](V1<double> a) { return V2<double>{a.p, a.lo, n, 1}; };

  A1<double> tv1_sd(1, n), bl_vscale2(1, n), frac_land_c(1, n);
  A1<int> index_i(1, n), index_j(1, n);

  for (int i = 1; i <= n; ++i) {
    cumulus(i) = 0;
    l_shallow(i) = 0;
    l_congestus(i) = 0;
    l_congestus2(i) = 0;
    conv_type(i) = 0;
    ntml(i) = 1;
    nlcl(i) = 1;
    ntpar(i) = 1;
    delthvu(i) = zero;
    ql_ad(i) = zero;
    cape(i) = zero;
    cin(i) = zero;
    z_lcl(i) = zero;
    zhpar(i) = zero;
    dzh(i) = cv_run_mod::rmdi;
    qcl_inv_top(i) = zero;
    z_lcl_uv(i) = z_full(i, 1, nlcl(i));
    entrain_coef(i) = -99.0;
  }

  // l_jules_flux
  {
    int ii = 0;
    for (int i = 1; i <= n; ++i) {
      if (fb_surf(i) > zero) {
        ii = ii + 1;
        const double w_m = frpow(0.25 * zh(i) * fb_surf(i) + ustar(i) * ustar(i) * ustar(i), one_third);
        tv1_sd(ii) = theta(i, 1, 1) * (one + c_virtual * q(i, 1, 1) - qcl(i, 1, 1) - qcf(i, 1, 1)) *
                     (1.93 * fb_surf(i) / (w_m * g));
        bl_vscale2(ii) = fmax2(0.01, 2.5 * 2.52 * w_m * w_m);
      }
    }
  }

  int nunstable = 0;
  for (int i = 1; i <= n; ++i) {
    if (fb_surf(i) > zero) {
      nunstable = nunstable + 1;
      index_i(nunstable) = i;
      index_j(nunstable) = 1;
    }
  }

  if (nunstable > 0) {
    for (int ii = 1; ii <= nunstable; ++ii) frac_land_c(ii) = frac_land(index_i(ii));
    conv_diag_comp_6a(n, rows, bl_levels, nunstable, index_i, index_j, p, P_theta_lev, exner_rho, rho_theta, z_full,
                      z_half, r_theta_levels, qcf, qcl, cloud_fraction, pstar, q, theta, exner_theta_levels,
                      frac_land_c, w_copy, tv1_sd, bl_vscale2, v2i(ntml), v2i(ntpar), v2i(nlcl), v2i(cumulus),
                      v2i(l_shallow), v2i(l_congestus), v2i(l_congestus2), v2i(conv_type), v2d(zh), v2d(zhpar),
                      v2d(dzh), v2d(qcl_inv_top), v2d(z_lcl), v2d(z_lcl_uv), v2d(delthvu), v2d(ql_ad), v2d(cin),
                      v2d(cape), v2d(entrain_coef), v2d(qsat_lcl));
  } else {
    for (int i = 1; i <= n; ++i) zh(i) = z_half(i, 1, 2);
  }
}

}  // namespace lfric::physics
