// fsd_condensate_kernel_mod (lfric_atm), ported bit for bit.
#include "interfaces/physics_schemes_interface/kernel/fsd_condensate.hpp"

#include <algorithm>
#include <vector>

#include "support/fortran.hpp"
#include "support/column_chunks.hpp"
#include "support/kcap.hpp"
#include "science/physics_schemes/um/modules/cloud_config_mod.hpp"
#include "science/physics_schemes/um/modules/extrusion_config_mod.hpp"
#include "science/physics_schemes/um/modules/fsd_parameters_mod.hpp"
#include "science/physics_schemes/um/modules/rad_input_mod.hpp"

namespace lfric::physics {

void fsd_condensate_code(int32_t nlayers, double* sigma_mc_wth, double* f_arr_wth, const double* acf_wth,
                         const double* cff_wth, const double* cca_wth, const double* dz_wth, const double* delta,
                         int32_t, int32_t, const int32_t* map_wth, int32_t, int32_t, const int32_t* map_farr) {
  using namespace cloud_config_mod;
  using fsd_parameters_mod::f_cons;
  using fsd_parameters_mod::fsd_eff_lam;
  using extrusion_config_mod::planet_radius;
  using rad_input_mod::two_d_fsd_factor;

  constexpr double one_third = 1.0 / 3.0;
  constexpr double m_to_km = 0.001;

  // Fortran field(map(1) + k) is w[k] with w = field + map[0] - 1.
  const double* acf = acf_wth + map_wth[0] - 1;
  const double* cff = cff_wth + map_wth[0] - 1;
  const double* cca = cca_wth + map_wth[0] - 1;
  const double* dz = dz_wth + map_wth[0] - 1;
  const double* del = delta + map_wth[0] - 1;
  double* sigma = sigma_mc_wth + map_wth[0] - 1;
  double* farr = f_arr_wth + map_farr[0] - 1;

  std::vector<double> x_in_km(nlayers + 1);
  std::vector<double> f_arr(3 * (nlayers + 1));  // f_arr(n,k) = f_arr[(n-1) + 3*k]
  double conv_thick_part, cloud_scale, col_max_cca;

  if (use_fsd_eff_res) {
    for (int k = 1; k <= nlayers; ++k) x_in_km[k] = fsd_eff_lam * planet_radius * m_to_km;
  } else {
    for (int k = 1; k <= nlayers; ++k) x_in_km[k] = del[k] * m_to_km;
  }

  col_max_cca = cca[1];
  for (int k = 2; k <= nlayers; ++k) col_max_cca = fmax2(col_max_cca, cca[k]);

  for (int k = 1; k <= nlayers; ++k) {
    if (cca[k] > fsd_min_conv_frac) {
      conv_thick_part = fsd_conv_const * frpow(x_in_km[k], -0.12) * frpow(dz[k] * m_to_km, 0.07);
    } else if (cff[k] > 0.0 && col_max_cca < 0.02) {
      conv_thick_part = fsd_nonconv_ice_const * frpow(x_in_km[k], 0.002) * frpow(dz[k] * m_to_km, 0.12);
    } else {
      conv_thick_part = fsd_nonconv_liq_const * frpow(x_in_km[k], 0.002) * frpow(dz[k] * m_to_km, 0.12);
    }

    double* fa = &f_arr[3 * k];
    fa[0] = 0.12 * conv_thick_part;
    fa[1] = 0.23 * conv_thick_part;
    fa[2] = 0.05 * conv_thick_part;

    if (acf[k] < 1.0) {
      cloud_scale = acf[k] * x_in_km[k];
      sigma[k] = two_d_fsd_factor * (fa[1] - (fa[2] * acf[k])) * frpow(cloud_scale, one_third) *
                 frpow(frpow(f_cons[0] * cloud_scale, f_cons[1]) + 1.0, f_cons[2]);
    } else {
      sigma[k] = two_d_fsd_factor * fa[0] * frpow(x_in_km[k], one_third) *
                 frpow(frpow(f_cons[0] * x_in_km[k], f_cons[1]) + 1.0, f_cons[2]);
    }
  }

  for (int n = 1; n <= 3; ++n)
    for (int k = 1; k <= nlayers; ++k) farr[(n - 1) * (nlayers + 1) + k] = f_arr[(n - 1) + 3 * k];

  sigma[0] = sigma[1];
  for (int n = 1; n <= 3; ++n) farr[(n - 1) * (nlayers + 1) + 0] = farr[(n - 1) * (nlayers + 1) + 1];
}

namespace {

void run(kcap::Record& r, const kcap::Context& ctx) {
  cloud_config_mod::init_fsd(ctx.config);
  extrusion_config_mod::init_planet_radius(ctx.config);
  fsd_parameters_mod::init(ctx.config);
  rad_input_mod::init(ctx.config);

  const int32_t ndf_wth = r.i4s("ndf_wtheta"), ndf_farr = r.i4s("ndf_ads1_f_arr");
  // The cells are independent (each writes only its own column), so they run in parallel.
  host_parallel_for("fsd_condensate_cells", r.i4s("kcap_loop_start"), r.i4s("kcap_loop_stop") + 1, [&](const int32_t cell) {
    fsd_condensate_code(r.i4s("nlayers_sigma_ml"), r.r8("sigma_ml_data"), r.r8("f_arr_data"),
                        r.r8("area_fraction_data"), r.r8("frozen_fraction_data"), r.r8("cca_data"),
                        r.r8("dz_wth_data"), r.r8("delta_data"), ndf_wth, r.i4s("undf_wtheta"),
                        r.i4("map_wtheta") + (cell - 1) * ndf_wth, ndf_farr, r.i4s("undf_ads1_f_arr"),
                        r.i4("map_ads1_f_arr") + (cell - 1) * ndf_farr);
  });
}

}  // namespace

LFRIC_KCAP_KERNEL("fsd_condensate", run);

}  // namespace lfric::physics
