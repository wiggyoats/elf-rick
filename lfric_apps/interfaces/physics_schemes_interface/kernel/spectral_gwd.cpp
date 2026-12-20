// spectral_gwd_kernel_mod: USSP spectral gravity-wave drag, ported from spectral_gwd_kernel_mod.f90
#include "interfaces/physics_schemes_interface/kernel/spectral_gwd.hpp"

#include <cmath>
#include <stdexcept>
#include <vector>

#include "support/column_chunks.hpp"
#include "support/fortran.hpp"
#include "support/kcap.hpp"
#include "science/physics_schemes/um/gw_ussp_mod.hpp"
#include "science/physics_schemes/um/modules/atm_fields_bounds_mod.hpp"
#include "science/physics_schemes/um/modules/g_wave_input_mod.hpp"
#include "science/physics_schemes/um/modules/gw_ussp_params_mod.hpp"
#include "science/physics_schemes/um/modules/level_heights_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/timestep_mod.hpp"

namespace lfric::physics {

namespace {
bool ussp_heating = false;  // spectral_gwd_config_mod
}

void spectral_gwd_code(int32_t nlayers, int32_t seg_len, double* du_spectral_gwd, double* dv_spectral_gwd,
                       double* dtemp_spectral_gwd, const double* u_in_w3, const double* v_in_w3,
                       const double* wetrho_in_w3, const double* exner_in_wth, const double* theta_in_wth,
                       const double* height_w3, const double* height_wth, const double* totalppn_2d,
                       const double* latitude, double* tau_east_spectral_gwd, double* tau_south_spectral_gwd,
                       double* tau_west_spectral_gwd, double* tau_north_spectral_gwd, int32_t ndf_w3,
                       int32_t /*undf_w3*/, const int32_t* map_w3, int32_t ndf_wth, int32_t /*undf_wth*/,
                       const int32_t* map_wth, int32_t ndf_2d, int32_t /*undf_2d*/, const int32_t* map_2d) {
  using planet_constants_mod::kappa;
  using planet_constants_mod::p_zero;
  using planet_constants_mod::planet_radius;
  const double timestep = timestep_mod::timestep;
  // Fortran 2-D map(ndf, seg_len): map(1, i)
  auto mw3 = [&](int i) { return map_w3[std::size_t(i - 1) * ndf_w3]; };
  auto mwth = [&](int i) { return map_wth[std::size_t(i - 1) * ndf_wth]; };
  auto m2d = [&](int i) { return map_2d[std::size_t(i - 1) * ndf_2d]; };

  const std::size_t n2 = std::size_t(seg_len), n3 = n2 * nlayers, nt = n2 * (nlayers + 1);
  // (seg_len,1,0:nlayers) and (seg_len,1,nlayers) arrays; index (i,k) -> (i-1) + (k-k0)*seg_len
  std::vector<double> p_theta_levels(nt), r_theta_levels(nt);
  std::vector<double> totalppn(n2), sin_theta_latitude(n2);
  std::vector<double> u_on_p(n3), v_on_p(n3), theta(n3), dtemp_on_t(n3), wetrho_rsq(n3), r_rho_levels(n3),
      du_on_p(n3), dv_on_p(n3);
  auto L = [&](int i, int k) { return std::size_t(i - 1) + std::size_t(k - 1) * seg_len; };   // k = 1..nlayers
  auto T = [&](int i, int k) { return std::size_t(i - 1) + std::size_t(k) * seg_len; };       // k = 0..nlayers

  const bool eon = tau_east_spectral_gwd != nullptr, son = tau_south_spectral_gwd != nullptr,
             won = tau_west_spectral_gwd != nullptr, non = tau_north_spectral_gwd != nullptr;
  std::vector<double> gwspec_eflux(eon ? n3 : 1), gwspec_sflux(son ? n3 : 1), gwspec_wflux(won ? n3 : 1),
      gwspec_nflux(non ? n3 : 1);
  double gwspec_ewacc[1] = {0.0}, gwspec_nsacc[1] = {0.0};

  for (int k = 1; k <= nlayers; ++k)
    for (int i = 1; i <= seg_len; ++i) {
      dtemp_on_t[L(i, k)] = 0.0;
      du_on_p[L(i, k)] = 0.0;
      dv_on_p[L(i, k)] = 0.0;
    }
  for (int i = 1; i <= seg_len; ++i) {
    for (int k = 0; k <= nlayers - 1; ++k)
      p_theta_levels[T(i, k)] = p_zero * frpow(exner_in_wth[mwth(i) + k - 1], 1.0 / kappa);
    p_theta_levels[T(i, nlayers)] = 0.0;
  }
  for (int i = 1; i <= seg_len; ++i) {
    r_theta_levels[T(i, 0)] = height_wth[mwth(i) + 0 - 1] + planet_radius;
    for (int k = 1; k <= nlayers; ++k) {
      r_theta_levels[T(i, k)] = height_wth[mwth(i) + k - 1] + planet_radius;
      u_on_p[L(i, k)] = u_in_w3[mw3(i) + k - 1 - 1];
      v_on_p[L(i, k)] = v_in_w3[mw3(i) + k - 1 - 1];
      theta[L(i, k)] = theta_in_wth[mwth(i) + k - 1];
      r_rho_levels[L(i, k)] = height_w3[mw3(i) + k - 1 - 1] + planet_radius;
      wetrho_rsq[L(i, k)] = wetrho_in_w3[mw3(i) + k - 1 - 1] * fipow(r_rho_levels[L(i, k)], 2);
    }
  }
  for (int i = 1; i <= seg_len; ++i) {
    totalppn[i - 1] = totalppn_2d[m2d(i) - 1];
    sin_theta_latitude[i - 1] = std::sin(latitude[m2d(i) - 1]);
  }

  gw_ussp(nlayers, 1, seg_len, 1, r_rho_levels.data(), r_theta_levels.data(), p_theta_levels.data(),
          sin_theta_latitude.data(), theta.data(), wetrho_rsq.data(), u_on_p.data(), v_on_p.data(), totalppn.data(),
          timestep, du_on_p.data(), dv_on_p.data(), dtemp_on_t.data(), ussp_heating, gwspec_eflux.data(),
          gwspec_sflux.data(), gwspec_wflux.data(), gwspec_nflux.data(), gwspec_ewacc, gwspec_nsacc, eon, false, son,
          won, false, non, false, false, false);

  for (int k = 1; k <= nlayers; ++k)
    for (int i = 1; i <= seg_len; ++i) {
      du_spectral_gwd[mw3(i) + k - 1 - 1] = du_on_p[L(i, k)];
      dv_spectral_gwd[mw3(i) + k - 1 - 1] = dv_on_p[L(i, k)];
      dtemp_spectral_gwd[mwth(i) + k - 1] = dtemp_on_t[L(i, k)];
    }
  for (int i = 1; i <= seg_len; ++i)
    dtemp_spectral_gwd[mwth(i) + 0 - 1] =
        dtemp_on_t[L(i, 1)] * exner_in_wth[mwth(i) + 0 - 1] / exner_in_wth[mwth(i) + 1 - 1];
  auto out = [&](double* tau, const std::vector<double>& f) {
    if (!tau) return;
    for (int k = 1; k <= nlayers; ++k)
      for (int i = 1; i <= seg_len; ++i) tau[mwth(i) + k - 1] = f[L(i, k)];
    for (int i = 1; i <= seg_len; ++i) tau[mwth(i) + 0 - 1] = f[L(i, 1)];
  };
  out(tau_east_spectral_gwd, gwspec_eflux);
  out(tau_south_spectral_gwd, gwspec_sflux);
  out(tau_west_spectral_gwd, gwspec_wflux);
  out(tau_north_spectral_gwd, gwspec_nflux);
}

namespace {

void run(kcap::Record& r, const kcap::Context& ctx) {
  const lfric::NamelistFile& nml = ctx.config;
  const int nlayers = r.i4s("nlayers_du_spectral_gwd"), seg_len = r.i4s("ncell_2d_no_halos");
  level_heights_mod::init(nml);  // eta_theta_levels of the extrusion (um_L85 / um_L70 / specified)
  // planet_constants_mod, timestep_mod, g_wave_input_mod and the &spectral_gwd switch
  planet_constants_mod::init(nml);
  planet_constants_mod::init_radius(nml);
  timestep_mod::init(nml);
  g_wave_input_mod::init(nml);
  ussp_heating = nml.get_logical("spectral_gwd", "ussp_heating");
  // um_sizes_init(ncells): row_length = ncells, rows = 1; halos 0
  atm_fields_bounds_mod::set_bounds_all(seg_len, 1, nlayers);
  atm_fields_bounds_mod::set_bounds_uv_s();
  auto tau = [&](const char* name) -> double* {
    return r.get(name).count() == 1 ? nullptr : r.r8(name);
  };
  // The columns are independent and gw_ussp keeps no shared state (it takes its horizontal extent from its
  // arguments), so chunks of columns run in parallel (support/column_chunks.hpp).
  const int ndf_w3 = r.i4s("ndf_w3"), ndf_wth = r.i4s("ndf_wtheta"), ndf_2d = r.i4s("ndf_ads1_totalppn");
  for_column_chunks("spectral_gwd_chunks", seg_len, [&](const int first, const int n) {
    spectral_gwd_code(nlayers, n, r.r8("du_spectral_gwd_data"), r.r8("dv_spectral_gwd_data"),
                      r.r8("dtemp_spectral_gwd_data"), r.r8("u_in_w3_data"), r.r8("v_in_w3_data"),
                      r.r8("wetrho_in_w3_data"), r.r8("exner_in_wth_data"), r.r8("theta_data"),
                      r.r8("height_w3_data"), r.r8("height_wth_data"), r.r8("totalppn_data"),
                      r.r8("latitude_w3_data"), tau("tau_east_spectral_gwd_data"), tau("tau_south_spectral_gwd_data"),
                      tau("tau_west_spectral_gwd_data"), tau("tau_north_spectral_gwd_data"), ndf_w3,
                      r.i4s("undf_w3"), r.i4("map_w3") + first * ndf_w3, ndf_wth, r.i4s("undf_wtheta"),
                      r.i4("map_wtheta") + first * ndf_wth, ndf_2d, r.i4s("undf_ads1_totalppn"),
                      r.i4("map_ads1_totalppn") + first * ndf_2d);
  });
}

}  // namespace

LFRIC_KCAP_KERNEL("spectral_gwd", run);

}  // namespace lfric::physics
