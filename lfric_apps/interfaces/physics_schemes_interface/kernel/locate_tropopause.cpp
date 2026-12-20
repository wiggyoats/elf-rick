// locate_tropopause_kernel_mod (kernel/locate_tropopause_kernel_mod.f90).
#include "interfaces/physics_schemes_interface/kernel/locate_tropopause.hpp"

#include <vector>

#include "support/fortran.hpp"
#include "support/kcap.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"

namespace lfric::physics {

void locate_tropopause_code(int32_t nlayers, const double* theta, const double* exner_in_wth, const double* height_wth,
                            int32_t* trop_level, int32_t /*ndf_wth*/, int32_t /*undf_wth*/, const int32_t* map_wth,
                            int32_t /*ndf_2d*/, int32_t /*undf_2d*/, const int32_t* map_2d) {
  using planet_constants_mod::kappa;
  using planet_constants_mod::p_zero;
  constexpr double lapse_trop = 0.002, dz_trop = 2000.0, p_min_trop = 5000.0, p_max_trop = 50000.0;
  const int b = map_wth[0] - 1;  // Fortran x(map_wth(1)+k) is x[b + k]
  auto ex = [&](int k) { return exner_in_wth[b + k]; };
  auto ht = [&](int k) { return height_wth[b + k]; };
  const double exner_min = frpow(p_min_trop / p_zero, kappa);
  const double exner_max = frpow(p_max_trop / p_zero, kappa);
  int lapse_rate_trop_level = 0, cold_point_trop_level = 1;
  std::vector<double> t_wth(nlayers + 1), lapse_rate(nlayers + 1);
  t_wth[1] = theta[b + 1] * ex(1);
  for (int k = 2; k <= nlayers; ++k) {
    t_wth[k] = theta[b + k] * ex(k);
    lapse_rate[k] = (t_wth[k - 1] - t_wth[k]) / (ht(k) - ht(k - 1));
  }
  for (int k = 3; k <= nlayers - 1; ++k) {
    if (ex(k - 1) > exner_min && ex(k) < exner_max) {
      if (t_wth[k] < t_wth[cold_point_trop_level]) cold_point_trop_level = k;
      if (lapse_rate[k] < lapse_trop && lapse_rate[k - 1] > 0.0) {
        double lapse_rate_above = 0.0;
        for (int kk = k + 1; kk <= nlayers; ++kk) {
          const double dz = ht(kk) - ht(k);
          if (dz >= dz_trop || kk == nlayers) {
            lapse_rate_above = (t_wth[k] - t_wth[kk]) / dz;
            break;
          }
        }
        if (lapse_rate_above < lapse_trop) {
          lapse_rate_trop_level = k;
          break;
        }
      }
    }
  }
  trop_level[map_2d[0] - 1] = lapse_rate_trop_level > 0 ? lapse_rate_trop_level : cold_point_trop_level;
}

namespace {

void run(kcap::Record& r, const kcap::Context& ctx) {
  planet_constants_mod::init(ctx.config);
  const int32_t ndf_wth = r.i4s("ndf_wtheta"), ndf_2d = r.i4s("ndf_ads1_trop_level");
  for (int32_t cell = r.i4s("kcap_loop_start"); cell <= r.i4s("kcap_loop_stop"); ++cell)
    locate_tropopause_code(r.i4s("nlayers_theta"), r.r8("theta_data"), r.r8("exner_in_wth_data"),
                           r.r8("height_wth_data"), r.i4("trop_level_data"), ndf_wth, r.i4s("undf_wtheta"),
                           r.i4("map_wtheta") + std::size_t(cell - 1) * ndf_wth, ndf_2d,
                           r.i4s("undf_ads1_trop_level"), r.i4("map_ads1_trop_level") + std::size_t(cell - 1) * ndf_2d);
}

}  // namespace

LFRIC_KCAP_KERNEL("locate_tropopause", run);

}  // namespace lfric::physics
