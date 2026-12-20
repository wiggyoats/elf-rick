// strat_aerosol_kernel_mod (kernel/strat_aerosol_kernel_mod.f90).
#include "interfaces/physics_schemes_interface/kernel/strat_aerosol.hpp"

#include "support/fortran.hpp"
#include "support/kcap.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"

namespace lfric::physics {

namespace strat_aerosol_config {
inline double sulphuric_strat_column = 0.0;  // aerosol_config_mod
}

void strat_aerosol_code(int32_t nlayers, double* sulphuric, const int32_t* trop_level, const double* exner,
                        int32_t /*ndf_wth*/, int32_t /*undf_wth*/, const int32_t* map_wth, int32_t /*ndf_2d*/,
                        int32_t /*undf_2d*/, const int32_t* map_2d, int32_t /*ndf_w3*/, int32_t /*undf_w3*/,
                        const int32_t* map_w3) {
  using planet_constants_mod::kappa;
  using planet_constants_mod::p_zero;
  const double gravity = planet_constants_mod::g;
  const int i_trop = trop_level[map_2d[0] - 1];
  const double sulphuric_mmr = strat_aerosol_config::sulphuric_strat_column * gravity /
                               (p_zero * frpow(exner[map_w3[0] + i_trop - 1 - 1], 1.0 / kappa));
  const int b = map_wth[0] - 1;  // Fortran sulphuric(map_wth(1)+k) is sulphuric[b + k]
  for (int k = 0; k <= i_trop - 1; ++k) sulphuric[b + k] = 0.0;
  for (int k = i_trop; k <= nlayers; ++k) sulphuric[b + k] = sulphuric_mmr;
}

namespace {

void run(kcap::Record& r, const kcap::Context& ctx) {
  planet_constants_mod::init(ctx.config);
  strat_aerosol_config::sulphuric_strat_column = ctx.config.get_real("aerosol", "sulphuric_strat_column");
  const int32_t ndf_wth = r.i4s("ndf_wtheta"), ndf_2d = r.i4s("ndf_ads1_trop_level"), ndf_w3 = r.i4s("ndf_w3");
  for (int32_t cell = r.i4s("kcap_loop_start"); cell <= r.i4s("kcap_loop_stop"); ++cell)
    strat_aerosol_code(r.i4s("nlayers_sulphuric"), r.r8("sulphuric_data"), r.i4("trop_level_data"), r.r8("exner_data"),
                       ndf_wth, r.i4s("undf_wtheta"), r.i4("map_wtheta") + std::size_t(cell - 1) * ndf_wth, ndf_2d,
                       r.i4s("undf_ads1_trop_level"), r.i4("map_ads1_trop_level") + std::size_t(cell - 1) * ndf_2d,
                       ndf_w3, r.i4s("undf_w3"), r.i4("map_w3") + std::size_t(cell - 1) * ndf_w3);
}

}  // namespace

LFRIC_KCAP_KERNEL("strat_aerosol", run);

}  // namespace lfric::physics
