// casim_ice_act_kernel_mod: CASIM ice activation (Cooper relation for ice number).
#include "interfaces/physics_schemes_interface/kernel/casim_ice_act.hpp"

#include <cmath>

#include "support/fortran.hpp"
#include "support/kcap.hpp"
#include "science/physics_schemes/um/modules/water_constants_mod.hpp"

namespace lfric::physics {

void casim_ice_act_code(int32_t nlayers, const double* dms_conv, double* ni_mphys, const double* theta,
                        const double* exner, const double* rho, const double* cf_fro, int32_t ndf_wth,
                        int32_t undf_wth, const int32_t* map_wth) {
  using water_constants_mod::tm;
  constexpr double ni_tidy = 1.0e-6;
  constexpr double max_icenumber = 1.0e6;
  constexpr double cooper_a = 5.0;
  constexpr double cooper_b = -0.304;
  const int np = nlayers > 0 ? undf_wth / (nlayers + 1) : 0;
  for (int i = 1; i <= np; ++i) {
    const int base = map_wth[(i - 1) * ndf_wth];  // map_wth(1,i), 1-based
    for (int k = 1; k <= nlayers; ++k) {
      const int j = base + k - 1;  // 0-based dof for level k
      const double temperature = theta[j] * exner[j];
      if (temperature < tm && dms_conv[j] > 0.0 && ni_mphys[j] <= ni_tidy) {
        const double cooper_ice_number = cooper_a * std::exp(cooper_b * (temperature - tm)) / rho[j];
        ni_mphys[j] = fmin2(max_icenumber, cooper_ice_number) * cf_fro[j];
      }
    }
    // level-0 increment
    ni_mphys[base - 1] = ni_mphys[base];  // ni_mphys(map+0) = ni_mphys(map+1)
  }
}

namespace {

void run(kcap::Record& r, const kcap::Context& ctx) {
  // Two call sites: .1 uses the mci_init/ni_mphys fields, .2 the conv_frozen_* fields.
  const bool site2 = ctx.key == "casim_ice_act.2";
  const int32_t nlayers = site2 ? r.i4s("nlayers_conv_frozen_mmr") : r.i4s("nlayers_mci_init");
  const double* dms = site2 ? r.r8("conv_frozen_mmr_data") : r.r8("mci_init_data");
  double* ni = site2 ? r.r8("conv_frozen_number_data") : r.r8("ni_mphys_data");
  const double* ex = site2 ? r.r8("exner_in_wth_data") : r.r8("exner_wth_data");
  const double* rho = site2 ? r.r8("rho_in_wth_data") : r.r8("rho_wth_data");
  const double* cf = site2 ? r.r8("conv_frozen_fraction_data") : r.r8("cf_fro_data");
  casim_ice_act_code(nlayers, dms, ni, r.r8("theta_data"), ex, rho, cf,
                     r.i4s("ndf_wtheta"), r.i4s("undf_wtheta"), r.i4("map_wtheta"));
}

}  // namespace

LFRIC_KCAP_KERNEL("casim_ice_act", run);

}  // namespace lfric::physics
