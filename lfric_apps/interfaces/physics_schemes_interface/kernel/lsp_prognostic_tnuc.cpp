// lsp_prognostic_tnuc_kernel_mod with lsp_prognostic_tnuc (large_scale_precipitation/lsp_prognostic_tnuc.f90),
// l_ukca_dust branch: dust number per m3 = (n_acc_ins + n_cor_ins) * p / (k_B T), and
// tnuc = thomo + (tnuc_max - thomo) * (atan(5 log10(nd / refdust)) / pi + 1/2). Level 0 is not written.
#include "interfaces/physics_schemes_interface/kernel/lsp_prognostic_tnuc.hpp"

#include <cmath>
#include <stdexcept>

#include "support/fortran.hpp"
#include "support/kcap.hpp"
#include "interfaces/socrates_interface/modules/science_chemistry_constants_mod.hpp"
#include "science/physics_schemes/um/modules/conversions_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_constants_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_ice_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"

namespace lfric::physics {

void lsp_prognostic_tnuc_code(int32_t nlayers, int32_t seg_len, const double* n_acc_ins, const double* n_cor_ins,
                              const double* theta_in_wth, const double* exner_in_wth, double* tnuc,
                              int32_t ndf_wth, int32_t /*undf_wth*/, const int32_t* map_wth) {
  using planet_constants_mod::kappa;
  using planet_constants_mod::p_zero;
  constexpr double boltzmann = science_chemistry_constants_mod::boltzmann;
  constexpr double pi = conversions_mod::pi;
  constexpr double thomo = mphys_ice_mod::thomo, tnuc_max = mphys_constants_mod::tnuc;
  constexpr double refdust = 758770.964;  // a default real, so double under -fdefault-real-8
  for (int i = 0; i < seg_len; ++i) {
    const int b = map_wth[std::size_t(i) * ndf_wth] - 1;  // Fortran map_wth(1,i) + k is [b + k]
    for (int k = 1; k <= nlayers; ++k) {
      const double p = p_zero * frpow(exner_in_wth[b + k], 1.0 / kappa);
      const double temp = theta_in_wth[b + k] * exner_in_wth[b + k];
      const double conc = p / (boltzmann * temp);
      const double nd = (n_acc_ins[b + k] + n_cor_ins[b + k]) * conc;
      tnuc[b + k] = nd > 0.0 ? thomo + (tnuc_max - thomo) * (std::atan(5.0 * std::log10(nd / refdust)) / pi + 0.5)
                             : thomo;
    }
  }
}

namespace {

void run(kcap::Record& r, const kcap::Context& ctx) {
  planet_constants_mod::init(ctx.config);
  if (ctx.config.get_logical("microphysics", "microphysics_casim", false))
    throw std::runtime_error("lsp_prognostic_tnuc: with CASIM (l_ukca_dust false) not ported");
  lsp_prognostic_tnuc_code(r.i4s("nlayers_n_acc_ins"), r.i4s("ncell_2d_no_halos"), r.r8("n_acc_ins_data"),
                           r.r8("n_cor_ins_data"), r.r8("theta_data"), r.r8("exner_in_wth_data"), r.r8("tnuc_data"),
                           r.i4s("ndf_wtheta"), r.i4s("undf_wtheta"), r.i4("map_wtheta"));
}

}  // namespace

LFRIC_KCAP_KERNEL("lsp_prognostic_tnuc", run);

}  // namespace lfric::physics
