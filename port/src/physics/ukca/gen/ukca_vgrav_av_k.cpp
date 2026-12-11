// ukca_vgrav_av_k (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_vgrav_av_k.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"

namespace lfric::physics::uk {

// ukca_vgrav_av_k (ukca_vgrav_av_k.f90 lines 50-139)
void ukca_vgrav_av_k(int nbox, int k, double* dp_p, double sigma, double* dvisc_p, double* mfpa_p, double* rhop_p, double* vgrav_av_p) {
  const auto& gg = planet_constants_mod::g;
  V1<double> dp{dp_p, 1};
  V1<double> dvisc{dvisc_p, 1};
  V1<double> mfpa{mfpa_p, 1};
  V1<double> rhop{rhop_p, 1};
  V1<double> vgrav_av{vgrav_av_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_VGRAV_AV_K";
  [[maybe_unused]] A1<double> kng(1, nbox);
  [[maybe_unused]] A1<double> pref(1, nbox);
  [[maybe_unused]] double lnsqsg = uninit_value<double>();
  [[maybe_unused]] double term1 = uninit_value<double>();
  [[maybe_unused]] double term2 = uninit_value<double>();
  [[maybe_unused]] double term3 = uninit_value<double>();
  [[maybe_unused]] double term4 = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  lnsqsg = (std::log(sigma) * std::log(sigma));
  term1 = ((((4.0 * static_cast<double>(k)) + 4.0)) / 2.0);
  term2 = ((((2.0 * static_cast<double>(k)) + 1.0)) / 2.0);
  term3 = std::exp((term1 * lnsqsg));
  term4 = (1.246 * std::exp((term2 * lnsqsg)));
  for (int _i1 = 1; _i1 <= nbox; ++_i1)
    kng(_i1) = ((2.0 * mfpa(_i1)) / dp(_i1));
  for (int _i2 = 1; _i2 <= nbox; ++_i2)
    pref(_i2) = ((((rhop(_i2) * dp(_i2)) * dp(_i2)) * gg) / ((18.0 * dvisc(_i2))));
  for (int _i3 = 1; _i3 <= nbox; ++_i3)
    vgrav_av(_i3) = (pref(_i3) * ((term3 + (term4 * kng(_i3)))));
  return;
}

}  // namespace lfric::physics::uk
