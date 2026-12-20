// mix_ipert_mod-6a (UM convection), ported from the preprocessed Fortran; draft by f2c.py
#include "science/physics_schemes/um/mix_ipert_mod-6a.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/fortran.hpp"
#include "support/farray.hpp"
#include "support/f2c_rt.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/wtrac_conv_mod.hpp"

namespace lfric::physics {

// mix_ipert_6a (mix_ipert_mod-6a.f90 lines 45-224)
void mix_ipert_6a(int npnts, int nlev, int nbl, int n_wtrac, int* ntml_p, double* p_layer_boundaries_p, double* exner_layer_centres_p, double* dthbydt_p, double* dqbydt_p, void* wtrac_e_p, double* flx_init_p, double* thpert_p, double* qpert_p, void* wtrac_p_p) {
  using wtrac_conv_mod::l_wtrac_conv;
  V1<int> ntml{ntml_p, 1};
  V2<double> p_layer_boundaries{p_layer_boundaries_p, 1, (npnts), 0};
  V2<double> exner_layer_centres{exner_layer_centres_p, 1, (npnts), 0};
  V2<double> dthbydt{dthbydt_p, 1, (npnts), 1};
  V2<double> dqbydt{dqbydt_p, 1, (npnts), 1};
  V1<double> flx_init{flx_init_p, 1};
  V1<double> thpert{thpert_p, 1};
  V1<double> qpert{qpert_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "MIX_IPERT_6A";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int i_wt = uninit_value<int>();
  [[maybe_unused]] A1<double> delpsum(1, npnts);
  [[maybe_unused]] A2<double> delpk(1, npnts, 1, nbl);
  [[maybe_unused]] A1<double> delpexsum(1, npnts);
  [[maybe_unused]] A1<double> dthbydt_exdp(1, npnts);
  [[maybe_unused]] A1<double> dqbydt_dp(1, npnts);
  [[maybe_unused]] A2<double> dqbydt_dp_wtrac;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = npnts;
  for (i = 1; i <= _e1; ++i) {
    delpk(i, 1) = (p_layer_boundaries(i, 0) - p_layer_boundaries(i, 1));
    delpsum(i) = delpk(i, 1);
    delpexsum(i) = (delpk(i, 1) * exner_layer_centres(i, 1));
  } }
  { const int _e2 = nbl;
  for (k = 2; k <= _e2; ++k) {
    { const int _e3 = npnts;
    for (i = 1; i <= _e3; ++i) {
      if ((k <= ntml(i))) {
        delpk(i, k) = (p_layer_boundaries(i, (k - 1)) - p_layer_boundaries(i, k));
        delpsum(i) = (delpsum(i) + delpk(i, k));
        delpexsum(i) = (delpexsum(i) + (delpk(i, k) * exner_layer_centres(i, k)));
      }
    } }
  } }
  { const int _e4 = npnts;
  for (i = 1; i <= _e4; ++i) {
    dthbydt_exdp(i) = (-((flx_init(i) * thpert(i)) * exner_layer_centres(i, ntml(i))));
    dqbydt_dp(i) = (-(flx_init(i) * qpert(i)));
  } }
  if (l_wtrac_conv) {
    throw std::runtime_error("mix_ipert_6a: lines 184-189 not ported (not run in the BOMEX reference)");
  }
  { const int _e5 = nbl;
  for (k = 1; k <= _e5; ++k) {
    { const int _e6 = npnts;
    for (i = 1; i <= _e6; ++i) {
      if ((k <= ntml(i))) {
        dthbydt(i, k) = (dthbydt(i, k) + (dthbydt_exdp(i) / delpexsum(i)));
        dqbydt(i, k) = (dqbydt(i, k) + (dqbydt_dp(i) / delpsum(i)));
      }
    } }
  } }
  if (l_wtrac_conv) {
    throw std::runtime_error("mix_ipert_6a: lines 208-218 not ported (not run in the BOMEX reference)");
  }
  return;
}

}  // namespace lfric::physics
