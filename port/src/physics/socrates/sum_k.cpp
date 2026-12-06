// sum_k (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/sum_k.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/modules/errormessagelength_mod.hpp"

namespace lfric::physics {

// sum_k (sum_k.f90 lines 29-116)
void sum_k(int& ierr, int n_profile, int n_layer, int n_abs_esft, double* k_abs_layer_p, double* w_abs_esft_p, int n_add_esft, double* k_add_layer_p, double* w_add_esft_p, int nd_profile, int nd_layer, int nd_k_term, int nd_k_term_add) {
  using rad_pcf::i_err_fatal;
  using errormessagelength_mod::errormessagelength;
  Fa<double, 3> k_abs_layer(k_abs_layer_p, 1, nd_profile, 1, nd_layer, 1, nd_k_term);
  Fa<double, 1> w_abs_esft(w_abs_esft_p, 1, nd_k_term);
  Fa<double, 3> k_add_layer(k_add_layer_p, 1, nd_profile, 1, nd_layer, 1, nd_k_term_add);
  Fa<double, 1> w_add_esft(w_add_esft_p, 1, nd_k_term_add);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "SUM_K";
  static double eps = 1.0e-08;
  [[maybe_unused]] lg l_weights_match = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  std::string cmessage(errormessagelength, ' ');
  l_weights_match = false;
  if ((n_abs_esft == n_add_esft)) {
    if ([&]() { const auto _v8 = fview(w_abs_esft.sec<1>(RG(1, n_abs_esft, 1))); const auto _v9 = fview(w_add_esft.sec<1>(RG(1, n_add_esft, 1))); const auto _v10 = fview(w_abs_esft.sec<1>(RG(1, n_abs_esft, 1))); bool _acc = true; for (int _i1 = 1; _i1 <= _v8.ext[0]; ++_i1) { if (!((std::abs((_v8.at(_i1) - _v9.at(_i1))) < (eps * _v10.at(_i1))))) _acc = false; } return _acc; }()) {
      {
        const auto _l20 = fview(k_abs_layer.sec<3>(RG(1, n_profile, 1), RG(1, n_layer, 1), RG(1, n_abs_esft, 1)));
        const auto _v18 = fview(k_abs_layer.sec<3>(RG(1, n_profile, 1), RG(1, n_layer, 1), RG(1, n_abs_esft, 1)));
        const auto _v19 = fview(k_add_layer.sec<3>(RG(1, n_profile, 1), RG(1, n_layer, 1), RG(1, n_add_esft, 1)));
        for (int _i13 = 1; _i13 <= _l20.ext[2]; ++_i13)
          for (int _i12 = 1; _i12 <= _l20.ext[1]; ++_i12)
            for (int _i11 = 1; _i11 <= _l20.ext[0]; ++_i11)
              _l20.at(_i11, _i12, _i13) = (_v18.at(_i11, _i12, _i13) + _v19.at(_i11, _i12, _i13));
      }
      l_weights_match = true;
    }
  }
  if ((!l_weights_match)) {
    cmessage = "*** Error: k-distributions do not have identical weights.";
    ierr = i_err_fatal;
    throw std::runtime_error("sum_k: error exit (ereport): " + ftrim(cmessage));
  }
}

}  // namespace lfric::physics
