// two_coeff_basic (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/two_coeff_basic.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/modules/diffusivity_factor.hpp"
#include "physics/socrates/modules/errormessagelength_mod.hpp"

namespace lfric::physics {

// two_coeff_basic (two_coeff_basic.f90 lines 29-221)
void two_coeff_basic(int& ierr, int n_profile, int i_layer_first, int i_layer_last, int i_2stream, double* asymmetry_p, double* omega_p, double* sum_p, double* diff_p, int nd_profile, int id_lt, int id_lb) {
  using rad_pcf::ip_2s_test;
  using rad_pcf::ip_coakley_chylek_1;
  using rad_pcf::ip_coakley_chylek_2;
  using rad_pcf::ip_discrete_ord;
  using rad_pcf::ip_eddington;
  using rad_pcf::ip_elsasser;
  using rad_pcf::ip_hemi_mean;
  using rad_pcf::ip_ifm;
  using rad_pcf::ip_krschg_flux;
  using rad_pcf::ip_meador_weaver;
  using rad_pcf::ip_pifm80;
  using rad_pcf::ip_pifm85;
  using rad_pcf::ip_zdk_flux;
  using diffusivity_factor::elsasser_factor;
  using errormessagelength_mod::errormessagelength;
  Fa<double, 2> asymmetry(asymmetry_p, 1, nd_profile, id_lt, id_lb);
  Fa<double, 2> omega(omega_p, 1, nd_profile, id_lt, id_lb);
  Fa<double, 2> sum(sum_p, 1, nd_profile, id_lt, id_lb);
  Fa<double, 2> diff(diff_p, 1, nd_profile, id_lt, id_lb);
  constexpr double root_3 = 1.7320508075688772e+00;
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "TWO_COEFF_BASIC";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  std::string cmessage(errormessagelength, ' ');
  if ((i_2stream == ip_eddington)) {
    throw std::runtime_error("two_coeff_basic: lines 111-117 not ported (not run in the reference cases)");
  } else if ((i_2stream == ip_elsasser)) {
    { const int _e1 = i_layer_last;
    for (i = i_layer_first; i <= _e1; ++i) {
      { const int _e2 = n_profile;
      for (l = 1; l <= _e2; ++l) {
        sum(l, i) = (elsasser_factor - ((1.5e+00 * omega(l, i)) * asymmetry(l, i)));
        diff(l, i) = (elsasser_factor * ((1.0e+00 - omega(l, i))));
      } }
    } }
  } else if ((i_2stream == ip_discrete_ord)) {
    throw std::runtime_error("two_coeff_basic: lines 129-135 not ported (not run in the reference cases)");
  } else if ((i_2stream == ip_pifm85)) {
    throw std::runtime_error("two_coeff_basic: lines 138-144 not ported (not run in the reference cases)");
  } else if ((i_2stream == ip_2s_test)) {
    throw std::runtime_error("two_coeff_basic: lines 147-153 not ported (not run in the reference cases)");
  } else if ((i_2stream == ip_hemi_mean)) {
    throw std::runtime_error("two_coeff_basic: lines 156-162 not ported (not run in the reference cases)");
  } else if ((i_2stream == ip_pifm80)) {
    { const int _e3 = i_layer_last;
    for (i = i_layer_first; i <= _e3; ++i) {
      { const int _e4 = n_profile;
      for (l = 1; l <= _e4; ++l) {
        sum(l, i) = ((2.0e+00 - ((1.5e+00 * omega(l, i)) * asymmetry(l, i))) - (0.5e+00 * omega(l, i)));
        diff(l, i) = (2.0e+00 * ((1.0e+00 - omega(l, i))));
      } }
    } }
  } else if ((i_2stream == ip_ifm)) {
    throw std::runtime_error("two_coeff_basic: lines 175-178 not ported (not run in the reference cases)");
  } else if ((i_2stream == ip_zdk_flux)) {
    throw std::runtime_error("two_coeff_basic: lines 181-184 not ported (not run in the reference cases)");
  } else if ((i_2stream == ip_krschg_flux)) {
    throw std::runtime_error("two_coeff_basic: lines 187-190 not ported (not run in the reference cases)");
  } else if ((i_2stream == ip_coakley_chylek_1)) {
    throw std::runtime_error("two_coeff_basic: lines 193-196 not ported (not run in the reference cases)");
  } else if ((i_2stream == ip_coakley_chylek_2)) {
    throw std::runtime_error("two_coeff_basic: lines 199-202 not ported (not run in the reference cases)");
  } else if ((i_2stream == ip_meador_weaver)) {
    throw std::runtime_error("two_coeff_basic: lines 205-208 not ported (not run in the reference cases)");
  } else {
    throw std::runtime_error("two_coeff_basic: lines 211-214 not ported (not run in the reference cases)");
  }
}

}  // namespace lfric::physics
