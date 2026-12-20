// ukca_radaer_lut_in (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "ukca/gen/ukca_radaer_lut_in.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "ukca/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/umprintmgr.hpp"
#include "ukca/gen/vectlib_mod.hpp"

namespace lfric::physics::uk {

// ukca_radaer_get_lut_index_scalar (ukca_radaer_lut_in.f90 lines 83-104)
void ukca_radaer_get_lut_index_scalar(int nni, double im_m, double ni_min, double ni_max, double ni_c, int& ni_ind, double* ni_c_power_p) {
  [[maybe_unused]] A1<double> im_m_array(1, 1);
  [[maybe_unused]] A1<int> ni_ind_array(1, 1);
  throw std::runtime_error("ukca_radaer_get_lut_index_scalar: lines 98-103 not ported (not run in the BOMEX reference)");
}

// ukca_radaer_get_lut_index_array (ukca_radaer_lut_in.f90 lines 106-193)
void ukca_radaer_get_lut_index_array(int nni, double* im_m_p, double ni_min, double ni_max, double ni_c, int* ni_ind_p, int length, double* ni_c_power_p) {
  using umprintmgr::newline;
  V1<double> im_m{im_m_p, 1};
  V1<int> ni_ind{ni_ind_p, 1};
  const double min_ni_c = 0.001;
  const double max_ni_c = 5.0;
  const double inv_ln_10 = (1.0 / std::log(10.0));
  const std::string routinename = "UKCA_RADAER_GET_LUT_INDEX_ARRAY";
  [[maybe_unused]] double a = uninit_value<double>();
  [[maybe_unused]] double b = uninit_value<double>();
  [[maybe_unused]] double incr_ni = uninit_value<double>();
  [[maybe_unused]] double ni_c_power_local = uninit_value<double>();
  [[maybe_unused]] A1<double> logs_array_in(1, length);
  [[maybe_unused]] A1<double> logs_array_out(1, length);
  [[maybe_unused]] int icode = uninit_value<int>();
  std::string cmessage;
  icode = 0;
  if ((ni_c > max_ni_c)) {
    icode = 1;
    cmessage = (std::string((std::string("UKCA RADAER Look-up table") + std::string(newline))) + std::string("NI_C exceeds upper limit"));
    return;
  }
  if ((ni_c > min_ni_c)) {
    if ((ni_c_power_p != nullptr)) {
      ni_c_power_local = (*ni_c_power_p);
    } else {
      ni_c_power_local = frpow(10.0, ni_c);
    }
    a = (ni_max / (((ni_c_power_local) - 1.0)));
    b = (static_cast<double>(nni) / ni_c);
    for (int _i1 = 1; _i1 <= length; ++_i1)
      logs_array_in(_i1) = (((im_m(_i1) / a)) + 1.0);
    log_v(length, ptr(logs_array_in), ptr(logs_array_out));
    for (int _i3 = 1; _i3 <= length; ++_i3)  // hand
      ni_ind(_i3) = fnint(((b * logs_array_out(_i3)) * inv_ln_10)) + 1;
  } else {
    incr_ni = (((ni_max - ni_min)) / static_cast<double>((nni - 1)));
    for (int _i3 = 1; _i3 <= length; ++_i3)  // hand
      ni_ind(_i3) = fnint(((im_m(_i3) - ni_min) / incr_ni)) + 1;
  }
  for (int _i4 = 1; _i4 <= length; ++_i4)
    ni_ind(_i4) = std::min<int>(nni, std::max<int>(1, ni_ind(_i4)));
  if ((icode != 0)) {
    throw std::runtime_error("ukca_radaer_get_lut_index_array: lines 187-187 not ported (not run in the BOMEX reference)");
  }
  return;
}

}  // namespace lfric::physics::uk
