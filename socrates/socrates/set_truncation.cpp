// set_truncation (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/set_truncation.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/modules/errormessagelength_mod.hpp"

namespace lfric::physics {

// set_truncation (set_truncation.f90 lines 32-204)
void set_truncation(int& ierr, int i_truncation, int ls_global_trunc, int& ls_max_order, int* ls_local_trunc_p, int ms_min, int ms_max, int* ms_trunc_p, int* ia_sph_mm_p, int& n_order_phase, int nd_max_order) {
  using rad_pcf::i_err_fatal;
  using rad_pcf::ip_trunc_adaptive;
  using rad_pcf::ip_trunc_azim_sym;
  using rad_pcf::ip_trunc_rhombohedral;
  using rad_pcf::ip_trunc_triangular;
  using errormessagelength_mod::errormessagelength;
  Fa<int, 1> ls_local_trunc(ls_local_trunc_p, 0, nd_max_order);
  Fa<int, 1> ms_trunc(ms_trunc_p, 0, nd_max_order);
  Fa<int, 1> ia_sph_mm(ia_sph_mm_p, 0, nd_max_order);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "SET_TRUNCATION";
  [[maybe_unused]] int ls = uninit_value<int>();
  [[maybe_unused]] int ms = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  std::string cmessage(errormessagelength, ' ');
  if ((((i_truncation == ip_trunc_azim_sym)) && ((ms_max > 0)))) {
    cmessage = (std::string("*** Error: An azimuthally symmetric truncation is not ") + std::string("appropriate if MS_MAX > 0."));
    ierr = i_err_fatal;
    throw std::runtime_error("set_truncation: error exit (ereport): " + ftrim(cmessage));
  }
  if ((((i_truncation == ip_trunc_triangular)) || ((i_truncation == ip_trunc_adaptive)))) {
    ls_max_order = (ls_global_trunc + 1);
    ms_trunc(ms_min) = ms_min;
    { const int _e1 = ls_max_order;
    for (ls = (ms_min + 1); ls <= _e1; ++ls) {
      ms_trunc(ls) = std::min<int>(std::min<int>(ms_max, ls), ls_global_trunc);
    } }
    ia_sph_mm(ms_min) = 1;
    { const int _e2 = ms_max;
    for (ms = (ms_min + 1); ms <= _e2; ++ms) {
      ia_sph_mm(ms) = (((ia_sph_mm((ms - 1)) + ls_global_trunc) + 4) - ms);
    } }
    { const int _e3 = ms_max;
    for (ms = ms_min; ms <= _e3; ++ms) {
      ls_local_trunc(ms) = (ls_global_trunc + (ms % 2));
    } }
  } else if ((i_truncation == ip_trunc_rhombohedral)) {
    ls_max_order = (ls_global_trunc + (ms_min % 2));
    ms_trunc(ms_min) = ms_min;
    { const int _e4 = ls_max_order;
    for (ls = (ms_min + 1); ls <= _e4; ++ls) {
      ms_trunc(ls) = std::min<int>(ms_max, std::min<int>(((ls_max_order - ls) + ms_min), ls));
    } }
    ia_sph_mm(ms_min) = 1;
    { const int _e5 = ms_max;
    for (ms = (ms_min + 1); ms <= _e5; ++ms) {
      ia_sph_mm(ms) = (((((ia_sph_mm((ms - 1)) + ls_global_trunc) + 4) + ms_min) - (2 * ms)) + 1);
    } }
    { const int _e6 = ms_max;
    for (ms = ms_min; ms <= _e6; ++ms) {
      ls_local_trunc(ms) = ((ls_global_trunc + (ms_min % 2)) - ((ms - ms_min)));
    } }
  } else if ((i_truncation == ip_trunc_azim_sym)) {
    ls_max_order = ls_global_trunc;
    ms_trunc(0) = 0;
    ia_sph_mm(0) = 1;
    { const int _e7 = ls_max_order;
    for (ls = 1; ls <= _e7; ++ls) {
      ms_trunc(ls) = 0;
    } }
    ls_local_trunc(0) = ls_global_trunc;
  } else {
    cmessage = "***Error: An illegal truncation has been requested.";
    ierr = i_err_fatal;
    throw std::runtime_error("set_truncation: error exit (ereport): " + ftrim(cmessage));
  }
  n_order_phase = 1;
  { const int _e8 = ms_max;
  for (ms = ms_min; ms <= _e8; ++ms) {
    n_order_phase = std::max<int>(n_order_phase, ls_local_trunc(ms));
  } }
}

}  // namespace lfric::physics
