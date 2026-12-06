// set_n_source_coeff (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/set_n_source_coeff.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"

namespace lfric::physics {

// set_n_source_coeff (set_n_source_coeff.f90 lines 28-66)
int set_n_source_coeff(int isolir, lg l_ir_source_quad) {
  using rad_pcf::ip_solar;
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "SET_N_SOURCE_COEFF";
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  int set_n_source_coeff = uninit_value<int>();
  if ((isolir == ip_solar)) {
    set_n_source_coeff = 2;
  } else {
    if (l_ir_source_quad) {
      set_n_source_coeff = 2;
    } else {
      set_n_source_coeff = 1;
    }
  }
  return set_n_source_coeff;
}

}  // namespace lfric::physics
