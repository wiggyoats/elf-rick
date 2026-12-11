// asad_chem_flux_diags (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/asad_chem_flux_diags.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"

namespace lfric::physics::uk {

// asad_output_tracer (asad_chem_flux_diags.f90 lines 2283-2351)
void asad_output_tracer(int row_length, int rows, int model_levels, int n_chem_tracers, double* all_tracers_p, int& ierr) {
  V4<double> all_tracers{all_tracers_p, 1, (row_length), 1, (rows), 1, (model_levels), 1, (n_chem_tracers)};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ASAD_OUTPUT_TRACER";
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int m = uninit_value<int>();
  static lg firstcall = true;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  throw std::runtime_error("asad_output_tracer: lines 2310-2350 not ported (not run in the BOMEX reference)");
}

}  // namespace lfric::physics::uk
