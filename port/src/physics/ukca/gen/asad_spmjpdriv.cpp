// asad_spmjpdriv (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/asad_spmjpdriv.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/gen/asad_spimpmjp.hpp"

namespace lfric::physics::uk {

// asad_spmjpdriv (asad_spmjpdriv.f90 lines 117-288)
void asad_spmjpdriv(int ix, int jy, int nlev, int n_points) {
  using asad_mod::cdt;
  using asad_mod::f;
  using asad_mod::jpcspf;
  using asad_mod::ltrig;
  using asad_mod::ncsteps;
  using asad_mod::ncsteps_factor;
  using ukca_config_specification_mod::ukca_config;
  const int max_redo = 128;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ASAD_SPMJPDRIV";
  [[maybe_unused]] int exit_code = uninit_value<int>();
  [[maybe_unused]] int ncsteps_initial = uninit_value<int>();
  [[maybe_unused]] int iredo = uninit_value<int>();
  [[maybe_unused]] int js = uninit_value<int>();
  [[maybe_unused]] int iter = uninit_value<int>();
  [[maybe_unused]] int location = uninit_value<int>();
  [[maybe_unused]] int solver_iter = uninit_value<int>();
  [[maybe_unused]] int num_iter = uninit_value<int>();
  [[maybe_unused]] int jit = uninit_value<int>();
  [[maybe_unused]] int errcode = uninit_value<int>();
  static lg not_first_call = false;
  std::string cmessage;
  [[maybe_unused]] double cdt_initial = uninit_value<double>();
  [[maybe_unused]] A2<double> f_initial(1, n_points, 1, jpcspf);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  ncsteps_initial = ncsteps;
  cdt_initial = cdt;
  iredo = ncsteps_factor;
  for (int _i2 = 1; _i2 <= jpcspf; ++_i2)
    for (int _i1 = 1; _i1 <= n_points; ++_i1)
      f_initial(_i1, _i2) = f(_i1, (_i2 - (1) + (f.lb(2))));
  ltrig = false;
  if (ukca_config.l_ukca_asad_full) {
    location = 1;
  } else if (ukca_config.l_ukca_asad_columns) {
    location = (ix + ((((jy - 1)) * ukca_config.row_length)));
  } else {
    location = nlev;
  }
  num_iter = 0;
  iter = 1;
  { while ((iter <= iredo)) {
    asad_spimpmjp(exit_code, ix, jy, nlev, n_points, location, solver_iter);
    num_iter = (num_iter + solver_iter);
    if ((exit_code == 0)) {
      iter = (iter + 1);
    } else {
      throw std::runtime_error("asad_spmjpdriv: lines 200-258 not ported (not run in the BOMEX reference)");
    }
  } }
  if ((iredo > 2)) {
    throw std::runtime_error("asad_spmjpdriv: lines 264-265 not ported (not run in the BOMEX reference)");
  }
  if (ukca_config.l_ukca_debug_asad) {
    throw std::runtime_error("asad_spmjpdriv: lines 270-280 not ported (not run in the BOMEX reference)");
  }
  ncsteps = ncsteps_initial;
  cdt = cdt_initial;
  return;
}

}  // namespace lfric::physics::uk
