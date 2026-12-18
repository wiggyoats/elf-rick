// fastjx_set_aer (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/fastjx_set_aer.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/um/modules/umprintmgr.hpp"
#include "physics/ukca/modules/fastjx_data.hpp"

namespace lfric::physics::uk {

// fastjx_set_aer (fastjx_set_aer.f90 lines 80-146)
void fastjx_set_aer(int* error_code_ptr, std::string* error_message_p, std::string* error_routine_p) {
  using umprintmgr::printstatus;
  using umprintmgr::prstatus_oper;
  using fastjx_data::mx;
  using fastjx_data::miedx;
  using fastjx_data::naa;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "FASTJX_SET_AER";
  std::string cmessage;
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = mx;
  for (i = 1; i <= _e1; ++i) {
    miedx(i) = 0;
  } }
  miedx(1) = 9;
  miedx(2) = 13;
  miedx(3) = 16;
  { const int _e2 = mx;
  for (i = 1; i <= _e2; ++i) {
    if ((printstatus >= prstatus_oper)) {
      throw std::runtime_error("fastjx_set_aer: lines 127-128 not ported (not run in the BOMEX reference)");
    }
    if (((miedx(i) > naa) || (miedx(i) <= 0))) {
      throw std::runtime_error("fastjx_set_aer: lines 132-139 not ported (not run in the BOMEX reference)");
    }
  } }
  return;
}

}  // namespace lfric::physics::uk
