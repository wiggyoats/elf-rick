// check_bad_values (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/check_bad_values.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"

namespace lfric::physics::cm {

// check_bad_values_3d (check_bad_values.f90 lines 34-128)
void check_bad_values_3d(int* lb_p, int* ub_p, double* field_p, std::string where_string, std::string field_name, float* field_min_p, float* field_max_p, lg* l_half_p, lg* l_init_p) {
  using comorph_constants_mod::nx_full;
  using comorph_constants_mod::ny_full;
  V1<int> lb{lb_p, 1};
  V1<int> ub{ub_p, 1};
  V3<double> field{field_p, lb(1), (ub(1)) - (lb(1)) + 1, lb(2), (ub(2)) - (lb(2)) + 1, lb(3), (ub(3)) - (lb(3)) + 1};
  [[maybe_unused]] A1<float> field_cmpr(1, (nx_full * ny_full));
  cmpr_type cmpr;
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int k_top = uninit_value<int>();
  [[maybe_unused]] int ic = uninit_value<int>();
  throw std::runtime_error("check_bad_values_3d: lines 84-127 not ported (not run in the BOMEX reference)");
}

// check_bad_values_cmpr (check_bad_values.f90 lines 134-214)
void check_bad_values_cmpr(cmpr_type& cmpr, int k, float* field_p, std::string where_string, std::string field_name, float* field_min_p, float* field_max_p, int* i_check_bad_p) {
  V1<float> field{field_p, 1};
  [[maybe_unused]] A1<lg> l_bad(1, cmpr.n_points);
  [[maybe_unused]] float min_val = uninit_value<float>();
  [[maybe_unused]] float max_val = uninit_value<float>();
  [[maybe_unused]] int i_check_bad_use = uninit_value<int>();
  [[maybe_unused]] int ic = uninit_value<int>();
  throw std::runtime_error("check_bad_values_cmpr: lines 181-213 not ported (not run in the BOMEX reference)");
}

}  // namespace lfric::physics::cm
