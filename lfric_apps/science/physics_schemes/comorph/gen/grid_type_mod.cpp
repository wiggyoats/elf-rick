// grid_type_mod (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/grid_type_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/grid_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/compress.hpp"

namespace lfric::physics::cm {

// grid_nullify (grid_type_mod.f90 lines 88-100)
void grid_nullify(grid_type& grid) {
  grid.height_full = decltype(grid.height_full){};
  grid.height_half = decltype(grid.height_half){};
  grid.r_surf = decltype(grid.r_surf){};
  grid.pressure_full = decltype(grid.pressure_full){};
  grid.pressure_half = decltype(grid.pressure_half){};
  grid.rho_dry = decltype(grid.rho_dry){};
  return;
}

// grid_check_bad_values (grid_type_mod.f90 lines 169-221)
void grid_check_bad_values(grid_type& grid, std::string where_string) {
  std::string field_name;
  [[maybe_unused]] A1<int> lb(1, 3);
  [[maybe_unused]] A1<int> ub(1, 3);
  throw std::runtime_error("grid_check_bad_values: lines 182-220 not ported (not run in the BOMEX reference)");
}

// grid_compress (grid_type_mod.f90 lines 107-163)
void grid_compress(grid_type& grid, cmpr_type& cmpr, int* k_p, V2<float>* grid_k_super_p, int* k_half_p, V2<float>* grid_half_super_p) {
  using grid_type_mod::i_height;
  using grid_type_mod::i_pressure;
  V2<float> grid_k_super = grid_k_super_p ? rebase(*grid_k_super_p, 1, 1) : V2<float>{};
  V2<float> grid_half_super = grid_half_super_p ? rebase(*grid_half_super_p, 1, 1) : V2<float>{};
  [[maybe_unused]] A1<int> lb(1, 3);
  [[maybe_unused]] A1<int> ub(1, 3);
  if (((k_p != nullptr) && (grid_k_super_p != nullptr))) {
    for (int _i1 = 1; _i1 <= 3; ++_i1)
      lb(_i1) = grid.height_full.lb(_i1 - (1) + 1);
    for (int _i2 = 1; _i2 <= 3; ++_i2)
      ub(_i2) = grid.height_full.ub(_i2 - (1) + 1);
    compress(cmpr, &lb(1), &ub(1), &grid.height_full(grid.height_full.lb(1), grid.height_full.lb(2), (*k_p)), &grid_k_super(grid_k_super.lb(1), i_height));
    for (int _i3 = 1; _i3 <= 3; ++_i3)
      lb(_i3) = grid.pressure_full.lb(_i3 - (1) + 1);
    for (int _i4 = 1; _i4 <= 3; ++_i4)
      ub(_i4) = grid.pressure_full.ub(_i4 - (1) + 1);
    compress(cmpr, &lb(1), &ub(1), &grid.pressure_full(grid.pressure_full.lb(1), grid.pressure_full.lb(2), (*k_p)), &grid_k_super(grid_k_super.lb(1), i_pressure));
  }
  if (((k_half_p != nullptr) && (grid_half_super_p != nullptr))) {
    for (int _i5 = 1; _i5 <= 3; ++_i5)
      lb(_i5) = grid.height_half.lb(_i5 - (1) + 1);
    for (int _i6 = 1; _i6 <= 3; ++_i6)
      ub(_i6) = grid.height_half.ub(_i6 - (1) + 1);
    compress(cmpr, &lb(1), &ub(1), &grid.height_half(grid.height_half.lb(1), grid.height_half.lb(2), (*k_half_p)), &grid_half_super(grid_half_super.lb(1), i_height));
    for (int _i7 = 1; _i7 <= 3; ++_i7)
      lb(_i7) = grid.pressure_half.lb(_i7 - (1) + 1);
    for (int _i8 = 1; _i8 <= 3; ++_i8)
      ub(_i8) = grid.pressure_half.ub(_i8 - (1) + 1);
    compress(cmpr, &lb(1), &ub(1), &grid.pressure_half(grid.pressure_half.lb(1), grid.pressure_half.lb(2), (*k_half_p)), &grid_half_super(grid_half_super.lb(1), i_pressure));
  }
  return;
}

}  // namespace lfric::physics::cm
