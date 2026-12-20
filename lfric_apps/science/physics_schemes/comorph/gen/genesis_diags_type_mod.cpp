// genesis_diags_type_mod (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/genesis_diags_type_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/subregion_mod.hpp"
#include "science/physics_schemes/comorph/gen/subregion_diags_type_mod.hpp"

namespace lfric::physics::cm {

// genesis_diags_assign (genesis_diags_type_mod.f90 lines 65-135)
void genesis_diags_assign(lg l_count_diags, genesis_diags_type& genesis_diags, V1<diag_list_type> parent_list_v, int& parent_i_diag) {
  using subregion_mod::n_regions;
  using subregion_mod::region_names;
  V1<diag_list_type> parent_list = rebase(parent_list_v, 1);
  [[maybe_unused]] int i_diag = uninit_value<int>();
  [[maybe_unused]] int i_super = uninit_value<int>();
  [[maybe_unused]] int i_region = uninit_value<int>();
  if (l_count_diags) {
    genesis_diags.list = parent_list.view();
  } else {
    genesis_diags.list = V1<diag_list_type>{&parent_list((parent_i_diag + 1)), 1, ((parent_i_diag + genesis_diags.n_diags)) - ((parent_i_diag + 1)) + 1};
  }
  i_diag = 0;
  i_super = 0;
  { const int _e1 = n_regions;
  for (i_region = 1; i_region <= _e1; ++i_region) {
    subregion_diags_assign(std::string(region_names(i_region)), l_count_diags, genesis_diags.subregion_diags(i_region), genesis_diags.list.view(), i_diag, i_super);
  } }
  parent_i_diag = (parent_i_diag + i_diag);
  if (l_count_diags) {
    genesis_diags.n_diags = i_diag;
    genesis_diags.list = decltype(genesis_diags.list){};
  }
  return;
}

}  // namespace lfric::physics::cm
