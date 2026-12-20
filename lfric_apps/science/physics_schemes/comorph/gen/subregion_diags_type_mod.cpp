// subregion_diags_type_mod (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/subregion_diags_type_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/gen/diag_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/fields_diags_type_mod.hpp"

namespace lfric::physics::cm {

// subregion_diags_assign (subregion_diags_type_mod.f90 lines 67-168)
void subregion_diags_assign(std::string region_name, lg l_count_diags, subregion_diags_type& subregion_diags, V1<diag_list_type> parent_list_v, int& parent_i_diag, int& i_super) {
  V1<diag_list_type> parent_list = rebase(parent_list_v, 1);
  std::string diag_name;
  dom_type doms;
  [[maybe_unused]] int i_diag = uninit_value<int>();
  if (l_count_diags) {
    subregion_diags.list = parent_list.view();
  } else {
    subregion_diags.list = V1<diag_list_type>{&parent_list((parent_i_diag + 1)), 1, ((parent_i_diag + subregion_diags.n_diags)) - ((parent_i_diag + 1)) + 1};
  }
  i_diag = 0;
  doms.x_y_z = true;
  diag_name = (std::string(ftrim(std::string(fadjustl(std::string(region_name))))) + std::string("_frac"));
  diag_assign(std::string(diag_name), l_count_diags, doms, subregion_diags.frac, subregion_diags.list.view(), i_diag, i_super, nullptr);
  fields_diags_assign(std::string(region_name), l_count_diags, doms, subregion_diags.fields, subregion_diags.list.view(), i_diag, i_super, nullptr);
  diag_name = (std::string(ftrim(std::string(fadjustl(std::string(region_name))))) + std::string("_Nsq_up"));
  diag_assign(std::string(diag_name), l_count_diags, doms, subregion_diags.nsq_up, subregion_diags.list.view(), i_diag, i_super, nullptr);
  diag_name = (std::string(ftrim(std::string(fadjustl(std::string(region_name))))) + std::string("_Nsq_dn"));
  diag_assign(std::string(diag_name), l_count_diags, doms, subregion_diags.nsq_dn, subregion_diags.list.view(), i_diag, i_super, nullptr);
  parent_i_diag = (parent_i_diag + i_diag);
  if (l_count_diags) {
    subregion_diags.n_diags = i_diag;
    subregion_diags.list = decltype(subregion_diags.list){};
  }
  return;
}

}  // namespace lfric::physics::cm
