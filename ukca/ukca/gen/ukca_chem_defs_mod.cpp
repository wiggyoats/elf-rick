// ukca_chem_defs_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_chem_defs_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"
#include "physics/ukca/modules/ukca_chem_defs_mod.hpp"

namespace lfric::physics::uk {

// ukca_get_photol_reaction_data (ukca_chem_defs_mod.f90 lines 275-332)
void ukca_get_photol_reaction_data(V2<std::string>& data_ptr, V1<std::string>& varnames_ptr, V1<double>* jfacta_ptr_p) {
  using asad_mod::jpspj;
  using ukca_chem_defs_mod::ratj_defs;
  using ukca_chem_defs_mod::ratj_varnames;
  using ukca_chem_defs_mod::ratj_data;
  using ukca_chem_defs_mod::ratj_jfacta;
  V1<double>& jfacta_ptr = cm_opt(jfacta_ptr_p);
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int jppj = uninit_value<int>();
  jppj = ratj_defs.size();
  if ((!ratj_data.allocated())) {
    ratj_data = A2<std::string>(1, jppj, 1, jpspj);
    { const int _e1 = jppj;
    for (i = 1; i <= _e1; ++i) {
      ratj_data(i, 1) = ratj_defs(i).react1;
      ratj_data(i, 2) = ratj_defs(i).react2;
      ratj_data(i, 3) = ratj_defs(i).prod1;
      ratj_data(i, 4) = ratj_defs(i).prod2;
      ratj_data(i, 5) = ratj_defs(i).prod3;
      ratj_data(i, 6) = ratj_defs(i).prod4;
    } }
  }
  if ((!ratj_varnames.allocated())) {
    ratj_varnames = A1<std::string>(1, jppj);
    { const int _e2 = jppj;
    for (i = 1; i <= _e2; ++i) {
      ratj_varnames(i) = ratj_defs(i).fname;
    } }
  }
  data_ptr = V2<std::string>{&ratj_data(ratj_data.lb(1), ratj_data.lb(2)), 1, (ratj_data.ub(1)) - (ratj_data.lb(1)) + 1, 1, (ratj_data.ub(2)) - (ratj_data.lb(2)) + 1};
  varnames_ptr = V1<std::string>{&ratj_varnames(ratj_varnames.lb(1)), 1, (ratj_varnames.ub(1)) - (ratj_varnames.lb(1)) + 1};
  if ((jfacta_ptr_p != nullptr)) {
    if ((!ratj_jfacta.allocated())) {
      ratj_jfacta = A1<double>(1, jppj);
      { const int _e3 = jppj;
      for (i = 1; i <= _e3; ++i) {
        ratj_jfacta(i) = ratj_defs(i).jfacta;
      } }
    }
    jfacta_ptr = V1<double>{&ratj_jfacta(ratj_jfacta.lb(1)), 1, (ratj_jfacta.ub(1)) - (ratj_jfacta.lb(1)) + 1};
  }
  return;
}

}  // namespace lfric::physics::uk
