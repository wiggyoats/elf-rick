// ukca_radaer_lfric_struct_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_radaer_lfric_struct_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_mode_setup.hpp"
#include "physics/ukca/modules/ukca_radaer_lfric_struct_mod.hpp"

namespace lfric::physics::uk {

// allocate_radaer_lfric_struct (ukca_radaer_lfric_struct_mod.f90 lines 168-232)
void allocate_radaer_lfric_struct(ukca_radaer_lfric_struct& ukca_radaer, glomap_variables_type& glomap_variables) {
  using ukca_mode_setup::nmodes;
  using ukca_mode_setup::ncp_max;
  using ukca_mode_setup::cp_no3;
  using ukca_radaer_lfric_struct_mod::npd_ukca_cpnt;
  using ukca_radaer_lfric_struct_mod::ncp_max_x_nmodes;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ALLOCATE_RADAER_LFRIC_STRUCT";
  [[maybe_unused]] int ncp = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  ncp = glomap_variables.ncp;
  npd_ukca_cpnt = (ncp * nmodes);
  ncp_max_x_nmodes = (ncp_max * nmodes);
  ukca_radaer.ncp = ncp;
  ukca_radaer.ncp_max = ncp_max;
  ukca_radaer.nmodes = nmodes;
  ukca_radaer.ncp_max_x_nmodes = ncp_max_x_nmodes;
  if ((ncp >= cp_no3)) {
    throw std::runtime_error("allocate_radaer_lfric_struct: lines 203-205 not ported (not run in the BOMEX reference)");
  }
  if ((!ukca_radaer.i_mode_type.allocated())) ukca_radaer.i_mode_type = A1<int>(1, nmodes);
  if ((!ukca_radaer.l_soluble.allocated())) ukca_radaer.l_soluble = A1<lg>(1, nmodes);
  if ((!ukca_radaer.d0low.allocated())) ukca_radaer.d0low = A1<double>(1, nmodes);
  if ((!ukca_radaer.d0up.allocated())) ukca_radaer.d0up = A1<double>(1, nmodes);
  if ((!ukca_radaer.sigma.allocated())) ukca_radaer.sigma = A1<double>(1, nmodes);
  if ((!ukca_radaer.n_cpnt_in_mode.allocated())) ukca_radaer.n_cpnt_in_mode = A1<int>(1, nmodes);
  if ((!ukca_radaer.i_cpnt_index.allocated())) ukca_radaer.i_cpnt_index = A2<int>(1, ncp_max, 1, nmodes);
  if ((!ukca_radaer.i_cpnt_type.allocated())) ukca_radaer.i_cpnt_type = A1<int>(1, ncp_max_x_nmodes);
  if ((!ukca_radaer.density.allocated())) ukca_radaer.density = A1<double>(1, npd_ukca_cpnt);
  if ((!ukca_radaer.i_mode.allocated())) ukca_radaer.i_mode = A1<int>(1, npd_ukca_cpnt);
  if ((!ukca_radaer.idx_cpnt_mode.allocated())) ukca_radaer.idx_cpnt_mode = A2<int>(1, nmodes, 1, ncp_max);
}

}  // namespace lfric::physics::uk
