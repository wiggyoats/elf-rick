// ukca_abdulrazzak_ghan (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_abdulrazzak_ghan(int kbdim, int klev, glomap_variables_type& glomap_variables_local, double* pesw_p, double* pn_p, double* pxtm1_p, double* ptm1_p, double* papm1_p, double* pqm1_p, double* prdry_p, int nwbins, double* pwarr_p, double* pwpdf_p, double* pwbin_p, lg l_fix_ukca_hygroscopicities_local, double* psmax_p, double* pwchar_p, double* pcdncactm_p, double* pcdncact_p);

}  // namespace lfric::physics::uk
