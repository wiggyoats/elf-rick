// ukca_calcnucrate (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_calcnucrate(int nbox, double dtz, double* t_p, double* s_p, double* rh_p, double* aird_p, double* h2so4_p, double* delh2so4_nucl_p, double* sec_org_p, int bln_on, int ibln, int i_nuc_method, double* height_p, double* htpblg_p, double* s_cond_s_p);

}  // namespace lfric::physics::uk
