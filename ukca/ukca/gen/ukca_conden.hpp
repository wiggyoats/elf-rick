// ukca_conden (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_conden(int nbox, int nchemg, int nbudaer, int ifuchs, int idcmfp, int icondiam, double* nd_p, double* tsqrt_p, double* rhoa_p, double* airdm3_p, double dtz, double* wetdp_p, double* pmid_p, double* t_p, double* md_p, double* mdt_p, double* gc_p, double* bud_aer_mas_p, double* delgc_cond_p, double* ageterm1_p, double* s_cond_s_p);

}  // namespace lfric::physics::uk
