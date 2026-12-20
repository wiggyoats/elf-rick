// ukca_cond_coff_v (UKCA)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_cond_coff_v(int nv, lg* mask_p, double* rp_p, double* tsqrt_p, double* airdm3_p, double* rhoa_p, double mmcg, double se, double dmol, int ifuchs, double* cc_p, double* sinkarr_p, double* pmid_p, double* t_p, double difvol, int idcmfp);

}  // namespace lfric::physics::uk
