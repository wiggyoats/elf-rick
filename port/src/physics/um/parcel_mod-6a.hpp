// parcel_mod-6a (UM convection)
#pragma once

#include <string>

#include "physics/um/f2c_rt.hpp"

namespace lfric::physics {

void parcel_6a(int k, int npnts, int np_full, int nlev, int ntra, int trlev, int n_wtrac, int ad_on, int new_termc, int* start_lev_p, double* pk_p, double* pkp1_p, double* delpkp1_p, double* exk_p, double* exkp1_p, double* thek_p, double* thekp1_p, double* qek_p, double* qekp1_p, double* qclek_p, double* qclekp1_p, double* qcfek_p, double* qcfekp1_p, double* qsekp1_p, double* thpk_p, double* qpk_p, double* qclpk_p, double* qcfpk_p, double* rbuoyk_p, double* rbuoykp1_p, double* rbuoyukp1_p, double* watldek_p, double* watldekp1_p, double* watldpk_p, double* watldpkp1_p, double* qlkp1_p, double* qfkp1_p, double* frezkp1_p, double* ekp14_p, double* ekp34_p, double* amdetk_p, double* flxk_p, double* flx_init_p, double* uek_p, double* uekp1_p, double* vek_p, double* vekp1_p, double* upk_p, double* vpk_p, double* trae_p, void* wtrac_e_p, lg l_q_interact, lg l_mom_gk, lg l_tracer, lg* bgmk_p, lg* bgmkp1_p, lg* bwk_p, lg* bwkp1_p, lg* bland_p, int* lcbase_p, int* lctop_p, double* thpkp1_p, double* qpkp1_p, double* qclpkp1_p, double* qcfpkp1_p, double* tcw_p, double* depth_p, double* cclwp_p, double* lcca_p, lg* bterm_p, lg* blatent_p, double* xsbmin_p, double* trap_p, void* wtrac_p_p, int* iccb_p, int* icct_p, double* prekp1_p, double* thrk_p, double* qrk_p, double* qrk_wtrac_p, double* deltak_p, double* flxkp1_p, double* flxkp12_p, double* cca_p, double* ccwkp1_p, double* upkp1_p, double* vpkp1_p, int* idx_p, int ni);

}  // namespace lfric::physics
