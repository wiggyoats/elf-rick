// environ_mod-6a (UM convection)
#pragma once

#include <string>

#include "physics/um/f2c_rt.hpp"

namespace lfric::physics {

void environ_6a(int k, int npnts, int np_full, int nlev, int ntra, int trlev, int n_wtrac, double timestep, double* delpk_p, double* delpkp1_p, double* delp_uv_k_p, double* delp_uv_kp1_p, double* exk_p, double* exkp1_p, double* thek_p, double* thekp1_p, double* qek_p, double* qekp1_p, double* qclek_p, double* qclekp1_p, double* qcfek_p, double* qcfekp1_p, double* thpk_p, double* qpk_p, double* qclpk_p, double* qcfpk_p, double* thrk_p, double* qrk_p, double* qrk_wtrac_p, double* ekp14_p, double* amdetk_p, double* deltak_p, double* flxk_p, double* uekp1_p, double* vekp1_p, double* upk_p, double* upkp1_p, double* vpk_p, double* vpkp1_p, double* trae_p, double* trap_p, lg l_q_interact, lg l_mom_gk, lg l_mom_gk_stable, lg l_tracer, lg* blowst_p, lg* bterm_p, void* wtrac_p_p, double* dthek_p, double* dqek_p, double* dqclek_p, double* dqcfek_p, double* eflux_u_ud_p, double* eflux_v_ud_p, double* duek_p, double* dvek_p, double* dtrae_p, void* wtrac_e_p, double* dthekp1_p, double* dqekp1_p, double* dqclekp1_p, double* dqcfekp1_p, double* duekp1_p, double* dvekp1_p, double* tnuc_nlcl_p, int* idx_p, int ni);

}  // namespace lfric::physics
