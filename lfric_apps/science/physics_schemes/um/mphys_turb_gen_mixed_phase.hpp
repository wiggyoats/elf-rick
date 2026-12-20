// mphys_turb_gen_mixed_phase (UM large_scale_precipitation/mphys_turb_gen_mixed_phase.f90).
#pragma once

namespace lfric::physics {

// The Fortran dummy arrays are explicit-shape over tdims (row_length = rows = 1, k = model_levels).
// Arrays dimensioned 1:model_levels are passed as pointers where element k is p[k-1]; arrays
// dimensioned 0:model_levels (p_layer_centres, q_inc, qcl_inc, cfl_inc, cf_inc, q_n, cfl_n, cf_n)
// where element k is p[k]. With CASIM (l_casim): qcf2_work (k from 1), icenumber and snownumber (tdims_l: k from 0,
// the kernel's (seg_len,1,0:nlayers)); they may be null otherwise.
void mphys_turb_gen_mixed_phase(double* q_work, double* t_work, double* qcl_work, double* qcf_work, double* q_inc,
                                double* qcl_inc, double* cfl_inc, double* cf_inc, double* t_inc, double* dqcl_mp,
                                int bl_levels, const double* bl_w_var, double* cff_work, double* cfl_work,
                                double* cf_work, const double* q_n, const double* cfl_n, const double* cf_n,
                                const double* p_layer_centres, const double* rhodz_dry, const double* rhodz_moist,
                                const double* deltaz, double* qcl_mpt, double* tau_d, double* inv_prt,
                                double* disprate, double* inv_mt, double* si_avg, double* dcfl_mp,
                                double* sigma2_s, int model_levels, int row_length = 1,
                                const double* qcf2_work = nullptr, const double* icenumber = nullptr,
                                const double* snownumber = nullptr);

}  // namespace lfric::physics
