// pc2_initiation_ctl (UM large_scale_cloud/pc2_initiation_ctl.f90): initiate cloud and liquid water within PC2.
#pragma once

namespace lfric::physics {

// Arrays (i,1,k): element (i,k) at [(i-1) + row_length*(k-1)] (row_length = rows' i extent, rows = 1);
// r_theta_levels is (i,0:nlevels), element (i,k) at [(i-1) + row_length*k]; p (p_rho_levels) is
// (i, nlevels+1) and unused by the ported options. zlcl_mixed, cumulus, zh, zhsc, dzh, bl_type_7 are (i).
// rhcrit is (rhc_row_length, rhc_rows, k). calculate_increments, l_wtrac and the Smith/arcld options
// throw (not ported). qcf2 is only used if l_mcr_qcf2.
void pc2_initiation_ctl(int row_length, int rhc_row_length, int rhc_rows, const double* zlcl_mixed,
                        const double* r_theta_levels, bool l_mixing_ratio, bool l_wtrac, double* t, double* q,
                        double* qcl, double* qcf, double* qcf2, double* cf, double* cfl, double* cff,
                        const double* p, const double* p_theta_levels, const bool* cumulus, const double* rhcrit,
                        const double* tgrad_bm, const double* bl_w_var, const double* tau_dec_bm,
                        const double* tau_hom_bm, const double* tau_mph_bm, const double* z_theta,
                        const double* ri_bm, const double* mix_len_bm, const double* zh, const double* zhsc,
                        const double* dzh, const double* bl_type_7, bool calculate_increments, double* sskew,
                        double* svar_turb, double* svar_bm, int nlevels);

}  // namespace lfric::physics
