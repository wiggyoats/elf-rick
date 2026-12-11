// ukca_aero_step (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_aero_step(int nbox, int nchemg, int nadvg, int nbudaer, double* nd_p, double* mdt_p, double* md_p, double* mdwat_p, double* s0g_p, double* drydp_p, double* wetdp_p, double* rhopar_p, double* dvol_p, double* wvol_p, double* sm_p, double* aird_p, double* airdm3_p, double* rhoa_p, double* mfpa_p, double* dvisc_p, double* t_p, double* tsqrt_p, double* rh_p, double* rh_clr_p, double* s_p, double* pmid_p, double* pupper_p, double* plower_p, double* zo3_p, double* zho2_p, double* zh2o2_p, double* ustr_p, double* znot_p, double* surtp_p, double* crain_p, double* drain_p, double* crain_up_p, double* csnow_p, double* dsnow_p, double* fconv_conv_p, double* lowcloud_p, double* vfac_p, double* clf_p, double* autoconv1d_p, double dtc, double dtz, int nmts, int nzts, int* lday_p, double act, double* bud_aer_mas_p, int rainout_on, int iextra_checks, int imscav_on, int wetox_on, int ddepaer_on, int sedi_on, int iso2wetoxbyo3, int dryox_in_aer, int wetox_in_aer, double* delso2_p, double* delso2_2_p, int cond_on, int nucl_on, int coag_on, int bln_on, int icoag, int imerge, int fine_no3_prod_on, int coarse_no3_prod_on, double hno3_uptake_coeff, int ifuchs, int idcmfp, int icondiam, int ibln, int i_nuc_method, int iactmethod, int iddepaer, int inucscav, int ichem, lg lcvrainout, lg l_dust_mp_slinn_impc_scav, int verbose, int checkmd_nd, int intraoff, int interoff, double* s0g_dot_condensable_p, double* lwc_p, double* clwc_p, double* pvol_p, double* pvol_wat_p, int* jlabove_p, int* ilscat_p, int* n_merge_1d_p, double* height_p, double* htpblg_p);

}  // namespace lfric::physics::uk
