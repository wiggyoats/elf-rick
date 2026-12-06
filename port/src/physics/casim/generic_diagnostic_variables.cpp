// generic_diagnostic_variables (casim/generic_diagnostic_variables.f90): allocate/deallocate_diagnostic_space.
// Generated from the Fortran by a script. Every array is filled as the Fortran does (zero, ref_lim for the
// dbz_* arrays, .false. for mphys_pts).
#include "physics/casim/generic_diagnostic_variables.hpp"
#include "physics/casim/casim_reflec_mod.hpp"

namespace lfric::physics::casim {

using generic_diagnostic_variables::casdiags;
using casim_reflec_mod::ref_lim;

// allocate_diagnostic_space (generic_diagnostic_variables.f90)
void allocate_diagnostic_space(int i_start, int i_end, int j_start, int j_end, int k_start, int k_end) {
  if (casdiags.l_precip) {
    casdiags.precip = A2<double>(i_start, i_end, j_start, j_end, 0.0);
  }
  if (casdiags.l_surface_cloud) {
    casdiags.surfacecloudr = A2<double>(i_start, i_end, j_start, j_end, 0.0);
  }
  if (casdiags.l_surface_rain) {
    casdiags.surfacerainr = A2<double>(i_start, i_end, j_start, j_end, 0.0);
  }
  if (casdiags.l_surface_snow) {
    casdiags.surfacesnowr = A2<double>(i_start, i_end, j_start, j_end, 0.0);
  }
  if (casdiags.l_surface_graup) {
    casdiags.surfacegraupr = A2<double>(i_start, i_end, j_start, j_end, 0.0);
  }
  if (casdiags.l_radar) {
    casdiags.dbz_tot = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, ref_lim);
    casdiags.dbz_g = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, ref_lim);
    casdiags.dbz_i = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, ref_lim);
    casdiags.dbz_s = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, ref_lim);
    casdiags.dbz_l = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, ref_lim);
    casdiags.dbz_r = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, ref_lim);
  }
  if (casdiags.l_hail) {
    casdiags.hail_d_max_sfc = A2<double>(i_start, i_end, j_start, j_end, 0.0);
    casdiags.hail_flag_sfc = A2<double>(i_start, i_end, j_start, j_end, 0.0);
    casdiags.hail_precip_rate = A2<double>(i_start, i_end, j_start, j_end, 0.0);
  }
  if (casdiags.l_phomc) {
    casdiags.phomc = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_nhomc) {
    casdiags.nhomc = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_pinuc) {
    casdiags.pinuc = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_ninuc) {
    casdiags.ninuc = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_pidep) {
    casdiags.pidep = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_psdep) {
    casdiags.psdep = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_piacw) {
    casdiags.piacw = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_psacw) {
    casdiags.psacw = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_psacr) {
    casdiags.psacr = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_pisub) {
    casdiags.pisub = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_pssub) {
    casdiags.pssub = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_pimlt) {
    casdiags.pimlt = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_psmlt) {
    casdiags.psmlt = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_psaut) {
    casdiags.psaut = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_psaci) {
    casdiags.psaci = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_praut) {
    casdiags.praut = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_pracw) {
    casdiags.pracw = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_pracr) {
    casdiags.pracr = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_prevp) {
    casdiags.prevp = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_pgacw) {
    casdiags.pgacw = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_pgacs) {
    casdiags.pgacs = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_pgmlt) {
    casdiags.pgmlt = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_pgsub) {
    casdiags.pgsub = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_psedi) {
    casdiags.psedi = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_nsedi) {
    casdiags.nsedi = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_pseds) {
    casdiags.pseds = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_nseds) {
    casdiags.nseds = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_psedr) {
    casdiags.psedr = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_psedg) {
    casdiags.psedg = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_nsedg) {
    casdiags.nsedg = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_psedl) {
    casdiags.psedl = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_pcond) {
    casdiags.pcond = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_phomr) {
    casdiags.phomr = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_nhomr) {
    casdiags.nhomr = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_nihal) {
    casdiags.nihal = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_nraut) {
    casdiags.nraut = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_nsedl) {
    casdiags.nsedl = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_nracw) {
    casdiags.nracw = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_nracr) {
    casdiags.nracr = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_nsedr) {
    casdiags.nsedr = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_nrevp) {
    casdiags.nrevp = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_nisub) {
    casdiags.nisub = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_nssub) {
    casdiags.nssub = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_nsaut) {
    casdiags.nsaut = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_nsaci) {
    casdiags.nsaci = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_ngacs) {
    casdiags.ngacs = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_ngsub) {
    casdiags.ngsub = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_niacw) {
    casdiags.niacw = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_nsacw) {
    casdiags.nsacw = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_nsacr) {
    casdiags.nsacr = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_nimlt) {
    casdiags.nimlt = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_nsmlt) {
    casdiags.nsmlt = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_ngacw) {
    casdiags.ngacw = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_ngmlt) {
    casdiags.ngmlt = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_pihal) {
    casdiags.pihal = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_praci_g) {
    casdiags.praci_g = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_praci_r) {
    casdiags.praci_r = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_praci_i) {
    casdiags.praci_i = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_nraci_g) {
    casdiags.nraci_g = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_nraci_r) {
    casdiags.nraci_r = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_nraci_i) {
    casdiags.nraci_i = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_pidps) {
    casdiags.pidps = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_nidps) {
    casdiags.nidps = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_pgaci) {
    casdiags.pgaci = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_ngaci) {
    casdiags.ngaci = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_niics_s) {
    casdiags.niics_s = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_niics_i) {
    casdiags.niics_i = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_aact_am1) {
    casdiags.aact_am1 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_aact_an1) {
    casdiags.aact_an1 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_aact_am2) {
    casdiags.aact_am2 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_aact_an2) {
    casdiags.aact_an2 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_aact_am3) {
    casdiags.aact_am3 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_aact_an3) {
    casdiags.aact_an3 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_aact_am9) {
    casdiags.aact_am9 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_aact_an6) {
    casdiags.aact_an6 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_aaut) {
    casdiags.aaut = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_aacw) {
    casdiags.aacw = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_asedr_am) {
    casdiags.asedr_am = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_asedr_an11) {
    casdiags.asedr_an11 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_asedr_an12) {
    casdiags.asedr_an12 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_arevp_am2) {
    casdiags.arevp_am2 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_arevp_an2) {
    casdiags.arevp_an2 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_arevp_am3) {
    casdiags.arevp_am3 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_arevp_an3) {
    casdiags.arevp_an3 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_arevp_am4) {
    casdiags.arevp_am4 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_arevp_am5) {
    casdiags.arevp_am5 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_arevp_am6) {
    casdiags.arevp_am6 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_arevp_an6) {
    casdiags.arevp_an6 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_asedl_am4) {
    casdiags.asedl_am4 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_asedl_an11) {
    casdiags.asedl_an11 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_asedl_an12) {
    casdiags.asedl_an12 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_dnuc_am8) {
    casdiags.dnuc_am8 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_dnuc_am6) {
    casdiags.dnuc_am6 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_dnuc_am9) {
    casdiags.dnuc_am9 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_dnuc_an6) {
    casdiags.dnuc_an6 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_dsub_am2) {
    casdiags.dsub_am2 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_dsub_an2) {
    casdiags.dsub_an2 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_dsub_am6) {
    casdiags.dsub_am6 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_dsub_an6) {
    casdiags.dsub_an6 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_dsedi_am7) {
    casdiags.dsedi_am7 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_dsedi_am8) {
    casdiags.dsedi_am8 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_dsedi_an11) {
    casdiags.dsedi_an11 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_dsedi_an12) {
    casdiags.dsedi_an12 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_dseds_am7) {
    casdiags.dseds_am7 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_dseds_am8) {
    casdiags.dseds_am8 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_dseds_an11) {
    casdiags.dseds_an11 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_dseds_an12) {
    casdiags.dseds_an12 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_dsedg_am7) {
    casdiags.dsedg_am7 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_dsedg_am8) {
    casdiags.dsedg_am8 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_dsedg_an11) {
    casdiags.dsedg_an11 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_dsedg_an12) {
    casdiags.dsedg_an12 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_dssub_am2) {
    casdiags.dssub_am2 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_dssub_an2) {
    casdiags.dssub_an2 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_dssub_am6) {
    casdiags.dssub_am6 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_dssub_an6) {
    casdiags.dssub_an6 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_dgsub_am2) {
    casdiags.dgsub_am2 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_dgsub_an2) {
    casdiags.dgsub_an2 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_dgsub_am6) {
    casdiags.dgsub_am6 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_dgsub_an6) {
    casdiags.dgsub_an6 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_dhomc_am8) {
    casdiags.dhomc_am8 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_dhomc_am7) {
    casdiags.dhomc_am7 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_dhomr_am8) {
    casdiags.dhomr_am8 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_dhomr_am7) {
    casdiags.dhomr_am7 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_dimlt_am4) {
    casdiags.dimlt_am4 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_dimlt_am9) {
    casdiags.dimlt_am9 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_dsmlt_am4) {
    casdiags.dsmlt_am4 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_dsmlt_am9) {
    casdiags.dsmlt_am9 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_dgmlt_am4) {
    casdiags.dgmlt_am4 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_dgmlt_am9) {
    casdiags.dgmlt_am9 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_diacw_am8) {
    casdiags.diacw_am8 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_diacw_am7) {
    casdiags.diacw_am7 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_dsacw_am8) {
    casdiags.dsacw_am8 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_dsacw_am7) {
    casdiags.dsacw_am7 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_dgacw_am8) {
    casdiags.dgacw_am8 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_dgacw_am7) {
    casdiags.dgacw_am7 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_dsacr_am8) {
    casdiags.dsacr_am8 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_dsacr_am7) {
    casdiags.dsacr_am7 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_dgacr_am8) {
    casdiags.dgacr_am8 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_dgacr_am7) {
    casdiags.dgacr_am7 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_draci_am8) {
    casdiags.draci_am8 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_draci_am7) {
    casdiags.draci_am7 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_asedl_am9) {
    casdiags.asedl_am9 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_asedr_am9) {
    casdiags.asedr_am9 = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_process_rates = true;
  }
  if (casdiags.l_dth) {
    casdiags.dth_total = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.dth_cond_evap = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_tendency_dg = true;
  }
  if (casdiags.l_dqv) {
    casdiags.dqv_total = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.dqv_cond_evap = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_tendency_dg = true;
  }
  if (casdiags.l_dqc) {
    casdiags.dqc = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_tendency_dg = true;
  }
  if (casdiags.l_dqr) {
    casdiags.dqr = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_tendency_dg = true;
  }
  if (casdiags.l_dqi) {
    casdiags.dqi = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_tendency_dg = true;
  }
  if (casdiags.l_dqs) {
    casdiags.dqs = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_tendency_dg = true;
  }
  if (casdiags.l_dqg) {
    casdiags.dqg = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
    casdiags.l_tendency_dg = true;
  }
  if (casdiags.l_rainfall_3d) {
    casdiags.rainfall_3d = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
  }
  if (casdiags.l_snowfall_3d) {
    casdiags.snowfall_3d = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
  }
  if (casdiags.l_snowonly_3d) {
    casdiags.snowonly_3d = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
  }
  if (casdiags.l_graupfall_3d) {
    casdiags.graupfall_3d = A3<double>(i_start, i_end, j_start, j_end, k_start, k_end, 0.0);
  }
  if (casdiags.l_mphys_pts) {
    casdiags.mphys_pts = A3<lg>(i_start, i_end, j_start, j_end, k_start, k_end, lg(0));
  }
  if (casdiags.l_lwp) {
    casdiags.lwp = A2<double>(i_start, i_end, j_start, j_end, 0.0);
  }
  if (casdiags.l_rwp) {
    casdiags.rwp = A2<double>(i_start, i_end, j_start, j_end, 0.0);
  }
  if (casdiags.l_iwp) {
    casdiags.iwp = A2<double>(i_start, i_end, j_start, j_end, 0.0);
  }
  if (casdiags.l_swp) {
    casdiags.swp = A2<double>(i_start, i_end, j_start, j_end, 0.0);
  }
  if (casdiags.l_gwp) {
    casdiags.gwp = A2<double>(i_start, i_end, j_start, j_end, 0.0);
  }
}

// deallocate_diagnostic_space (generic_diagnostic_variables.f90)
void deallocate_diagnostic_space() {
  if (!casdiags.gwp.v.empty()) {
    casdiags.gwp = A2<double>();
  }
  if (!casdiags.swp.v.empty()) {
    casdiags.swp = A2<double>();
  }
  if (!casdiags.iwp.v.empty()) {
    casdiags.iwp = A2<double>();
  }
  if (!casdiags.rwp.v.empty()) {
    casdiags.rwp = A2<double>();
  }
  if (!casdiags.lwp.v.empty()) {
    casdiags.lwp = A2<double>();
  }
  if (!casdiags.mphys_pts.v.empty()) {
    casdiags.mphys_pts = A3<lg>();
  }
  if (!casdiags.graupfall_3d.v.empty()) {
    casdiags.graupfall_3d = A3<double>();
  }
  if (!casdiags.snowonly_3d.v.empty()) {
    casdiags.snowonly_3d = A3<double>();
  }
  if (!casdiags.snowfall_3d.v.empty()) {
    casdiags.snowfall_3d = A3<double>();
  }
  if (!casdiags.rainfall_3d.v.empty()) {
    casdiags.rainfall_3d = A3<double>();
  }
  if (!casdiags.dqg.v.empty()) {
    casdiags.dqg = A3<double>();
  }
  if (!casdiags.dqs.v.empty()) {
    casdiags.dqs = A3<double>();
  }
  if (!casdiags.dqi.v.empty()) {
    casdiags.dqi = A3<double>();
  }
  if (!casdiags.dqr.v.empty()) {
    casdiags.dqr = A3<double>();
  }
  if (!casdiags.dqc.v.empty()) {
    casdiags.dqc = A3<double>();
  }
  if (casdiags.l_dqv) {
    if (!casdiags.dqv_cond_evap.v.empty()) {
      casdiags.dqv_cond_evap = A3<double>();
    }
    if (!casdiags.dqv_total.v.empty()) {
      casdiags.dqv_total = A3<double>();
    }
  }
  if (casdiags.l_dth) {
    if (!casdiags.dth_cond_evap.v.empty()) {
      casdiags.dth_cond_evap = A3<double>();
    }
    if (!casdiags.dth_total.v.empty()) {
      casdiags.dth_total = A3<double>();
    }
  }
  if (!casdiags.asedr_am9.v.empty()) {
    casdiags.asedr_am9 = A3<double>();
  }
  if (!casdiags.asedl_am9.v.empty()) {
    casdiags.asedl_am9 = A3<double>();
  }
  if (!casdiags.draci_am7.v.empty()) {
    casdiags.draci_am7 = A3<double>();
  }
  if (!casdiags.draci_am8.v.empty()) {
    casdiags.draci_am8 = A3<double>();
  }
  if (!casdiags.dgacr_am7.v.empty()) {
    casdiags.dgacr_am7 = A3<double>();
  }
  if (!casdiags.dgacr_am8.v.empty()) {
    casdiags.dgacr_am8 = A3<double>();
  }
  if (!casdiags.dsacr_am7.v.empty()) {
    casdiags.dsacr_am7 = A3<double>();
  }
  if (!casdiags.dsacr_am8.v.empty()) {
    casdiags.dsacr_am8 = A3<double>();
  }
  if (!casdiags.dgacw_am7.v.empty()) {
    casdiags.dgacw_am7 = A3<double>();
  }
  if (!casdiags.dgacw_am8.v.empty()) {
    casdiags.dgacw_am8 = A3<double>();
  }
  if (!casdiags.dsacw_am7.v.empty()) {
    casdiags.dsacw_am7 = A3<double>();
  }
  if (!casdiags.dsacw_am8.v.empty()) {
    casdiags.dsacw_am8 = A3<double>();
  }
  if (!casdiags.diacw_am7.v.empty()) {
    casdiags.diacw_am7 = A3<double>();
  }
  if (!casdiags.diacw_am8.v.empty()) {
    casdiags.diacw_am8 = A3<double>();
  }
  if (!casdiags.dgmlt_am9.v.empty()) {
    casdiags.dgmlt_am9 = A3<double>();
  }
  if (!casdiags.dgmlt_am4.v.empty()) {
    casdiags.dgmlt_am4 = A3<double>();
  }
  if (!casdiags.dsmlt_am9.v.empty()) {
    casdiags.dsmlt_am9 = A3<double>();
  }
  if (!casdiags.dsmlt_am4.v.empty()) {
    casdiags.dsmlt_am4 = A3<double>();
  }
  if (!casdiags.dimlt_am9.v.empty()) {
    casdiags.dimlt_am9 = A3<double>();
  }
  if (!casdiags.dimlt_am4.v.empty()) {
    casdiags.dimlt_am4 = A3<double>();
  }
  if (!casdiags.dhomr_am7.v.empty()) {
    casdiags.dhomr_am7 = A3<double>();
  }
  if (!casdiags.dhomr_am8.v.empty()) {
    casdiags.dhomr_am8 = A3<double>();
  }
  if (!casdiags.dhomc_am7.v.empty()) {
    casdiags.dhomc_am7 = A3<double>();
  }
  if (!casdiags.dhomc_am8.v.empty()) {
    casdiags.dhomc_am8 = A3<double>();
  }
  if (!casdiags.dgsub_an6.v.empty()) {
    casdiags.dgsub_an6 = A3<double>();
  }
  if (!casdiags.dgsub_am6.v.empty()) {
    casdiags.dgsub_am6 = A3<double>();
  }
  if (!casdiags.dgsub_an2.v.empty()) {
    casdiags.dgsub_an2 = A3<double>();
  }
  if (!casdiags.dgsub_am2.v.empty()) {
    casdiags.dgsub_am2 = A3<double>();
  }
  if (!casdiags.dssub_an6.v.empty()) {
    casdiags.dssub_an6 = A3<double>();
  }
  if (!casdiags.dssub_am6.v.empty()) {
    casdiags.dssub_am6 = A3<double>();
  }
  if (!casdiags.dssub_an2.v.empty()) {
    casdiags.dssub_an2 = A3<double>();
  }
  if (!casdiags.dssub_am2.v.empty()) {
    casdiags.dssub_am2 = A3<double>();
  }
  if (!casdiags.dsedg_an12.v.empty()) {
    casdiags.dsedg_an12 = A3<double>();
  }
  if (!casdiags.dsedg_an11.v.empty()) {
    casdiags.dsedg_an11 = A3<double>();
  }
  if (!casdiags.dsedg_am8.v.empty()) {
    casdiags.dsedg_am8 = A3<double>();
  }
  if (!casdiags.dsedg_am7.v.empty()) {
    casdiags.dsedg_am7 = A3<double>();
  }
  if (!casdiags.dseds_an12.v.empty()) {
    casdiags.dseds_an12 = A3<double>();
  }
  if (!casdiags.dseds_an11.v.empty()) {
    casdiags.dseds_an11 = A3<double>();
  }
  if (!casdiags.dseds_am8.v.empty()) {
    casdiags.dseds_am8 = A3<double>();
  }
  if (!casdiags.dseds_am7.v.empty()) {
    casdiags.dseds_am7 = A3<double>();
  }
  if (!casdiags.dsedi_an12.v.empty()) {
    casdiags.dsedi_an12 = A3<double>();
  }
  if (!casdiags.dsedi_an11.v.empty()) {
    casdiags.dsedi_an11 = A3<double>();
  }
  if (!casdiags.dsedi_am8.v.empty()) {
    casdiags.dsedi_am8 = A3<double>();
  }
  if (!casdiags.dsedi_am7.v.empty()) {
    casdiags.dsedi_am7 = A3<double>();
  }
  if (!casdiags.dsub_an6.v.empty()) {
    casdiags.dsub_an6 = A3<double>();
  }
  if (!casdiags.dsub_am6.v.empty()) {
    casdiags.dsub_am6 = A3<double>();
  }
  if (!casdiags.dsub_an2.v.empty()) {
    casdiags.dsub_an2 = A3<double>();
  }
  if (!casdiags.dsub_am2.v.empty()) {
    casdiags.dsub_am2 = A3<double>();
  }
  if (!casdiags.dnuc_an6.v.empty()) {
    casdiags.dnuc_an6 = A3<double>();
  }
  if (!casdiags.dnuc_am9.v.empty()) {
    casdiags.dnuc_am9 = A3<double>();
  }
  if (!casdiags.dnuc_am6.v.empty()) {
    casdiags.dnuc_am6 = A3<double>();
  }
  if (!casdiags.dnuc_am8.v.empty()) {
    casdiags.dnuc_am8 = A3<double>();
  }
  if (!casdiags.asedl_an12.v.empty()) {
    casdiags.asedl_an12 = A3<double>();
  }
  if (!casdiags.asedl_an11.v.empty()) {
    casdiags.asedl_an11 = A3<double>();
  }
  if (!casdiags.asedl_am4.v.empty()) {
    casdiags.asedl_am4 = A3<double>();
  }
  if (!casdiags.arevp_an6.v.empty()) {
    casdiags.arevp_an6 = A3<double>();
  }
  if (!casdiags.arevp_am6.v.empty()) {
    casdiags.arevp_am6 = A3<double>();
  }
  if (!casdiags.arevp_am5.v.empty()) {
    casdiags.arevp_am5 = A3<double>();
  }
  if (!casdiags.arevp_am4.v.empty()) {
    casdiags.arevp_am4 = A3<double>();
  }
  if (!casdiags.arevp_an3.v.empty()) {
    casdiags.arevp_an3 = A3<double>();
  }
  if (!casdiags.arevp_am3.v.empty()) {
    casdiags.arevp_am3 = A3<double>();
  }
  if (!casdiags.arevp_an2.v.empty()) {
    casdiags.arevp_an2 = A3<double>();
  }
  if (!casdiags.arevp_am2.v.empty()) {
    casdiags.arevp_am2 = A3<double>();
  }
  if (!casdiags.asedr_an12.v.empty()) {
    casdiags.asedr_an12 = A3<double>();
  }
  if (!casdiags.asedr_an11.v.empty()) {
    casdiags.asedr_an11 = A3<double>();
  }
  if (!casdiags.asedr_am.v.empty()) {
    casdiags.asedr_am = A3<double>();
  }
  if (!casdiags.aacw.v.empty()) {
    casdiags.aacw = A3<double>();
  }
  if (!casdiags.aaut.v.empty()) {
    casdiags.aaut = A3<double>();
  }
  if (!casdiags.aact_an6.v.empty()) {
    casdiags.aact_an6 = A3<double>();
  }
  if (!casdiags.aact_am9.v.empty()) {
    casdiags.aact_am9 = A3<double>();
  }
  if (!casdiags.aact_an3.v.empty()) {
    casdiags.aact_an3 = A3<double>();
  }
  if (!casdiags.aact_am3.v.empty()) {
    casdiags.aact_am3 = A3<double>();
  }
  if (!casdiags.aact_an2.v.empty()) {
    casdiags.aact_an2 = A3<double>();
  }
  if (!casdiags.aact_am2.v.empty()) {
    casdiags.aact_am2 = A3<double>();
  }
  if (!casdiags.aact_an1.v.empty()) {
    casdiags.aact_an1 = A3<double>();
  }
  if (!casdiags.aact_am1.v.empty()) {
    casdiags.aact_am1 = A3<double>();
  }
  if (!casdiags.niics_i.v.empty()) {
    casdiags.niics_i = A3<double>();
  }
  if (!casdiags.niics_s.v.empty()) {
    casdiags.niics_s = A3<double>();
  }
  if (!casdiags.ngaci.v.empty()) {
    casdiags.ngaci = A3<double>();
  }
  if (!casdiags.pgaci.v.empty()) {
    casdiags.pgaci = A3<double>();
  }
  if (!casdiags.nidps.v.empty()) {
    casdiags.nidps = A3<double>();
  }
  if (!casdiags.pidps.v.empty()) {
    casdiags.pidps = A3<double>();
  }
  if (!casdiags.nraci_i.v.empty()) {
    casdiags.nraci_i = A3<double>();
  }
  if (!casdiags.nraci_r.v.empty()) {
    casdiags.nraci_r = A3<double>();
  }
  if (!casdiags.nraci_g.v.empty()) {
    casdiags.nraci_g = A3<double>();
  }
  if (!casdiags.praci_i.v.empty()) {
    casdiags.praci_i = A3<double>();
  }
  if (!casdiags.praci_r.v.empty()) {
    casdiags.praci_r = A3<double>();
  }
  if (!casdiags.praci_g.v.empty()) {
    casdiags.praci_g = A3<double>();
  }
  if (!casdiags.pihal.v.empty()) {
    casdiags.pihal = A3<double>();
  }
  if (!casdiags.ngmlt.v.empty()) {
    casdiags.ngmlt = A3<double>();
  }
  if (!casdiags.ngacw.v.empty()) {
    casdiags.ngacw = A3<double>();
  }
  if (!casdiags.nsmlt.v.empty()) {
    casdiags.nsmlt = A3<double>();
  }
  if (!casdiags.nimlt.v.empty()) {
    casdiags.nimlt = A3<double>();
  }
  if (!casdiags.nsacr.v.empty()) {
    casdiags.nsacr = A3<double>();
  }
  if (!casdiags.nsacw.v.empty()) {
    casdiags.nsacw = A3<double>();
  }
  if (!casdiags.niacw.v.empty()) {
    casdiags.niacw = A3<double>();
  }
  if (!casdiags.ngsub.v.empty()) {
    casdiags.ngsub = A3<double>();
  }
  if (!casdiags.ngacs.v.empty()) {
    casdiags.ngacs = A3<double>();
  }
  if (!casdiags.nsaci.v.empty()) {
    casdiags.nsaci = A3<double>();
  }
  if (!casdiags.nsaut.v.empty()) {
    casdiags.nsaut = A3<double>();
  }
  if (!casdiags.nssub.v.empty()) {
    casdiags.nssub = A3<double>();
  }
  if (!casdiags.nisub.v.empty()) {
    casdiags.nisub = A3<double>();
  }
  if (!casdiags.nrevp.v.empty()) {
    casdiags.nrevp = A3<double>();
  }
  if (!casdiags.nsedr.v.empty()) {
    casdiags.nsedr = A3<double>();
  }
  if (!casdiags.nracr.v.empty()) {
    casdiags.nracr = A3<double>();
  }
  if (!casdiags.nracw.v.empty()) {
    casdiags.nracw = A3<double>();
  }
  if (!casdiags.nsedl.v.empty()) {
    casdiags.nsedl = A3<double>();
  }
  if (!casdiags.nraut.v.empty()) {
    casdiags.nraut = A3<double>();
  }
  if (!casdiags.nihal.v.empty()) {
    casdiags.nihal = A3<double>();
  }
  if (!casdiags.nhomr.v.empty()) {
    casdiags.nhomr = A3<double>();
  }
  if (!casdiags.phomr.v.empty()) {
    casdiags.phomr = A3<double>();
  }
  if (!casdiags.pcond.v.empty()) {
    casdiags.pcond = A3<double>();
  }
  if (!casdiags.psedl.v.empty()) {
    casdiags.psedl = A3<double>();
  }
  if (!casdiags.nsedg.v.empty()) {
    casdiags.nsedg = A3<double>();
  }
  if (!casdiags.psedg.v.empty()) {
    casdiags.psedg = A3<double>();
  }
  if (!casdiags.psedr.v.empty()) {
    casdiags.psedr = A3<double>();
  }
  if (!casdiags.nseds.v.empty()) {
    casdiags.nseds = A3<double>();
  }
  if (!casdiags.pseds.v.empty()) {
    casdiags.pseds = A3<double>();
  }
  if (!casdiags.nsedi.v.empty()) {
    casdiags.nsedi = A3<double>();
  }
  if (!casdiags.psedi.v.empty()) {
    casdiags.psedi = A3<double>();
  }
  if (!casdiags.pgsub.v.empty()) {
    casdiags.pgsub = A3<double>();
  }
  if (!casdiags.pgmlt.v.empty()) {
    casdiags.pgmlt = A3<double>();
  }
  if (!casdiags.pgacs.v.empty()) {
    casdiags.pgacs = A3<double>();
  }
  if (!casdiags.pgacw.v.empty()) {
    casdiags.pgacw = A3<double>();
  }
  if (!casdiags.prevp.v.empty()) {
    casdiags.prevp = A3<double>();
  }
  if (!casdiags.pracr.v.empty()) {
    casdiags.pracr = A3<double>();
  }
  if (!casdiags.pracw.v.empty()) {
    casdiags.pracw = A3<double>();
  }
  if (!casdiags.praut.v.empty()) {
    casdiags.praut = A3<double>();
  }
  if (!casdiags.psaci.v.empty()) {
    casdiags.psaci = A3<double>();
  }
  if (!casdiags.psaut.v.empty()) {
    casdiags.psaut = A3<double>();
  }
  if (!casdiags.psmlt.v.empty()) {
    casdiags.psmlt = A3<double>();
  }
  if (!casdiags.pimlt.v.empty()) {
    casdiags.pimlt = A3<double>();
  }
  if (!casdiags.pssub.v.empty()) {
    casdiags.pssub = A3<double>();
  }
  if (!casdiags.pisub.v.empty()) {
    casdiags.pisub = A3<double>();
  }
  if (!casdiags.psacr.v.empty()) {
    casdiags.psacr = A3<double>();
  }
  if (!casdiags.psacw.v.empty()) {
    casdiags.psacw = A3<double>();
  }
  if (!casdiags.piacw.v.empty()) {
    casdiags.piacw = A3<double>();
  }
  if (!casdiags.psdep.v.empty()) {
    casdiags.psdep = A3<double>();
  }
  if (!casdiags.pidep.v.empty()) {
    casdiags.pidep = A3<double>();
  }
  if (!casdiags.ninuc.v.empty()) {
    casdiags.ninuc = A3<double>();
  }
  if (!casdiags.pinuc.v.empty()) {
    casdiags.pinuc = A3<double>();
    casdiags.l_pinuc = false;
  }
  if (!casdiags.nhomc.v.empty()) {
    casdiags.nhomc = A3<double>();
  }
  if (!casdiags.phomc.v.empty()) {
    casdiags.phomc = A3<double>();
  }
  if (casdiags.l_hail) {
    if (!casdiags.hail_precip_rate.v.empty()) {
      casdiags.hail_precip_rate = A2<double>();
    }
    if (!casdiags.hail_flag_sfc.v.empty()) {
      casdiags.hail_flag_sfc = A2<double>();
    }
    if (!casdiags.hail_d_max_sfc.v.empty()) {
      casdiags.hail_d_max_sfc = A2<double>();
    }
  }
  if (casdiags.l_radar) {
    if (!casdiags.dbz_r.v.empty()) {
      casdiags.dbz_r = A3<double>();
    }
    if (!casdiags.dbz_l.v.empty()) {
      casdiags.dbz_l = A3<double>();
    }
    if (!casdiags.dbz_s.v.empty()) {
      casdiags.dbz_s = A3<double>();
    }
    if (!casdiags.dbz_i.v.empty()) {
      casdiags.dbz_i = A3<double>();
    }
    if (!casdiags.dbz_g.v.empty()) {
      casdiags.dbz_g = A3<double>();
    }
    if (!casdiags.dbz_tot.v.empty()) {
      casdiags.dbz_tot = A3<double>();
    }
  }
  if (!casdiags.surfacegraupr.v.empty()) {
    casdiags.surfacegraupr = A2<double>();
  }
  if (!casdiags.surfacesnowr.v.empty()) {
    casdiags.surfacesnowr = A2<double>();
  }
  if (!casdiags.surfacerainr.v.empty()) {
    casdiags.surfacerainr = A2<double>();
  }
  if (!casdiags.surfacecloudr.v.empty()) {
    casdiags.surfacecloudr = A2<double>();
  }
  if (!casdiags.precip.v.empty()) {
    casdiags.precip = A2<double>();
  }
  casdiags.l_process_rates = false;
  casdiags.l_tendency_dg = false;
  casdiags.l_radar = false;
  casdiags.l_hail = false;
}

}  // namespace lfric::physics::casim
