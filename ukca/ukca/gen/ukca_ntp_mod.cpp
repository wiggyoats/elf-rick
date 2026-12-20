// ukca_ntp_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_ntp_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_fieldname_mod.hpp"
#include "physics/ukca/modules/ukca_ntp_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/modules/ukca_mode_setup.hpp"
#include "physics/ukca/gen/ukca_fieldname_mod.hpp"

namespace lfric::physics::uk {

// ntp_init (ukca_ntp_mod.f90 lines 254-629)
void ntp_init() {
  using ukca_fieldname_mod::fldname_dhpr12o2;
  using ukca_fieldname_mod::fldname_ru10ao2;
  using ukca_fieldname_mod::fldname_maco3;
  using ukca_fieldname_mod::fldname_rtx22o2;
  using ukca_fieldname_mod::fldname_rtx24o2;
  using ukca_fieldname_mod::fldname_nrtx28o2;
  using ukca_fieldname_mod::fldname_rtx28o2;
  using ukca_fieldname_mod::fldname_rtn10o2;
  using ukca_fieldname_mod::fldname_rtn14o2;
  using ukca_fieldname_mod::fldname_rtn23o2;
  using ukca_fieldname_mod::fldname_rtn24o2;
  using ukca_fieldname_mod::fldname_rtn25o2;
  using ukca_fieldname_mod::fldname_rtn26o2;
  using ukca_fieldname_mod::fldname_nrtn28o2;
  using ukca_fieldname_mod::fldname_rtn28o2;
  using ukca_fieldname_mod::fldname_nru12o2;
  using ukca_fieldname_mod::fldname_nru14o2;
  using ukca_fieldname_mod::fldname_nrn12o2;
  using ukca_fieldname_mod::fldname_nrn9o2;
  using ukca_fieldname_mod::fldname_nrn6o2;
  using ukca_fieldname_mod::fldname_ru10o2;
  using ukca_fieldname_mod::fldname_ru12o2;
  using ukca_fieldname_mod::fldname_ru14o2;
  using ukca_fieldname_mod::fldname_rn17o2;
  using ukca_fieldname_mod::fldname_rn14o2;
  using ukca_fieldname_mod::fldname_rn11o2;
  using ukca_fieldname_mod::fldname_rn8o2;
  using ukca_fieldname_mod::fldname_hoch2co3;
  using ukca_fieldname_mod::fldname_rn18ao2;
  using ukca_fieldname_mod::fldname_rn15ao2;
  using ukca_fieldname_mod::fldname_rn18o2;
  using ukca_fieldname_mod::fldname_rn15o2;
  using ukca_fieldname_mod::fldname_rn12o2;
  using ukca_fieldname_mod::fldname_rn9o2;
  using ukca_fieldname_mod::fldname_hoch2ch2o2;
  using ukca_fieldname_mod::fldname_ra19co2;
  using ukca_fieldname_mod::fldname_ra19ao2;
  using ukca_fieldname_mod::fldname_ra16o2;
  using ukca_fieldname_mod::fldname_ra13o2;
  using ukca_fieldname_mod::fldname_rn16ao2;
  using ukca_fieldname_mod::fldname_rn13ao2;
  using ukca_fieldname_mod::fldname_rn19o2;
  using ukca_fieldname_mod::fldname_rn16o2;
  using ukca_fieldname_mod::fldname_rn13o2;
  using ukca_fieldname_mod::fldname_rn10o2;
  using ukca_fieldname_mod::fldname_n_activ_sum;
  using ukca_fieldname_mod::fldname_macro2;
  using ukca_fieldname_mod::fldname_iso2;
  using ukca_fieldname_mod::fldname_surfarea;
  using ukca_fieldname_mod::fldname_cdnc;
  using ukca_fieldname_mod::fldname_ho2s;
  using ukca_fieldname_mod::fldname_ohs;
  using ukca_fieldname_mod::fldname_o1ds;
  using ukca_fieldname_mod::fldname_o3ps;
  using ukca_fieldname_mod::fldname_het_ho2;
  using ukca_fieldname_mod::fldname_het_n2o5;
  using ukca_fieldname_mod::fldname_tolp1;
  using ukca_fieldname_mod::fldname_hoipo2;
  using ukca_fieldname_mod::fldname_homvko2;
  using ukca_fieldname_mod::fldname_memald1;
  using ukca_fieldname_mod::fldname_oxyl1;
  using ukca_fieldname_mod::fldname_hoc3h6o2;
  using ukca_fieldname_mod::fldname_hoc2h4o2;
  using ukca_fieldname_mod::fldname_meko2;
  using ukca_fieldname_mod::fldname_mecoch2oo;
  using ukca_fieldname_mod::fldname_mecoc2oo;
  using ukca_fieldname_mod::fldname_etco3;
  using ukca_fieldname_mod::fldname_i_proo;
  using ukca_fieldname_mod::fldname_s_buoo;
  using ukca_fieldname_mod::fldname_n_proo;
  using ukca_fieldname_mod::fldname_meco3;
  using ukca_fieldname_mod::fldname_etoo;
  using ukca_fieldname_mod::fldname_meoo;
  using ukca_fieldname_mod::fldname_hcl;
  using ukca_fieldname_mod::fldname_ho2;
  using ukca_fieldname_mod::fldname_bro;
  using ukca_fieldname_mod::fldname_oh;
  using ukca_fieldname_mod::fldname_no2;
  using ukca_fieldname_mod::fldname_o1d;
  using ukca_fieldname_mod::fldname_o3p;
  using ukca_fieldname_mod::fldname_drydiam_nuc_sol;
  using ukca_fieldname_mod::fldname_drydiam_ait_sol;
  using ukca_fieldname_mod::fldname_drydiam_acc_sol;
  using ukca_fieldname_mod::fldname_drydiam_cor_sol;
  using ukca_fieldname_mod::fldname_drydiam_ait_insol;
  using ukca_fieldname_mod::fldname_drydiam_acc_insol;
  using ukca_fieldname_mod::fldname_drydiam_cor_insol;
  using ukca_fieldname_mod::fldname_drydiam_sup_insol;
  using ukca_fieldname_mod::fldname_wetdiam_ait_sol;
  using ukca_fieldname_mod::fldname_wetdiam_acc_sol;
  using ukca_fieldname_mod::fldname_wetdiam_cor_sol;
  using ukca_fieldname_mod::fldname_aerdens_ait_sol;
  using ukca_fieldname_mod::fldname_aerdens_acc_sol;
  using ukca_fieldname_mod::fldname_aerdens_cor_sol;
  using ukca_fieldname_mod::fldname_aerdens_ait_insol;
  using ukca_fieldname_mod::fldname_aerdens_acc_insol;
  using ukca_fieldname_mod::fldname_aerdens_cor_insol;
  using ukca_fieldname_mod::fldname_aerdens_sup_insol;
  using ukca_fieldname_mod::fldname_pvol_su_ait_sol;
  using ukca_fieldname_mod::fldname_pvol_bc_ait_sol;
  using ukca_fieldname_mod::fldname_pvol_oc_ait_sol;
  using ukca_fieldname_mod::fldname_pvol_so_ait_sol;
  using ukca_fieldname_mod::fldname_pvol_no3_ait_sol;
  using ukca_fieldname_mod::fldname_pvol_nh4_ait_sol;
  using ukca_fieldname_mod::fldname_pvol_mp_ait_sol;
  using ukca_fieldname_mod::fldname_pvol_h2o_ait_sol;
  using ukca_fieldname_mod::fldname_pvol_su_acc_sol;
  using ukca_fieldname_mod::fldname_pvol_bc_acc_sol;
  using ukca_fieldname_mod::fldname_pvol_oc_acc_sol;
  using ukca_fieldname_mod::fldname_pvol_ss_acc_sol;
  using ukca_fieldname_mod::fldname_pvol_no3_acc_sol;
  using ukca_fieldname_mod::fldname_pvol_nh4_acc_sol;
  using ukca_fieldname_mod::fldname_pvol_du_acc_sol;
  using ukca_fieldname_mod::fldname_pvol_so_acc_sol;
  using ukca_fieldname_mod::fldname_pvol_mp_acc_sol;
  using ukca_fieldname_mod::fldname_pvol_h2o_acc_sol;
  using ukca_fieldname_mod::fldname_pvol_su_cor_sol;
  using ukca_fieldname_mod::fldname_pvol_bc_cor_sol;
  using ukca_fieldname_mod::fldname_pvol_oc_cor_sol;
  using ukca_fieldname_mod::fldname_pvol_ss_cor_sol;
  using ukca_fieldname_mod::fldname_pvol_no3_cor_sol;
  using ukca_fieldname_mod::fldname_pvol_nh4_cor_sol;
  using ukca_fieldname_mod::fldname_pvol_du_cor_sol;
  using ukca_fieldname_mod::fldname_pvol_so_cor_sol;
  using ukca_fieldname_mod::fldname_pvol_mp_cor_sol;
  using ukca_fieldname_mod::fldname_pvol_h2o_cor_sol;
  using ukca_fieldname_mod::fldname_pvol_bc_ait_insol;
  using ukca_fieldname_mod::fldname_pvol_oc_ait_insol;
  using ukca_fieldname_mod::fldname_pvol_mp_ait_insol;
  using ukca_fieldname_mod::fldname_pvol_du_acc_insol;
  using ukca_fieldname_mod::fldname_pvol_mp_acc_insol;
  using ukca_fieldname_mod::fldname_pvol_du_cor_insol;
  using ukca_fieldname_mod::fldname_pvol_mp_cor_insol;
  using ukca_fieldname_mod::fldname_pvol_nn_acc_sol;
  using ukca_fieldname_mod::fldname_pvol_nn_cor_sol;
  using ukca_fieldname_mod::fldname_pvol_mp_sup_insol;
  using ukca_fieldname_mod::fldname_pvol_du_sup_insol;
  using ukca_ntp_mod::dim_ntp;
  using ukca_ntp_mod::all_ntp;
  using ukca_ntp_mod::l_all_ntp_available;
  using ukca_ntp_mod::ntp_varnames;
  const std::string uninitialised_name = "Not set!!!!!!!!!!!!!";
  const std::string routinename = "NTP_INIT";
  [[maybe_unused]] int n_reqvar = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int errcode = uninit_value<int>();
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  for (int _i1 = 1; _i1 <= (137); ++_i1)
    all_ntp(_i1).varname = uninitialised_name;
  for (int _i2 = 1; _i2 <= (137); ++_i2)
    all_ntp(_i2).l_required = false;
  add_ntp_item(std::string(fldname_rtx22o2));
  add_ntp_item(std::string(fldname_rtx24o2));
  add_ntp_item(std::string(fldname_nrtx28o2));
  add_ntp_item(std::string(fldname_rtx28o2));
  add_ntp_item(std::string(fldname_rtn10o2));
  add_ntp_item(std::string(fldname_rtn14o2));
  add_ntp_item(std::string(fldname_rtn23o2));
  add_ntp_item(std::string(fldname_rtn24o2));
  add_ntp_item(std::string(fldname_rtn25o2));
  add_ntp_item(std::string(fldname_rtn26o2));
  add_ntp_item(std::string(fldname_nrtn28o2));
  add_ntp_item(std::string(fldname_rtn28o2));
  add_ntp_item(std::string(fldname_nru12o2));
  add_ntp_item(std::string(fldname_nru14o2));
  add_ntp_item(std::string(fldname_nrn12o2));
  add_ntp_item(std::string(fldname_nrn9o2));
  add_ntp_item(std::string(fldname_nrn6o2));
  add_ntp_item(std::string(fldname_ru10o2));
  add_ntp_item(std::string(fldname_ru12o2));
  add_ntp_item(std::string(fldname_ru14o2));
  add_ntp_item(std::string(fldname_rn17o2));
  add_ntp_item(std::string(fldname_rn14o2));
  add_ntp_item(std::string(fldname_rn11o2));
  add_ntp_item(std::string(fldname_rn8o2));
  add_ntp_item(std::string(fldname_hoch2co3));
  add_ntp_item(std::string(fldname_rn18ao2));
  add_ntp_item(std::string(fldname_rn15ao2));
  add_ntp_item(std::string(fldname_rn18o2));
  add_ntp_item(std::string(fldname_rn15o2));
  add_ntp_item(std::string(fldname_rn12o2));
  add_ntp_item(std::string(fldname_rn9o2));
  add_ntp_item(std::string(fldname_hoch2ch2o2));
  add_ntp_item(std::string(fldname_ra19co2));
  add_ntp_item(std::string(fldname_ra19ao2));
  add_ntp_item(std::string(fldname_ra16o2));
  add_ntp_item(std::string(fldname_ra13o2));
  add_ntp_item(std::string(fldname_rn16ao2));
  add_ntp_item(std::string(fldname_rn13ao2));
  add_ntp_item(std::string(fldname_rn19o2));
  add_ntp_item(std::string(fldname_rn16o2));
  add_ntp_item(std::string(fldname_rn13o2));
  add_ntp_item(std::string(fldname_rn10o2));
  add_ntp_item(std::string(fldname_n_activ_sum));
  add_ntp_item(std::string(fldname_macro2));
  add_ntp_item(std::string(fldname_iso2));
  add_ntp_item(std::string(fldname_surfarea));
  add_ntp_item(std::string(fldname_cdnc));
  add_ntp_item(std::string(fldname_ho2s));
  add_ntp_item(std::string(fldname_ohs));
  add_ntp_item(std::string(fldname_o1ds));
  add_ntp_item(std::string(fldname_o3ps));
  add_ntp_item(std::string(fldname_het_ho2));
  add_ntp_item(std::string(fldname_het_n2o5));
  add_ntp_item(std::string(fldname_tolp1));
  add_ntp_item(std::string(fldname_hoipo2));
  add_ntp_item(std::string(fldname_homvko2));
  add_ntp_item(std::string(fldname_memald1));
  add_ntp_item(std::string(fldname_oxyl1));
  add_ntp_item(std::string(fldname_hoc3h6o2));
  add_ntp_item(std::string(fldname_hoc2h4o2));
  add_ntp_item(std::string(fldname_meko2));
  add_ntp_item(std::string(fldname_mecoch2oo));
  add_ntp_item(std::string(fldname_mecoc2oo));
  add_ntp_item(std::string(fldname_etco3));
  add_ntp_item(std::string(fldname_i_proo));
  add_ntp_item(std::string(fldname_s_buoo));
  add_ntp_item(std::string(fldname_n_proo));
  add_ntp_item(std::string(fldname_meco3));
  add_ntp_item(std::string(fldname_etoo));
  add_ntp_item(std::string(fldname_meoo));
  add_ntp_item(std::string(fldname_hcl));
  add_ntp_item(std::string(fldname_ho2));
  add_ntp_item(std::string(fldname_bro));
  add_ntp_item(std::string(fldname_oh));
  add_ntp_item(std::string(fldname_no2));
  add_ntp_item(std::string(fldname_o1d));
  add_ntp_item(std::string(fldname_o3p));
  add_ntp_item(std::string(fldname_dhpr12o2));
  add_ntp_item(std::string(fldname_ru10ao2));
  add_ntp_item(std::string(fldname_maco3));
  add_ntp_item(std::string(fldname_drydiam_nuc_sol));
  add_ntp_item(std::string(fldname_drydiam_ait_sol));
  add_ntp_item(std::string(fldname_drydiam_acc_sol));
  add_ntp_item(std::string(fldname_drydiam_cor_sol));
  add_ntp_item(std::string(fldname_drydiam_ait_insol));
  add_ntp_item(std::string(fldname_drydiam_acc_insol));
  add_ntp_item(std::string(fldname_drydiam_cor_insol));
  add_ntp_item(std::string(fldname_drydiam_sup_insol));
  add_ntp_item(std::string(fldname_wetdiam_ait_sol));
  add_ntp_item(std::string(fldname_wetdiam_acc_sol));
  add_ntp_item(std::string(fldname_wetdiam_cor_sol));
  add_ntp_item(std::string(fldname_aerdens_ait_sol));
  add_ntp_item(std::string(fldname_aerdens_acc_sol));
  add_ntp_item(std::string(fldname_aerdens_cor_sol));
  add_ntp_item(std::string(fldname_aerdens_ait_insol));
  add_ntp_item(std::string(fldname_aerdens_acc_insol));
  add_ntp_item(std::string(fldname_aerdens_cor_insol));
  add_ntp_item(std::string(fldname_aerdens_sup_insol));
  add_ntp_item(std::string(fldname_pvol_su_ait_sol));
  add_ntp_item(std::string(fldname_pvol_bc_ait_sol));
  add_ntp_item(std::string(fldname_pvol_oc_ait_sol));
  add_ntp_item(std::string(fldname_pvol_so_ait_sol));
  add_ntp_item(std::string(fldname_pvol_no3_ait_sol));
  add_ntp_item(std::string(fldname_pvol_nh4_ait_sol));
  add_ntp_item(std::string(fldname_pvol_mp_ait_sol));
  add_ntp_item(std::string(fldname_pvol_h2o_ait_sol));
  add_ntp_item(std::string(fldname_pvol_su_acc_sol));
  add_ntp_item(std::string(fldname_pvol_bc_acc_sol));
  add_ntp_item(std::string(fldname_pvol_oc_acc_sol));
  add_ntp_item(std::string(fldname_pvol_ss_acc_sol));
  add_ntp_item(std::string(fldname_pvol_no3_acc_sol));
  add_ntp_item(std::string(fldname_pvol_nh4_acc_sol));
  add_ntp_item(std::string(fldname_pvol_nn_acc_sol));
  add_ntp_item(std::string(fldname_pvol_du_acc_sol));
  add_ntp_item(std::string(fldname_pvol_so_acc_sol));
  add_ntp_item(std::string(fldname_pvol_mp_acc_sol));
  add_ntp_item(std::string(fldname_pvol_h2o_acc_sol));
  add_ntp_item(std::string(fldname_pvol_su_cor_sol));
  add_ntp_item(std::string(fldname_pvol_bc_cor_sol));
  add_ntp_item(std::string(fldname_pvol_oc_cor_sol));
  add_ntp_item(std::string(fldname_pvol_ss_cor_sol));
  add_ntp_item(std::string(fldname_pvol_no3_cor_sol));
  add_ntp_item(std::string(fldname_pvol_nh4_cor_sol));
  add_ntp_item(std::string(fldname_pvol_nn_cor_sol));
  add_ntp_item(std::string(fldname_pvol_du_cor_sol));
  add_ntp_item(std::string(fldname_pvol_so_cor_sol));
  add_ntp_item(std::string(fldname_pvol_mp_cor_sol));
  add_ntp_item(std::string(fldname_pvol_h2o_cor_sol));
  add_ntp_item(std::string(fldname_pvol_bc_ait_insol));
  add_ntp_item(std::string(fldname_pvol_oc_ait_insol));
  add_ntp_item(std::string(fldname_pvol_mp_ait_insol));
  add_ntp_item(std::string(fldname_pvol_du_acc_insol));
  add_ntp_item(std::string(fldname_pvol_mp_acc_insol));
  add_ntp_item(std::string(fldname_pvol_du_cor_insol));
  add_ntp_item(std::string(fldname_pvol_mp_cor_insol));
  add_ntp_item(std::string(fldname_pvol_mp_sup_insol));
  add_ntp_item(std::string(fldname_pvol_du_sup_insol));
  if ([&]() { for (int _i3 = 1; _i3 <= (137); ++_i3) if ((fstreq(std::string(all_ntp(_i3).varname), std::string(uninitialised_name)))) return true; return false; }()) {
    throw std::runtime_error("ntp_init: lines 602-607 not ported (not run in the BOMEX reference)");
  }
  n_reqvar = 0;
  { const int _e4 = dim_ntp;
  for (i = 1; i <= _e4; ++i) {
    if (all_ntp(i).l_required) n_reqvar = (n_reqvar + 1);
  } }
  ntp_varnames = A1<std::string>(1, n_reqvar);
  j = 0;
  { const int _e5 = dim_ntp;
  for (i = 1; i <= _e5; ++i) {
    if (all_ntp(i).l_required) {
      j = (j + 1);
      ntp_varnames(j) = all_ntp(i).varname;
    }
  } }
  l_all_ntp_available = true;
}

// ukca_get_ntp_varlist (ukca_ntp_mod.f90 lines 961-999)
void ukca_get_ntp_varlist(V1<std::string>& ntp_varnames_ptr, int& error_code, std::string* error_message_p, std::string* error_routine_p) {
  using ukca_ntp_mod::l_all_ntp_available;
  using ukca_ntp_mod::ntp_varnames;
  const std::string routinename = "UKCA_GET_NTP_VARLIST";
  error_code = 0;
  if ((error_message_p != nullptr)) (*error_message_p) = "";
  if ((error_routine_p != nullptr)) (*error_routine_p) = "";
  if ((!l_all_ntp_available)) {
    throw std::runtime_error("ukca_get_ntp_varlist: lines 989-994 not ported (not run in the BOMEX reference)");
  }
  ntp_varnames_ptr = ntp_varnames.view();
}

// add_ntp_item (ukca_ntp_mod.f90 lines 632-677)
void add_ntp_item(std::string varname) {
  using ukca_ntp_mod::dim_ntp;
  using ukca_ntp_mod::all_ntp;
  const std::string routinename = "ADD_NTP_ITEM";
  std::string cmessage;
  static int ntp_index = 0;
  [[maybe_unused]] int errcode = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  ntp_index = (ntp_index + 1);
  if ((ntp_index > dim_ntp)) {
    throw std::runtime_error("add_ntp_item: lines 665-667 not ported (not run in the BOMEX reference)");
  }
  all_ntp(ntp_index).varname = varname;
  all_ntp(ntp_index).l_required = ntp_req(std::string(varname));
}

// ntp_copy_in_3d (ukca_ntp_mod.f90 lines 1113-1226)
void ntp_copy_in_3d(int* error_code_ptr, A4<double>& ntp_data, int row_length, int rows, int model_levels, std::string* error_message_p, std::string* error_routine_p) {
  using ukca_ntp_mod::dim_ntp;
  using ukca_ntp_mod::all_ntp;
  using ukca_ntp_mod::l_all_ntp_available;
  const std::string routinename = "NTP_COPY_IN_3D";
  [[maybe_unused]] int n_reqvar = uninit_value<int>();
  [[maybe_unused]] int n_data = uninit_value<int>();
  [[maybe_unused]] int i_ntp = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  (*error_code_ptr) = 0;
  if ((error_message_p != nullptr)) (*error_message_p) = "";
  if ((error_routine_p != nullptr)) (*error_routine_p) = "";
  if ((!l_all_ntp_available)) {
    throw std::runtime_error("ntp_copy_in_3d: lines 1161-1167 not ported (not run in the BOMEX reference)");
  }
  n_reqvar = 0;
  { const int _e1 = dim_ntp;
  for (i = 1; i <= _e1; ++i) {
    if (all_ntp(i).l_required) n_reqvar = (n_reqvar + 1);
  } }
  if (ntp_data.allocated()) {
    n_data = ntp_data.size(4);
  } else {
    n_data = 0;
  }
  if ((n_data != n_reqvar)) {
    throw std::runtime_error("ntp_copy_in_3d: lines 1181-1187 not ported (not run in the BOMEX reference)");
  }
  if ((n_reqvar > 0)) {
    if (((((((ntp_data.lb(1) > 1) || (ntp_data.ub(1) < row_length)) || (ntp_data.lb(2) > 1)) || (ntp_data.ub(2) < rows)) || (ntp_data.lb(3) > 1)) || (ntp_data.ub(3) < model_levels))) {
      throw std::runtime_error("ntp_copy_in_3d: lines 1200-1207 not ported (not run in the BOMEX reference)");
    }
    i_ntp = 0;
    { const int _e2 = dim_ntp;
    for (i = 1; i <= _e2; ++i) {
      if (all_ntp(i).l_required) {
        i_ntp = (i_ntp + 1);
        all_ntp(i).data_3d = A3<double>(1, row_length, 1, rows, 1, model_levels);
        for (int _i5 = all_ntp(i).data_3d.lb(3); _i5 <= all_ntp(i).data_3d.ub(3); ++_i5)
          for (int _i4 = all_ntp(i).data_3d.lb(2); _i4 <= all_ntp(i).data_3d.ub(2); ++_i4)
            for (int _i3 = all_ntp(i).data_3d.lb(1); _i3 <= all_ntp(i).data_3d.ub(1); ++_i3)
              all_ntp(i).data_3d(_i3, _i4, _i5) = ntp_data((_i3 - (all_ntp(i).data_3d.lb(1)) + (1)), (_i4 - (all_ntp(i).data_3d.lb(2)) + (1)), (_i5 - (all_ntp(i).data_3d.lb(3)) + (1)), i_ntp);
      }
    } }
  }
}

// ntp_copy_out_3d (ukca_ntp_mod.f90 lines 1266-1303)
void ntp_copy_out_3d(int row_length, int rows, int model_levels, A4<double>& ntp_data) {
  using ukca_ntp_mod::dim_ntp;
  using ukca_ntp_mod::all_ntp;
  const std::string routinename = "NTP_COPY_OUT_3D";
  [[maybe_unused]] int i_ntp = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  i_ntp = 0;
  { const int _e1 = dim_ntp;
  for (i = 1; i <= _e1; ++i) {
    if (all_ntp(i).l_required) {
      i_ntp = (i_ntp + 1);
      for (int _i4 = 1; _i4 <= model_levels; ++_i4)
        for (int _i3 = 1; _i3 <= rows; ++_i3)
          for (int _i2 = 1; _i2 <= row_length; ++_i2)
            ntp_data(_i2, _i3, _i4, i_ntp) = all_ntp(i).data_3d((_i2 - (1) + (all_ntp(i).data_3d.lb(1))), (_i3 - (1) + (all_ntp(i).data_3d.lb(2))), (_i4 - (1) + (all_ntp(i).data_3d.lb(3))));
    }
  } }
}

// ntp_dealloc (ukca_ntp_mod.f90 lines 1350-1373)
void ntp_dealloc() {
  using ukca_ntp_mod::all_ntp;
  const std::string routinename = "NTP_DEALLOC";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = ((((137)) - (1) + 1));
  for (i = 1; i <= _e1; ++i) {
    if (all_ntp(i).data_3d.allocated()) all_ntp(i).data_3d = decltype(all_ntp(i).data_3d)();
  } }
}

// ntp_req (ukca_ntp_mod.f90 lines 680-958)
lg ntp_req(std::string varname) {
  using asad_mod::nadvt;
  using asad_mod::o1d_in_ss;
  using asad_mod::o3p_in_ss;
  using ukca_config_specification_mod::ukca_config;
  using ukca_config_specification_mod::glomap_config;
  using ukca_config_specification_mod::i_ukca_activation_arg;
  using ukca_config_specification_mod::i_ukca_activation_jones;
  using ukca_config_specification_mod::int_method_be_explicit;
  using ukca_config_specification_mod::glomap_variables;
  using ukca_mode_setup::mode_nuc_sol;
  using ukca_mode_setup::mode_ait_sol;
  using ukca_mode_setup::mode_acc_sol;
  using ukca_mode_setup::mode_cor_sol;
  using ukca_mode_setup::mode_ait_insol;
  using ukca_mode_setup::mode_acc_insol;
  using ukca_mode_setup::mode_cor_insol;
  using ukca_mode_setup::mode_sup_insol;
  using ukca_mode_setup::cp_su;
  using ukca_mode_setup::cp_bc;
  using ukca_mode_setup::cp_oc;
  using ukca_mode_setup::cp_cl;
  using ukca_mode_setup::cp_no3;
  using ukca_mode_setup::cp_du;
  using ukca_mode_setup::cp_so;
  using ukca_mode_setup::cp_nh4;
  using ukca_mode_setup::cp_nn;
  using ukca_mode_setup::cp_mp;
  using ukca_fieldname_mod::fldname_n_activ_sum;
  using ukca_fieldname_mod::fldname_surfarea;
  using ukca_fieldname_mod::fldname_cdnc;
  using ukca_fieldname_mod::fldname_het_ho2;
  using ukca_fieldname_mod::fldname_het_n2o5;
  using ukca_fieldname_mod::fldname_hcl;
  using ukca_fieldname_mod::fldname_bro;
  using ukca_fieldname_mod::fldname_no2;
  using ukca_fieldname_mod::fldname_o1d;
  using ukca_fieldname_mod::fldname_o3p;
  using ukca_fieldname_mod::fldname_drydiam_nuc_sol;
  using ukca_fieldname_mod::fldname_drydiam_ait_sol;
  using ukca_fieldname_mod::fldname_drydiam_acc_sol;
  using ukca_fieldname_mod::fldname_drydiam_cor_sol;
  using ukca_fieldname_mod::fldname_drydiam_ait_insol;
  using ukca_fieldname_mod::fldname_drydiam_acc_insol;
  using ukca_fieldname_mod::fldname_drydiam_cor_insol;
  using ukca_fieldname_mod::fldname_drydiam_sup_insol;
  using ukca_fieldname_mod::fldname_wetdiam_ait_sol;
  using ukca_fieldname_mod::fldname_wetdiam_acc_sol;
  using ukca_fieldname_mod::fldname_wetdiam_cor_sol;
  using ukca_fieldname_mod::fldname_aerdens_ait_sol;
  using ukca_fieldname_mod::fldname_aerdens_acc_sol;
  using ukca_fieldname_mod::fldname_aerdens_cor_sol;
  using ukca_fieldname_mod::fldname_aerdens_ait_insol;
  using ukca_fieldname_mod::fldname_aerdens_acc_insol;
  using ukca_fieldname_mod::fldname_aerdens_cor_insol;
  using ukca_fieldname_mod::fldname_aerdens_sup_insol;
  using ukca_fieldname_mod::fldname_pvol_su_ait_sol;
  using ukca_fieldname_mod::fldname_pvol_bc_ait_sol;
  using ukca_fieldname_mod::fldname_pvol_oc_ait_sol;
  using ukca_fieldname_mod::fldname_pvol_so_ait_sol;
  using ukca_fieldname_mod::fldname_pvol_no3_ait_sol;
  using ukca_fieldname_mod::fldname_pvol_nh4_ait_sol;
  using ukca_fieldname_mod::fldname_pvol_mp_ait_sol;
  using ukca_fieldname_mod::fldname_pvol_h2o_ait_sol;
  using ukca_fieldname_mod::fldname_pvol_su_acc_sol;
  using ukca_fieldname_mod::fldname_pvol_bc_acc_sol;
  using ukca_fieldname_mod::fldname_pvol_oc_acc_sol;
  using ukca_fieldname_mod::fldname_pvol_ss_acc_sol;
  using ukca_fieldname_mod::fldname_pvol_no3_acc_sol;
  using ukca_fieldname_mod::fldname_pvol_nh4_acc_sol;
  using ukca_fieldname_mod::fldname_pvol_du_acc_sol;
  using ukca_fieldname_mod::fldname_pvol_so_acc_sol;
  using ukca_fieldname_mod::fldname_pvol_mp_acc_sol;
  using ukca_fieldname_mod::fldname_pvol_h2o_acc_sol;
  using ukca_fieldname_mod::fldname_pvol_su_cor_sol;
  using ukca_fieldname_mod::fldname_pvol_bc_cor_sol;
  using ukca_fieldname_mod::fldname_pvol_oc_cor_sol;
  using ukca_fieldname_mod::fldname_pvol_ss_cor_sol;
  using ukca_fieldname_mod::fldname_pvol_no3_cor_sol;
  using ukca_fieldname_mod::fldname_pvol_nh4_cor_sol;
  using ukca_fieldname_mod::fldname_pvol_du_cor_sol;
  using ukca_fieldname_mod::fldname_pvol_so_cor_sol;
  using ukca_fieldname_mod::fldname_pvol_mp_cor_sol;
  using ukca_fieldname_mod::fldname_pvol_h2o_cor_sol;
  using ukca_fieldname_mod::fldname_pvol_bc_ait_insol;
  using ukca_fieldname_mod::fldname_pvol_oc_ait_insol;
  using ukca_fieldname_mod::fldname_pvol_mp_ait_insol;
  using ukca_fieldname_mod::fldname_pvol_du_acc_insol;
  using ukca_fieldname_mod::fldname_pvol_mp_acc_insol;
  using ukca_fieldname_mod::fldname_pvol_du_cor_insol;
  using ukca_fieldname_mod::fldname_pvol_mp_cor_insol;
  using ukca_fieldname_mod::fldname_pvol_nn_acc_sol;
  using ukca_fieldname_mod::fldname_pvol_nn_cor_sol;
  using ukca_fieldname_mod::fldname_pvol_mp_sup_insol;
  using ukca_fieldname_mod::fldname_pvol_du_sup_insol;
  const std::string routinename = "NTP_REQ";
  [[maybe_unused]] V2<lg> component;
  [[maybe_unused]] V1<lg> mode;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  lg ntp_req = uninit_value<lg>();
  component = glomap_variables.component.view();
  mode = glomap_variables.mode.view();
  ntp_req = false;
  if (is_mode_ntp(std::string(varname))) {
    if (ukca_config.l_ukca_mode) {
      { const auto _c1 = varname;
      if (fstreq(std::string(_c1), std::string(fldname_surfarea))) {
        ntp_req = true;
      }
      else if (fstreq(std::string(_c1), std::string(fldname_drydiam_ait_sol))) {
        ntp_req = (mode(mode_ait_sol) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_drydiam_acc_sol))) {
        ntp_req = (mode(mode_acc_sol) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_drydiam_cor_sol))) {
        ntp_req = (mode(mode_cor_sol) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_drydiam_ait_insol))) {
        ntp_req = (mode(mode_ait_insol) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_drydiam_acc_insol))) {
        ntp_req = (mode(mode_acc_insol) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_drydiam_cor_insol))) {
        ntp_req = (mode(mode_cor_insol) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_drydiam_sup_insol))) {
        ntp_req = (mode(mode_sup_insol) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_wetdiam_ait_sol))) {
        ntp_req = (mode(mode_ait_sol) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_wetdiam_acc_sol))) {
        ntp_req = (mode(mode_acc_sol) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_wetdiam_cor_sol))) {
        ntp_req = (mode(mode_cor_sol) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_aerdens_ait_sol))) {
        ntp_req = (mode(mode_ait_sol) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_aerdens_acc_sol))) {
        ntp_req = (mode(mode_acc_sol) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_aerdens_cor_sol))) {
        ntp_req = (mode(mode_cor_sol) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_aerdens_ait_insol))) {
        ntp_req = (mode(mode_ait_insol) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_aerdens_acc_insol))) {
        ntp_req = (mode(mode_acc_insol) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_aerdens_cor_insol))) {
        ntp_req = (mode(mode_cor_insol) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_aerdens_sup_insol))) {
        ntp_req = (mode(mode_sup_insol) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_pvol_su_ait_sol))) {
        ntp_req = (component(mode_ait_sol, cp_su) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_pvol_bc_ait_sol))) {
        ntp_req = (component(mode_ait_sol, cp_bc) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_pvol_oc_ait_sol))) {
        ntp_req = (component(mode_ait_sol, cp_oc) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_pvol_so_ait_sol))) {
        ntp_req = (component(mode_ait_sol, cp_so) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_pvol_no3_ait_sol))) {
        if ((component.ub(2) >= cp_no3)) ntp_req = (component(mode_ait_sol, cp_no3) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_pvol_nh4_ait_sol))) {
        if ((component.ub(2) >= cp_nh4)) ntp_req = (component(mode_ait_sol, cp_nh4) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_pvol_mp_ait_sol))) {
        if ((component.ub(2) >= cp_mp)) ntp_req = (component(mode_ait_sol, cp_mp) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_pvol_h2o_ait_sol))) {
        ntp_req = (mode(mode_ait_sol) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_pvol_su_acc_sol))) {
        ntp_req = (component(mode_acc_sol, cp_su) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_pvol_bc_acc_sol))) {
        ntp_req = (component(mode_acc_sol, cp_bc) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_pvol_oc_acc_sol))) {
        ntp_req = (component(mode_acc_sol, cp_oc) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_pvol_ss_acc_sol))) {
        ntp_req = (component(mode_acc_sol, cp_cl) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_pvol_no3_acc_sol))) {
        if ((component.ub(2) >= cp_no3)) ntp_req = (component(mode_acc_sol, cp_no3) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_pvol_nh4_acc_sol))) {
        if ((component.ub(2) >= cp_nh4)) ntp_req = (component(mode_acc_sol, cp_nh4) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_pvol_nn_acc_sol))) {
        if ((component.ub(2) >= cp_nn)) ntp_req = (component(mode_acc_sol, cp_nn) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_pvol_du_acc_sol))) {
        ntp_req = (component(mode_acc_sol, cp_du) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_pvol_so_acc_sol))) {
        ntp_req = (component(mode_acc_sol, cp_so) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_pvol_mp_acc_sol))) {
        if ((component.ub(2) >= cp_mp)) ntp_req = (component(mode_acc_sol, cp_mp) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_pvol_h2o_acc_sol))) {
        ntp_req = (mode(mode_acc_sol) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_pvol_su_cor_sol))) {
        ntp_req = (component(mode_cor_sol, cp_su) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_pvol_bc_cor_sol))) {
        ntp_req = (component(mode_cor_sol, cp_bc) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_pvol_oc_cor_sol))) {
        ntp_req = (component(mode_cor_sol, cp_oc) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_pvol_ss_cor_sol))) {
        ntp_req = (component(mode_cor_sol, cp_cl) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_pvol_no3_cor_sol))) {
        if ((component.ub(2) >= cp_no3)) ntp_req = (component(mode_cor_sol, cp_no3) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_pvol_nh4_cor_sol))) {
        if ((component.ub(2) >= cp_nh4)) ntp_req = (component(mode_cor_sol, cp_nh4) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_pvol_nn_cor_sol))) {
        if ((component.ub(2) >= cp_nn)) ntp_req = (component(mode_cor_sol, cp_nn) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_pvol_du_cor_sol))) {
        ntp_req = (component(mode_cor_sol, cp_du) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_pvol_so_cor_sol))) {
        ntp_req = (component(mode_cor_sol, cp_so) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_pvol_mp_cor_sol))) {
        if ((component.ub(2) >= cp_mp)) ntp_req = (component(mode_cor_sol, cp_mp) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_pvol_h2o_cor_sol))) {
        ntp_req = (mode(mode_cor_sol) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_pvol_bc_ait_insol))) {
        ntp_req = (component(mode_ait_insol, cp_bc) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_pvol_oc_ait_insol))) {
        ntp_req = (component(mode_ait_insol, cp_oc) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_pvol_mp_ait_insol))) {
        if ((component.ub(2) >= cp_mp)) ntp_req = (component(mode_ait_insol, cp_mp) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_pvol_du_acc_insol))) {
        ntp_req = (component(mode_acc_insol, cp_du) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_pvol_mp_acc_insol))) {
        if ((component.ub(2) >= cp_mp)) ntp_req = (component(mode_acc_insol, cp_mp) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_pvol_du_cor_insol))) {
        ntp_req = (component(mode_cor_insol, cp_du) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_pvol_mp_cor_insol))) {
        if ((component.ub(2) >= cp_mp)) ntp_req = (component(mode_cor_insol, cp_mp) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_pvol_mp_sup_insol))) {
        if ((component.ub(2) >= cp_mp)) ntp_req = (component(mode_sup_insol, cp_mp) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_pvol_du_sup_insol))) {
        ntp_req = (component(mode_sup_insol, cp_du) && glomap_config.l_ukca_radaer);
      }
      else if (fstreq(std::string(_c1), std::string(fldname_drydiam_nuc_sol))) {
        ntp_req = (mode(mode_nuc_sol) && glomap_config.l_ntpreq_dryd_nuc_sol);
      }
      else {
        ntp_req = false;
      }
      }
    } else {
      ntp_req = false;
    }
  } else {
    { const auto _c2 = varname;
    if (fstreq(std::string(_c2), std::string(fldname_cdnc))) {
      ntp_req = (((glomap_config.i_ukca_activation_scheme == i_ukca_activation_jones)) || ((glomap_config.i_ukca_activation_scheme == i_ukca_activation_arg)));
    }
    else if (fstreq(std::string(_c2), std::string(fldname_n_activ_sum))) {
      ntp_req = (((((glomap_config.i_ukca_activation_scheme == i_ukca_activation_jones)) || ((glomap_config.i_ukca_activation_scheme == i_ukca_activation_arg)))) && glomap_config.l_ntpreq_n_activ_sum);
    }
    else if (fstreq(std::string(_c2), std::string(fldname_het_ho2)) || fstreq(std::string(_c2), std::string(fldname_het_n2o5))) {
      ntp_req = ukca_config.l_ukca_trophet;
    }
    else if (fstreq(std::string(_c2), std::string(fldname_o1d))) {
      ntp_req = o1d_in_ss;
    }
    else if (fstreq(std::string(_c2), std::string(fldname_o3p))) {
      ntp_req = o3p_in_ss;
    }
    else if (fstreq(std::string(_c2), std::string(fldname_no2)) || fstreq(std::string(_c2), std::string(fldname_bro)) || fstreq(std::string(_c2), std::string(fldname_hcl))) {
      ntp_req = ukca_config.l_tracer_lumping;
    }
    else {
      ntp_req = ([&]() { for (int _i3 = nadvt.lb(1); _i3 <= nadvt.ub(1); ++_i3) if ((fstreq(std::string(nadvt(_i3)), std::string(varname)))) return true; return false; }() && (((((ukca_config.ukca_int_method == int_method_be_explicit)) || ((ukca_config.l_ukca_ro2_ntp && ukca_config.l_ukca_strattrop))) || ukca_config.l_ukca_cristrat)));
    }
    }
  }
  return ntp_req;
  return ntp_req;
}

// name2ntpindex (ukca_ntp_mod.f90 lines 1376-1419)
int name2ntpindex(std::string varname) {
  using ukca_ntp_mod::all_ntp;
  const std::string routinename = "NAME2NTPINDEX";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int errcode = uninit_value<int>();
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  int name2ntpindex = uninit_value<int>();
  name2ntpindex = (-999);
  { const int _e1 = ((((137)) - (1) + 1));
  for (i = 1; i <= _e1; ++i) {
    if ((fstreq(std::string(all_ntp(i).varname), std::string(varname)))) {
      name2ntpindex = i;
      goto search_entries_exit;
    }
  } }
  search_entries_exit:;
  if ((name2ntpindex == (-999))) {
    throw std::runtime_error("name2ntpindex: lines 1410-1412 not ported (not run in the BOMEX reference)");
  }
  return name2ntpindex;
  return name2ntpindex;
}

}  // namespace lfric::physics::uk
