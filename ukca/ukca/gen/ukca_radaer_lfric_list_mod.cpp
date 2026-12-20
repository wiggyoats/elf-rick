// ukca_radaer_lfric_list_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_radaer_lfric_list_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/um/modules/umprintmgr.hpp"
#include "physics/ukca/modules/ukca_radaer_lfric_list_mod.hpp"
#include "physics/ukca/gen/umprintmgr.hpp"

namespace lfric::physics::uk {

// ukca_radaer_lfric_list (ukca_radaer_lfric_list_mod.f90 lines 55-303)
void ukca_radaer_lfric_list(int i_mode_setup_in) {
  using ukca_config_specification_mod::i_du_2mode;
  using ukca_config_specification_mod::i_sussbcocdu_7mode;
  using umprintmgr::ummessage;
  using ukca_radaer_lfric_list_mod::pvol_comp_names;
  using ukca_radaer_lfric_list_mod::comp_names;
  using ukca_radaer_lfric_list_mod::mode_names;
  using ukca_radaer_lfric_list_mod::rhopar_mode_names;
  using ukca_radaer_lfric_list_mod::dry_diam_mode_names;
  using ukca_radaer_lfric_list_mod::modal_volume_names;
  using ukca_radaer_lfric_list_mod::ait_sol_volume_names;
  using ukca_radaer_lfric_list_mod::acc_sol_volume_names;
  using ukca_radaer_lfric_list_mod::cor_sol_volume_names;
  using ukca_radaer_lfric_list_mod::ait_ins_volume_names;
  using ukca_radaer_lfric_list_mod::acc_ins_volume_names;
  using ukca_radaer_lfric_list_mod::cor_ins_volume_names;
  using ukca_radaer_lfric_list_mod::modal_wtv_names;
  using ukca_radaer_lfric_list_mod::wet_diam_mode_names;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_RADAER_LFRIC_LIST";
  [[maybe_unused]] int errcode = uninit_value<int>();
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const auto _c1 = i_mode_setup_in;
  if (_c1 == i_du_2mode) {
    throw std::runtime_error("ukca_radaer_lfric_list: lines 100-172 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == i_sussbcocdu_7mode) {
    if ((!pvol_comp_names.allocated())) pvol_comp_names = A1<std::string>(1, 17);
    if ((!comp_names.allocated())) comp_names = A1<std::string>(1, 17);
    if ((!mode_names.allocated())) mode_names = A1<std::string>(1, 6);
    if ((!rhopar_mode_names.allocated())) rhopar_mode_names = A1<std::string>(1, 6);
    if ((!dry_diam_mode_names.allocated())) dry_diam_mode_names = A1<std::string>(1, 6);
    if ((!modal_volume_names.allocated())) modal_volume_names = A1<std::string>(1, 6);
    if ((!ait_sol_volume_names.allocated())) ait_sol_volume_names = A1<std::string>(1, 4);
    if ((!acc_sol_volume_names.allocated())) acc_sol_volume_names = A1<std::string>(1, 5);
    if ((!cor_sol_volume_names.allocated())) cor_sol_volume_names = A1<std::string>(1, 5);
    if ((!ait_ins_volume_names.allocated())) ait_ins_volume_names = A1<std::string>(1, 2);
    if ((!acc_ins_volume_names.allocated())) acc_ins_volume_names = A1<std::string>(1, 1);
    if ((!cor_ins_volume_names.allocated())) cor_ins_volume_names = A1<std::string>(1, 1);
    if ((!modal_wtv_names.allocated())) modal_wtv_names = A1<std::string>(1, 6);
    if ((!wet_diam_mode_names.allocated())) wet_diam_mode_names = A1<std::string>(1, 6);
    pvol_comp_names((pvol_comp_names.lb(1) + 0)) = "fldname_pvol_su_ait_sol";
    pvol_comp_names((pvol_comp_names.lb(1) + 1)) = "fldname_pvol_bc_ait_sol";
    pvol_comp_names((pvol_comp_names.lb(1) + 2)) = "fldname_pvol_om_ait_sol";
    pvol_comp_names((pvol_comp_names.lb(1) + 3)) = "fldname_pvol_su_acc_sol";
    pvol_comp_names((pvol_comp_names.lb(1) + 4)) = "fldname_pvol_bc_acc_sol";
    pvol_comp_names((pvol_comp_names.lb(1) + 5)) = "fldname_pvol_om_acc_sol";
    pvol_comp_names((pvol_comp_names.lb(1) + 6)) = "fldname_pvol_ss_acc_sol";
    pvol_comp_names((pvol_comp_names.lb(1) + 7)) = "fldname_pvol_du_acc_sol";
    pvol_comp_names((pvol_comp_names.lb(1) + 8)) = "fldname_pvol_su_cor_sol";
    pvol_comp_names((pvol_comp_names.lb(1) + 9)) = "fldname_pvol_bc_cor_sol";
    pvol_comp_names((pvol_comp_names.lb(1) + 10)) = "fldname_pvol_om_cor_sol";
    pvol_comp_names((pvol_comp_names.lb(1) + 11)) = "fldname_pvol_ss_cor_sol";
    pvol_comp_names((pvol_comp_names.lb(1) + 12)) = "fldname_pvol_du_cor_sol";
    pvol_comp_names((pvol_comp_names.lb(1) + 13)) = "fldname_pvol_bc_ait_ins";
    pvol_comp_names((pvol_comp_names.lb(1) + 14)) = "fldname_pvol_om_ait_ins";
    pvol_comp_names((pvol_comp_names.lb(1) + 15)) = "fldname_pvol_du_acc_ins";
    pvol_comp_names((pvol_comp_names.lb(1) + 16)) = "fldname_pvol_du_cor_ins";
    comp_names((comp_names.lb(1) + 0)) = "fldname_ait_sol_su";
    comp_names((comp_names.lb(1) + 1)) = "fldname_ait_sol_bc";
    comp_names((comp_names.lb(1) + 2)) = "fldname_ait_sol_om";
    comp_names((comp_names.lb(1) + 3)) = "fldname_acc_sol_su";
    comp_names((comp_names.lb(1) + 4)) = "fldname_acc_sol_bc";
    comp_names((comp_names.lb(1) + 5)) = "fldname_acc_sol_om";
    comp_names((comp_names.lb(1) + 6)) = "fldname_acc_sol_ss";
    comp_names((comp_names.lb(1) + 7)) = "fldname_acc_sol_du";
    comp_names((comp_names.lb(1) + 8)) = "fldname_cor_sol_su";
    comp_names((comp_names.lb(1) + 9)) = "fldname_cor_sol_bc";
    comp_names((comp_names.lb(1) + 10)) = "fldname_cor_sol_om";
    comp_names((comp_names.lb(1) + 11)) = "fldname_cor_sol_ss";
    comp_names((comp_names.lb(1) + 12)) = "fldname_cor_sol_du";
    comp_names((comp_names.lb(1) + 13)) = "fldname_ait_ins_bc";
    comp_names((comp_names.lb(1) + 14)) = "fldname_ait_ins_om";
    comp_names((comp_names.lb(1) + 15)) = "fldname_acc_ins_du";
    comp_names((comp_names.lb(1) + 16)) = "fldname_cor_ins_du";
    mode_names((mode_names.lb(1) + 0)) = "fldname_n_ait_sol";
    mode_names((mode_names.lb(1) + 1)) = "fldname_n_acc_sol";
    mode_names((mode_names.lb(1) + 2)) = "fldname_n_cor_sol";
    mode_names((mode_names.lb(1) + 3)) = "fldname_n_ait_ins";
    mode_names((mode_names.lb(1) + 4)) = "fldname_n_acc_ins";
    mode_names((mode_names.lb(1) + 5)) = "fldname_n_cor_ins";
    rhopar_mode_names((rhopar_mode_names.lb(1) + 0)) = "fldname_rhopar_ait_sol";
    rhopar_mode_names((rhopar_mode_names.lb(1) + 1)) = "fldname_rhopar_acc_sol";
    rhopar_mode_names((rhopar_mode_names.lb(1) + 2)) = "fldname_rhopar_cor_sol";
    rhopar_mode_names((rhopar_mode_names.lb(1) + 3)) = "fldname_rhopar_ait_ins";
    rhopar_mode_names((rhopar_mode_names.lb(1) + 4)) = "fldname_rhopar_acc_ins";
    rhopar_mode_names((rhopar_mode_names.lb(1) + 5)) = "fldname_rhopar_cor_ins";
    dry_diam_mode_names((dry_diam_mode_names.lb(1) + 0)) = "fldname_drydp_ait_sol";
    dry_diam_mode_names((dry_diam_mode_names.lb(1) + 1)) = "fldname_drydp_acc_sol";
    dry_diam_mode_names((dry_diam_mode_names.lb(1) + 2)) = "fldname_drydp_cor_sol";
    dry_diam_mode_names((dry_diam_mode_names.lb(1) + 3)) = "fldname_drydp_ait_ins";
    dry_diam_mode_names((dry_diam_mode_names.lb(1) + 4)) = "fldname_drydp_acc_ins";
    dry_diam_mode_names((dry_diam_mode_names.lb(1) + 5)) = "fldname_drydp_cor_ins";
    modal_volume_names((modal_volume_names.lb(1) + 0)) = "fldname_mod_vol_ait_sol";
    modal_volume_names((modal_volume_names.lb(1) + 1)) = "fldname_mod_vol_acc_sol";
    modal_volume_names((modal_volume_names.lb(1) + 2)) = "fldname_mod_vol_cor_sol";
    modal_volume_names((modal_volume_names.lb(1) + 3)) = "fldname_mod_vol_ait_ins";
    modal_volume_names((modal_volume_names.lb(1) + 4)) = "fldname_mod_vol_acc_ins";
    modal_volume_names((modal_volume_names.lb(1) + 5)) = "fldname_mod_vol_cor_ins";
    ait_sol_volume_names((ait_sol_volume_names.lb(1) + 0)) = "pvol_wat_ait_sol";
    ait_sol_volume_names((ait_sol_volume_names.lb(1) + 1)) = "pvol_su_ait_sol ";
    ait_sol_volume_names((ait_sol_volume_names.lb(1) + 2)) = "pvol_bc_ait_sol ";
    ait_sol_volume_names((ait_sol_volume_names.lb(1) + 3)) = "pvol_om_ait_sol ";
    acc_sol_volume_names((acc_sol_volume_names.lb(1) + 0)) = "pvol_wat_acc_sol";
    acc_sol_volume_names((acc_sol_volume_names.lb(1) + 1)) = "pvol_su_acc_sol ";
    acc_sol_volume_names((acc_sol_volume_names.lb(1) + 2)) = "pvol_bc_acc_sol ";
    acc_sol_volume_names((acc_sol_volume_names.lb(1) + 3)) = "pvol_om_acc_sol ";
    acc_sol_volume_names((acc_sol_volume_names.lb(1) + 4)) = "pvol_ss_acc_sol ";
    cor_sol_volume_names((cor_sol_volume_names.lb(1) + 0)) = "pvol_wat_cor_sol";
    cor_sol_volume_names((cor_sol_volume_names.lb(1) + 1)) = "pvol_su_cor_sol ";
    cor_sol_volume_names((cor_sol_volume_names.lb(1) + 2)) = "pvol_bc_cor_sol ";
    cor_sol_volume_names((cor_sol_volume_names.lb(1) + 3)) = "pvol_om_cor_sol ";
    cor_sol_volume_names((cor_sol_volume_names.lb(1) + 4)) = "pvol_ss_cor_sol ";
    ait_ins_volume_names((ait_ins_volume_names.lb(1) + 0)) = "pvol_bc_ait_ins";
    ait_ins_volume_names((ait_ins_volume_names.lb(1) + 1)) = "pvol_om_ait_ins";
    acc_ins_volume_names((acc_ins_volume_names.lb(1) + 0)) = "pvol_du_acc_ins";
    cor_ins_volume_names((cor_ins_volume_names.lb(1) + 0)) = "pvol_du_cor_ins";
    modal_wtv_names((modal_wtv_names.lb(1) + 0)) = "fldname_pvol_wat_ait_sol";
    modal_wtv_names((modal_wtv_names.lb(1) + 1)) = "fldname_pvol_wat_acc_sol";
    modal_wtv_names((modal_wtv_names.lb(1) + 2)) = "fldname_pvol_wat_cor_sol";
    modal_wtv_names((modal_wtv_names.lb(1) + 3)) = "fldname_pvol_wat_ait_ins";
    modal_wtv_names((modal_wtv_names.lb(1) + 4)) = "fldname_pvol_wat_acc_ins";
    modal_wtv_names((modal_wtv_names.lb(1) + 5)) = "fldname_pvol_wat_cor_ins";
    wet_diam_mode_names((wet_diam_mode_names.lb(1) + 0)) = "fldname_wetdp_ait_sol";
    wet_diam_mode_names((wet_diam_mode_names.lb(1) + 1)) = "fldname_wetdp_acc_sol";
    wet_diam_mode_names((wet_diam_mode_names.lb(1) + 2)) = "fldname_wetdp_cor_sol";
    wet_diam_mode_names((wet_diam_mode_names.lb(1) + 3)) = "fldname_wetdp_ait_ins";
    wet_diam_mode_names((wet_diam_mode_names.lb(1) + 4)) = "fldname_wetdp_acc_ins";
    wet_diam_mode_names((wet_diam_mode_names.lb(1) + 5)) = "fldname_wetdp_cor_ins";
  }
  else {
    cmessage = "i_mode_setup_in has unrecognised value";
    umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string(routinename)), nullptr, nullptr, nullptr, nullptr);
    errcode = 1;
    throw std::runtime_error("ukca_radaer_lfric_list: error exit (ereport)");
  }
  }
}

}  // namespace lfric::physics::uk
