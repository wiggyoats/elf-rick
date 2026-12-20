// get_gc_aerosol_fields_1d_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/get_gc_aerosol_fields_1d_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_mode_setup.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"

namespace lfric::physics::uk {

// get_gc_aerosol_fields_1d (get_gc_aerosol_fields_1d_mod.f90 lines 41-244)
void get_gc_aerosol_fields_1d(int n_points, int ncp, int i_glomap_clim_setup_in, double* gc_nd_nuc_sol_1d_p, double* gc_nuc_sol_su_1d_p, double* gc_nuc_sol_oc_1d_p, double* gc_nd_ait_sol_1d_p, double* gc_ait_sol_su_1d_p, double* gc_ait_sol_bc_1d_p, double* gc_ait_sol_oc_1d_p, double* gc_nd_acc_sol_1d_p, double* gc_acc_sol_su_1d_p, double* gc_acc_sol_bc_1d_p, double* gc_acc_sol_oc_1d_p, double* gc_acc_sol_ss_1d_p, double* gc_acc_sol_du_1d_p, double* gc_nd_cor_sol_1d_p, double* gc_cor_sol_su_1d_p, double* gc_cor_sol_bc_1d_p, double* gc_cor_sol_oc_1d_p, double* gc_cor_sol_ss_1d_p, double* gc_cor_sol_du_1d_p, double* gc_nd_ait_ins_1d_p, double* gc_ait_ins_bc_1d_p, double* gc_ait_ins_oc_1d_p, double* gc_nd_acc_ins_1d_p, double* gc_acc_ins_du_1d_p, double* gc_nd_cor_ins_1d_p, double* gc_cor_ins_du_1d_p, double* nmr1d_p, double* mmr1d_p) {
  using ukca_mode_setup::cp_su;
  using ukca_mode_setup::cp_bc;
  using ukca_mode_setup::cp_oc;
  using ukca_mode_setup::cp_cl;
  using ukca_mode_setup::cp_du;
  using ukca_mode_setup::mode_nuc_sol;
  using ukca_mode_setup::mode_ait_sol;
  using ukca_mode_setup::mode_acc_sol;
  using ukca_mode_setup::mode_cor_sol;
  using ukca_mode_setup::mode_ait_insol;
  using ukca_mode_setup::mode_acc_insol;
  using ukca_mode_setup::mode_cor_insol;
  using ukca_mode_setup::nmodes;
  using ukca_config_specification_mod::glomap_variables_climatology;
  using ukca_config_specification_mod::i_sussbcoc_5mode;
  using ukca_config_specification_mod::i_sussbcocdu_7mode;
  V1<double> gc_nd_nuc_sol_1d{gc_nd_nuc_sol_1d_p, 1};
  V1<double> gc_nuc_sol_su_1d{gc_nuc_sol_su_1d_p, 1};
  V1<double> gc_nuc_sol_oc_1d{gc_nuc_sol_oc_1d_p, 1};
  V1<double> gc_nd_ait_sol_1d{gc_nd_ait_sol_1d_p, 1};
  V1<double> gc_ait_sol_su_1d{gc_ait_sol_su_1d_p, 1};
  V1<double> gc_ait_sol_bc_1d{gc_ait_sol_bc_1d_p, 1};
  V1<double> gc_ait_sol_oc_1d{gc_ait_sol_oc_1d_p, 1};
  V1<double> gc_nd_acc_sol_1d{gc_nd_acc_sol_1d_p, 1};
  V1<double> gc_acc_sol_su_1d{gc_acc_sol_su_1d_p, 1};
  V1<double> gc_acc_sol_bc_1d{gc_acc_sol_bc_1d_p, 1};
  V1<double> gc_acc_sol_oc_1d{gc_acc_sol_oc_1d_p, 1};
  V1<double> gc_acc_sol_ss_1d{gc_acc_sol_ss_1d_p, 1};
  V1<double> gc_acc_sol_du_1d{gc_acc_sol_du_1d_p, 1};
  V1<double> gc_nd_cor_sol_1d{gc_nd_cor_sol_1d_p, 1};
  V1<double> gc_cor_sol_su_1d{gc_cor_sol_su_1d_p, 1};
  V1<double> gc_cor_sol_bc_1d{gc_cor_sol_bc_1d_p, 1};
  V1<double> gc_cor_sol_oc_1d{gc_cor_sol_oc_1d_p, 1};
  V1<double> gc_cor_sol_ss_1d{gc_cor_sol_ss_1d_p, 1};
  V1<double> gc_cor_sol_du_1d{gc_cor_sol_du_1d_p, 1};
  V1<double> gc_nd_ait_ins_1d{gc_nd_ait_ins_1d_p, 1};
  V1<double> gc_ait_ins_bc_1d{gc_ait_ins_bc_1d_p, 1};
  V1<double> gc_ait_ins_oc_1d{gc_ait_ins_oc_1d_p, 1};
  V1<double> gc_nd_acc_ins_1d{gc_nd_acc_ins_1d_p, 1};
  V1<double> gc_acc_ins_du_1d{gc_acc_ins_du_1d_p, 1};
  V1<double> gc_nd_cor_ins_1d{gc_nd_cor_ins_1d_p, 1};
  V1<double> gc_cor_ins_du_1d{gc_cor_ins_du_1d_p, 1};
  V2<double> nmr1d{nmr1d_p, 1, (n_points), 1, (nmodes)};
  V3<double> mmr1d{mmr1d_p, 1, (n_points), 1, (nmodes), 1, (ncp)};
  const std::string routinename = "GET_GC_AEROSOL_FIELDS_1D";
  const int zhook_in = 0;
  const int zhook_out = 1;
  [[maybe_unused]] int loop = uninit_value<int>();
  [[maybe_unused]] int icp = uninit_value<int>();
  [[maybe_unused]] int imode = uninit_value<int>();
  [[maybe_unused]] int errcode = uninit_value<int>();
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = glomap_variables_climatology.ncp;
  for (icp = 1; icp <= _e1; ++icp) {
    { const int _e2 = nmodes;
    for (imode = 1; imode <= _e2; ++imode) {
      { const int _e3 = n_points;
      for (loop = 1; loop <= _e3; ++loop) {
        mmr1d(loop, imode, icp) = 0.0;
      } }
    } }
  } }
  { const int _e4 = nmodes;
  for (imode = 1; imode <= _e4; ++imode) {
    { const int _e5 = n_points;
    for (loop = 1; loop <= _e5; ++loop) {
      nmr1d(loop, imode) = 0.0;
    } }
  } }
  { const auto _c6 = i_glomap_clim_setup_in;
  if (_c6 == i_sussbcoc_5mode || _c6 == i_sussbcocdu_7mode) {
    { const int _e7 = n_points;
    for (loop = 1; loop <= _e7; ++loop) {
      nmr1d(loop, mode_nuc_sol) = gc_nd_nuc_sol_1d(loop);
      mmr1d(loop, mode_nuc_sol, cp_su) = gc_nuc_sol_su_1d(loop);
      mmr1d(loop, mode_nuc_sol, cp_oc) = gc_nuc_sol_oc_1d(loop);
      nmr1d(loop, mode_ait_sol) = gc_nd_ait_sol_1d(loop);
      mmr1d(loop, mode_ait_sol, cp_su) = gc_ait_sol_su_1d(loop);
      mmr1d(loop, mode_ait_sol, cp_bc) = gc_ait_sol_bc_1d(loop);
      mmr1d(loop, mode_ait_sol, cp_oc) = gc_ait_sol_oc_1d(loop);
      nmr1d(loop, mode_acc_sol) = gc_nd_acc_sol_1d(loop);
      mmr1d(loop, mode_acc_sol, cp_su) = gc_acc_sol_su_1d(loop);
      mmr1d(loop, mode_acc_sol, cp_bc) = gc_acc_sol_bc_1d(loop);
      mmr1d(loop, mode_acc_sol, cp_oc) = gc_acc_sol_oc_1d(loop);
      mmr1d(loop, mode_acc_sol, cp_cl) = gc_acc_sol_ss_1d(loop);
      nmr1d(loop, mode_cor_sol) = gc_nd_cor_sol_1d(loop);
      mmr1d(loop, mode_cor_sol, cp_su) = gc_cor_sol_su_1d(loop);
      mmr1d(loop, mode_cor_sol, cp_bc) = gc_cor_sol_bc_1d(loop);
      mmr1d(loop, mode_cor_sol, cp_oc) = gc_cor_sol_oc_1d(loop);
      mmr1d(loop, mode_cor_sol, cp_cl) = gc_cor_sol_ss_1d(loop);
      nmr1d(loop, mode_ait_insol) = gc_nd_ait_ins_1d(loop);
      mmr1d(loop, mode_ait_insol, cp_bc) = gc_ait_ins_bc_1d(loop);
      mmr1d(loop, mode_ait_insol, cp_oc) = gc_ait_ins_oc_1d(loop);
    } }
  }
  else {
    errcode = 1;
    throw std::runtime_error("get_gc_aerosol_fields_1d: error exit (ereport)");
  }
  }
  { const auto _c8 = i_glomap_clim_setup_in;
  if (_c8 == i_sussbcocdu_7mode) {
    { const int _e9 = n_points;
    for (loop = 1; loop <= _e9; ++loop) {
      mmr1d(loop, mode_acc_sol, cp_du) = gc_acc_sol_du_1d(loop);
      mmr1d(loop, mode_cor_sol, cp_du) = gc_cor_sol_du_1d(loop);
      nmr1d(loop, mode_acc_insol) = gc_nd_acc_ins_1d(loop);
      mmr1d(loop, mode_acc_insol, cp_du) = gc_acc_ins_du_1d(loop);
      nmr1d(loop, mode_cor_insol) = gc_nd_cor_ins_1d(loop);
      mmr1d(loop, mode_cor_insol, cp_du) = gc_cor_ins_du_1d(loop);
    } }
  }
  else {
  }
  }
}

}  // namespace lfric::physics::uk
