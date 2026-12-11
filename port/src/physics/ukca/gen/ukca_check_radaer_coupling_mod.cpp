// ukca_check_radaer_coupling_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_check_radaer_coupling_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/modules/ukca_mode_setup.hpp"
#include "physics/ukca/gen/ukca_ntp_mod.hpp"

namespace lfric::physics::uk {

// ukca_check_radaer_coupling (ukca_check_radaer_coupling_mod.f90 lines 46-618)
void ukca_check_radaer_coupling(ntp_type* all_ntp_p) {
  using ukca_config_specification_mod::glomap_config;
  using ukca_config_specification_mod::glomap_variables;
  using ukca_mode_setup::nmodes;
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
  using ukca_mode_setup::cp_du;
  using ukca_mode_setup::cp_so;
  using ukca_mode_setup::cp_no3;
  using ukca_mode_setup::cp_nh4;
  using ukca_mode_setup::cp_nn;
  using ukca_mode_setup::cp_mp;
  V1<ntp_type> all_ntp{all_ntp_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_CHECK_RADAER_COUPLING";
  [[maybe_unused]] V2<lg> component;
  [[maybe_unused]] V1<lg> mode;
  [[maybe_unused]] int* ncp = nullptr;
  [[maybe_unused]] int imode = uninit_value<int>();
  [[maybe_unused]] int icp = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int errcode = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  std::string cmessage;
  component = glomap_variables.component.view();
  mode = glomap_variables.mode.view();
  ncp = &glomap_variables.ncp;
  if (glomap_config.l_ukca_radaer) {
    errcode = 0;
    { const int _e1 = nmodes;
    for (imode = mode_ait_sol; imode <= _e1; ++imode) {
      if (mode(imode)) {
        { const auto _c2 = imode;
        if (_c2 == mode_ait_sol) {
          i = name2ntpindex(std::string("drydiam_ait_sol     "));
          if ((!all_ntp(i).l_required)) {
            throw std::runtime_error("ukca_check_radaer_coupling: lines 116-118 not ported (not run in the BOMEX reference)");
          }
          i = name2ntpindex(std::string("wetdiam_ait_sol     "));
          if ((!all_ntp(i).l_required)) {
            throw std::runtime_error("ukca_check_radaer_coupling: lines 122-124 not ported (not run in the BOMEX reference)");
          }
          i = name2ntpindex(std::string("aerdens_ait_sol     "));
          if ((!all_ntp(i).l_required)) {
            throw std::runtime_error("ukca_check_radaer_coupling: lines 128-130 not ported (not run in the BOMEX reference)");
          }
          i = name2ntpindex(std::string("pvol_h2o_ait_sol    "));
          if ((!all_ntp(i).l_required)) {
            throw std::runtime_error("ukca_check_radaer_coupling: lines 134-136 not ported (not run in the BOMEX reference)");
          }
        }
        else if (_c2 == mode_acc_sol) {
          i = name2ntpindex(std::string("drydiam_acc_sol     "));
          if ((!all_ntp(i).l_required)) {
            throw std::runtime_error("ukca_check_radaer_coupling: lines 141-143 not ported (not run in the BOMEX reference)");
          }
          i = name2ntpindex(std::string("wetdiam_acc_sol     "));
          if ((!all_ntp(i).l_required)) {
            throw std::runtime_error("ukca_check_radaer_coupling: lines 147-149 not ported (not run in the BOMEX reference)");
          }
          i = name2ntpindex(std::string("aerdens_acc_sol     "));
          if ((!all_ntp(i).l_required)) {
            throw std::runtime_error("ukca_check_radaer_coupling: lines 153-155 not ported (not run in the BOMEX reference)");
          }
          i = name2ntpindex(std::string("pvol_h2o_acc_sol    "));
          if ((!all_ntp(i).l_required)) {
            throw std::runtime_error("ukca_check_radaer_coupling: lines 159-161 not ported (not run in the BOMEX reference)");
          }
        }
        else if (_c2 == mode_cor_sol) {
          i = name2ntpindex(std::string("drydiam_cor_sol     "));
          if ((!all_ntp(i).l_required)) {
            throw std::runtime_error("ukca_check_radaer_coupling: lines 166-168 not ported (not run in the BOMEX reference)");
          }
          i = name2ntpindex(std::string("wetdiam_cor_sol     "));
          if ((!all_ntp(i).l_required)) {
            throw std::runtime_error("ukca_check_radaer_coupling: lines 172-174 not ported (not run in the BOMEX reference)");
          }
          i = name2ntpindex(std::string("aerdens_cor_sol     "));
          if ((!all_ntp(i).l_required)) {
            throw std::runtime_error("ukca_check_radaer_coupling: lines 178-180 not ported (not run in the BOMEX reference)");
          }
          i = name2ntpindex(std::string("pvol_h2o_cor_sol    "));
          if ((!all_ntp(i).l_required)) {
            throw std::runtime_error("ukca_check_radaer_coupling: lines 184-186 not ported (not run in the BOMEX reference)");
          }
        }
        else if (_c2 == mode_ait_insol) {
          i = name2ntpindex(std::string("drydiam_ait_insol   "));
          if ((!all_ntp(i).l_required)) {
            throw std::runtime_error("ukca_check_radaer_coupling: lines 191-194 not ported (not run in the BOMEX reference)");
          }
          i = name2ntpindex(std::string("aerdens_ait_insol   "));
          if ((!all_ntp(i).l_required)) {
            throw std::runtime_error("ukca_check_radaer_coupling: lines 198-201 not ported (not run in the BOMEX reference)");
          }
        }
        else if (_c2 == mode_acc_insol) {
          i = name2ntpindex(std::string("drydiam_acc_insol   "));
          if ((!all_ntp(i).l_required)) {
            throw std::runtime_error("ukca_check_radaer_coupling: lines 206-209 not ported (not run in the BOMEX reference)");
          }
          i = name2ntpindex(std::string("aerdens_acc_insol   "));
          if ((!all_ntp(i).l_required)) {
            throw std::runtime_error("ukca_check_radaer_coupling: lines 213-216 not ported (not run in the BOMEX reference)");
          }
        }
        else if (_c2 == mode_cor_insol) {
          i = name2ntpindex(std::string("drydiam_cor_insol   "));
          if ((!all_ntp(i).l_required)) {
            throw std::runtime_error("ukca_check_radaer_coupling: lines 221-224 not ported (not run in the BOMEX reference)");
          }
          i = name2ntpindex(std::string("aerdens_cor_insol   "));
          if ((!all_ntp(i).l_required)) {
            throw std::runtime_error("ukca_check_radaer_coupling: lines 228-231 not ported (not run in the BOMEX reference)");
          }
        }
        else if (_c2 == mode_sup_insol) {
          throw std::runtime_error("ukca_check_radaer_coupling: lines 234-247 not ported (not run in the BOMEX reference)");
        }
        else {
          cmessage = " Mode not found in RADAER coupling CASE statement";
          errcode = std::abs(imode);
          throw std::runtime_error("ukca_check_radaer_coupling: error exit (ereport)");
        }
        }
        { const int _e3 = (*ncp);
        for (icp = 1; icp <= _e3; ++icp) {
          if (component(imode, icp)) {
            if ((imode == mode_ait_sol)) {
              { const auto _c4 = icp;
              if (_c4 == cp_su) {
                i = name2ntpindex(std::string("pvol_su_ait_sol    "));
                if ((!all_ntp(i).l_required)) {
                  throw std::runtime_error("ukca_check_radaer_coupling: lines 260-263 not ported (not run in the BOMEX reference)");
                }
              }
              else if (_c4 == cp_bc) {
                i = name2ntpindex(std::string("pvol_bc_ait_sol     "));
                if ((!all_ntp(i).l_required)) {
                  throw std::runtime_error("ukca_check_radaer_coupling: lines 268-271 not ported (not run in the BOMEX reference)");
                }
              }
              else if (_c4 == cp_oc) {
                i = name2ntpindex(std::string("pvol_oc_ait_sol     "));
                if ((!all_ntp(i).l_required)) {
                  throw std::runtime_error("ukca_check_radaer_coupling: lines 276-279 not ported (not run in the BOMEX reference)");
                }
              }
              else if (_c4 == cp_so) {
                throw std::runtime_error("ukca_check_radaer_coupling: lines 282-288 not ported (not run in the BOMEX reference)");
              }
              else if (_c4 == cp_no3) {
                throw std::runtime_error("ukca_check_radaer_coupling: lines 290-296 not ported (not run in the BOMEX reference)");
              }
              else if (_c4 == cp_nh4) {
                throw std::runtime_error("ukca_check_radaer_coupling: lines 298-304 not ported (not run in the BOMEX reference)");
              }
              else if (_c4 == cp_mp) {
                throw std::runtime_error("ukca_check_radaer_coupling: lines 306-312 not ported (not run in the BOMEX reference)");
              }
              else {
                cmessage = (std::string(" Component not found in RADAER coupling CASE") + std::string(" statement"));
                errcode = (std::abs((imode * 100)) + std::abs(icp));
                throw std::runtime_error("ukca_check_radaer_coupling: error exit (ereport)");
              }
              }
            } else if ((imode == mode_acc_sol)) {
              { const auto _c5 = icp;
              if (_c5 == cp_su) {
                i = name2ntpindex(std::string("pvol_su_acc_sol     "));
                if ((!all_ntp(i).l_required)) {
                  throw std::runtime_error("ukca_check_radaer_coupling: lines 324-327 not ported (not run in the BOMEX reference)");
                }
              }
              else if (_c5 == cp_bc) {
                i = name2ntpindex(std::string("pvol_bc_acc_sol     "));
                if ((!all_ntp(i).l_required)) {
                  throw std::runtime_error("ukca_check_radaer_coupling: lines 332-335 not ported (not run in the BOMEX reference)");
                }
              }
              else if (_c5 == cp_oc) {
                i = name2ntpindex(std::string("pvol_oc_acc_sol     "));
                if ((!all_ntp(i).l_required)) {
                  throw std::runtime_error("ukca_check_radaer_coupling: lines 340-343 not ported (not run in the BOMEX reference)");
                }
              }
              else if (_c5 == cp_cl) {
                i = name2ntpindex(std::string("pvol_ss_acc_sol     "));
                if ((!all_ntp(i).l_required)) {
                  throw std::runtime_error("ukca_check_radaer_coupling: lines 348-351 not ported (not run in the BOMEX reference)");
                }
              }
              else if (_c5 == cp_du) {
                i = name2ntpindex(std::string("pvol_du_acc_sol     "));
                if ((!all_ntp(i).l_required)) {
                  throw std::runtime_error("ukca_check_radaer_coupling: lines 356-359 not ported (not run in the BOMEX reference)");
                }
              }
              else if (_c5 == cp_so) {
                throw std::runtime_error("ukca_check_radaer_coupling: lines 362-368 not ported (not run in the BOMEX reference)");
              }
              else if (_c5 == cp_no3) {
                throw std::runtime_error("ukca_check_radaer_coupling: lines 370-376 not ported (not run in the BOMEX reference)");
              }
              else if (_c5 == cp_nh4) {
                throw std::runtime_error("ukca_check_radaer_coupling: lines 378-384 not ported (not run in the BOMEX reference)");
              }
              else if (_c5 == cp_nn) {
                throw std::runtime_error("ukca_check_radaer_coupling: lines 386-392 not ported (not run in the BOMEX reference)");
              }
              else if (_c5 == cp_mp) {
                throw std::runtime_error("ukca_check_radaer_coupling: lines 394-400 not ported (not run in the BOMEX reference)");
              }
              else {
                cmessage = (std::string(" Component not found in RADAER coupling CASE") + std::string(" statement"));
                errcode = (std::abs((imode * 100)) + std::abs(icp));
                throw std::runtime_error("ukca_check_radaer_coupling: error exit (ereport)");
              }
              }
            } else if ((imode == mode_cor_sol)) {
              { const auto _c6 = icp;
              if (_c6 == cp_su) {
                i = name2ntpindex(std::string("pvol_su_cor_sol     "));
                if ((!all_ntp(i).l_required)) {
                  throw std::runtime_error("ukca_check_radaer_coupling: lines 412-415 not ported (not run in the BOMEX reference)");
                }
              }
              else if (_c6 == cp_bc) {
                i = name2ntpindex(std::string("pvol_bc_cor_sol     "));
                if ((!all_ntp(i).l_required)) {
                  throw std::runtime_error("ukca_check_radaer_coupling: lines 420-423 not ported (not run in the BOMEX reference)");
                }
              }
              else if (_c6 == cp_oc) {
                i = name2ntpindex(std::string("pvol_oc_cor_sol     "));
                if ((!all_ntp(i).l_required)) {
                  throw std::runtime_error("ukca_check_radaer_coupling: lines 428-431 not ported (not run in the BOMEX reference)");
                }
              }
              else if (_c6 == cp_cl) {
                i = name2ntpindex(std::string("pvol_ss_cor_sol     "));
                if ((!all_ntp(i).l_required)) {
                  throw std::runtime_error("ukca_check_radaer_coupling: lines 436-439 not ported (not run in the BOMEX reference)");
                }
              }
              else if (_c6 == cp_du) {
                i = name2ntpindex(std::string("pvol_du_cor_sol     "));
                if ((!all_ntp(i).l_required)) {
                  throw std::runtime_error("ukca_check_radaer_coupling: lines 444-447 not ported (not run in the BOMEX reference)");
                }
              }
              else if (_c6 == cp_so) {
                throw std::runtime_error("ukca_check_radaer_coupling: lines 450-456 not ported (not run in the BOMEX reference)");
              }
              else if (_c6 == cp_no3) {
                throw std::runtime_error("ukca_check_radaer_coupling: lines 458-464 not ported (not run in the BOMEX reference)");
              }
              else if (_c6 == cp_nh4) {
                throw std::runtime_error("ukca_check_radaer_coupling: lines 466-472 not ported (not run in the BOMEX reference)");
              }
              else if (_c6 == cp_nn) {
                throw std::runtime_error("ukca_check_radaer_coupling: lines 474-480 not ported (not run in the BOMEX reference)");
              }
              else if (_c6 == cp_mp) {
                throw std::runtime_error("ukca_check_radaer_coupling: lines 482-488 not ported (not run in the BOMEX reference)");
              }
              else {
                cmessage = (std::string(" Component not found in RADAER coupling CASE") + std::string(" statement"));
                errcode = (std::abs((imode * 100)) + std::abs(icp));
                throw std::runtime_error("ukca_check_radaer_coupling: error exit (ereport)");
              }
              }
            } else if ((imode == mode_ait_insol)) {
              { const auto _c7 = icp;
              if (_c7 == cp_bc) {
                i = name2ntpindex(std::string("pvol_bc_ait_insol   "));
                if ((!all_ntp(i).l_required)) {
                  throw std::runtime_error("ukca_check_radaer_coupling: lines 500-503 not ported (not run in the BOMEX reference)");
                }
              }
              else if (_c7 == cp_oc) {
                i = name2ntpindex(std::string("pvol_oc_ait_insol   "));
                if ((!all_ntp(i).l_required)) {
                  throw std::runtime_error("ukca_check_radaer_coupling: lines 508-511 not ported (not run in the BOMEX reference)");
                }
              }
              else if (_c7 == cp_mp) {
                throw std::runtime_error("ukca_check_radaer_coupling: lines 514-520 not ported (not run in the BOMEX reference)");
              }
              else {
                cmessage = (std::string(" Component not found in RADAER coupling CASE") + std::string(" statement"));
                errcode = (std::abs((imode * 100)) + std::abs(icp));
                throw std::runtime_error("ukca_check_radaer_coupling: error exit (ereport)");
              }
              }
            } else if ((imode == mode_acc_insol)) {
              { const auto _c8 = icp;
              if (_c8 == cp_du) {
                i = name2ntpindex(std::string("pvol_du_acc_insol   "));
                if ((!all_ntp(i).l_required)) {
                  throw std::runtime_error("ukca_check_radaer_coupling: lines 532-535 not ported (not run in the BOMEX reference)");
                }
              }
              else if (_c8 == cp_mp) {
                throw std::runtime_error("ukca_check_radaer_coupling: lines 538-544 not ported (not run in the BOMEX reference)");
              }
              else {
                cmessage = (std::string(" Component not found in RADAER coupling CASE") + std::string(" statement"));
                errcode = (std::abs((imode * 100)) + std::abs(icp));
                throw std::runtime_error("ukca_check_radaer_coupling: error exit (ereport)");
              }
              }
            } else if ((imode == mode_cor_insol)) {
              { const auto _c9 = icp;
              if (_c9 == cp_du) {
                i = name2ntpindex(std::string("pvol_du_cor_insol   "));
                if ((!all_ntp(i).l_required)) {
                  throw std::runtime_error("ukca_check_radaer_coupling: lines 556-559 not ported (not run in the BOMEX reference)");
                }
              }
              else if (_c9 == cp_mp) {
                throw std::runtime_error("ukca_check_radaer_coupling: lines 562-568 not ported (not run in the BOMEX reference)");
              }
              else {
                cmessage = (std::string(" Component not found in RADAER coupling CASE") + std::string(" statement"));
                errcode = (std::abs((imode * 100)) + std::abs(icp));
                throw std::runtime_error("ukca_check_radaer_coupling: error exit (ereport)");
              }
              }
            } else if ((imode == mode_sup_insol)) {
              throw std::runtime_error("ukca_check_radaer_coupling: lines 576-598 not ported (not run in the BOMEX reference)");
            } else {
              throw std::runtime_error("ukca_check_radaer_coupling: lines 600-602 not ported (not run in the BOMEX reference)");
            }
          }
        } }
      }
    } }
    if ((errcode != 0)) {
      throw std::runtime_error("ukca_check_radaer_coupling: lines 611-612 not ported (not run in the BOMEX reference)");
    }
  }
  return;
}

}  // namespace lfric::physics::uk
