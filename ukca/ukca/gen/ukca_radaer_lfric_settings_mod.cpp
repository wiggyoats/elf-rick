// ukca_radaer_lfric_settings_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_radaer_lfric_settings_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_mode_setup.hpp"
#include "physics/ukca/gen/ukca_radaer_lfric_struct_mod.hpp"

namespace lfric::physics::uk {

// ukca_radaer_lfric_settings (ukca_radaer_lfric_settings_mod.f90 lines 38-288)
void ukca_radaer_lfric_settings(lg l_ukca_radaer_sustrat, glomap_variables_type& glomap_variables_radaer, ukca_radaer_lfric_struct& ukca_radaer_lfric, int& n_loc_mode, int& n_loc_cpnt) {
  using ukca_mode_setup::nmodes;
  using ukca_mode_setup::mode_names;
  using ukca_mode_setup::mode_sup_insol;
  using ukca_mode_setup::ip_ukca_mode_nucleation;
  using ukca_mode_setup::ip_ukca_mode_aitken;
  using ukca_mode_setup::ip_ukca_mode_accum;
  using ukca_mode_setup::ip_ukca_mode_coarse;
  using ukca_mode_setup::ip_ukca_mode_supercoarse;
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
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_RADAER_LFRIC_SETTINGS";
  [[maybe_unused]] V2<lg> component;
  [[maybe_unused]] V1<std::string> component_names;
  [[maybe_unused]] V1<double> ddplim0;
  [[maybe_unused]] V1<double> ddplim1;
  [[maybe_unused]] V1<lg> mode;
  [[maybe_unused]] V1<int> modesol;
  [[maybe_unused]] int* ncp = nullptr;
  [[maybe_unused]] V1<double> rhocomp;
  [[maybe_unused]] V1<double> sigmag;
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  std::string mode_name;
  [[maybe_unused]] int mode_type = uninit_value<int>();
  [[maybe_unused]] int ierr = uninit_value<int>();
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  component = glomap_variables_radaer.component.view();
  component_names = glomap_variables_radaer.component_names.view();
  ddplim0 = glomap_variables_radaer.ddplim0.view();
  ddplim1 = glomap_variables_radaer.ddplim1.view();
  mode = glomap_variables_radaer.mode.view();
  modesol = glomap_variables_radaer.modesol.view();
  ncp = &glomap_variables_radaer.ncp;
  rhocomp = glomap_variables_radaer.rhocomp.view();
  sigmag = glomap_variables_radaer.sigmag.view();
  allocate_radaer_lfric_struct(ukca_radaer_lfric, glomap_variables_radaer);
  for (int _i2 = ukca_radaer_lfric.idx_cpnt_mode.lb(2); _i2 <= ukca_radaer_lfric.idx_cpnt_mode.ub(2); ++_i2)
    for (int _i1 = ukca_radaer_lfric.idx_cpnt_mode.lb(1); _i1 <= ukca_radaer_lfric.idx_cpnt_mode.ub(1); ++_i1)
      ukca_radaer_lfric.idx_cpnt_mode(_i1, _i2) = (-1);
  { const int _e3 = nmodes;
  for (i = 1; i <= _e3; ++i) {
    if (mode(i)) {
      mode_name = mode_names(i);
      { const auto _c4 = fsubstr(mode_name, 1, 3);
      if (fstreq(std::string(_c4), std::string("Nuc"))) {
        mode_type = ip_ukca_mode_nucleation;
      }
      else if (fstreq(std::string(_c4), std::string("Ait"))) {
        mode_type = ip_ukca_mode_aitken;
      }
      else if (fstreq(std::string(_c4), std::string("Acc"))) {
        mode_type = ip_ukca_mode_accum;
      }
      else if (fstreq(std::string(_c4), std::string("Cor"))) {
        mode_type = ip_ukca_mode_coarse;
      }
      else if (fstreq(std::string(_c4), std::string("Sup"))) {
        mode_type = ip_ukca_mode_supercoarse;
      }
      else {
        ierr = 1;
        cmessage = (std::string("Unexpected mode name.") + std::string(mode_name));
        throw std::runtime_error("ukca_radaer_lfric_settings: error exit (ereport)");
      }
      }
      if ((mode_type != ip_ukca_mode_nucleation)) {
        n_loc_mode = (n_loc_mode + 1);
        ukca_radaer_lfric.i_mode_type(n_loc_mode) = mode_type;
        ukca_radaer_lfric.l_soluble(n_loc_mode) = (modesol(i) == 1);
        ukca_radaer_lfric.d0low(n_loc_mode) = ddplim0(i);
        ukca_radaer_lfric.d0up(n_loc_mode) = ddplim1(i);
        ukca_radaer_lfric.sigma(n_loc_mode) = sigmag(i);
        ukca_radaer_lfric.n_cpnt_in_mode(n_loc_mode) = 0;
        { const int _e5 = (*ncp);
        for (j = 1; j <= _e5; ++j) {
          if (component(i, j)) {
            n_loc_cpnt = (n_loc_cpnt + 1);
            ukca_radaer_lfric.n_cpnt_in_mode(n_loc_mode) = (ukca_radaer_lfric.n_cpnt_in_mode(n_loc_mode) + 1);
            ukca_radaer_lfric.i_cpnt_index(ukca_radaer_lfric.n_cpnt_in_mode(n_loc_mode), n_loc_mode) = n_loc_cpnt;
            ukca_radaer_lfric.idx_cpnt_mode(i, j) = n_loc_cpnt;
            ukca_radaer_lfric.density(n_loc_cpnt) = rhocomp(j);
            ukca_radaer_lfric.i_mode(n_loc_cpnt) = n_loc_mode;
            { const auto _c6 = component_names(j);
            if (fstreq(std::string(_c6), std::string("h2so4  "))) {
              ukca_radaer_lfric.i_cpnt_type(n_loc_cpnt) = cp_su;
            }
            else if (fstreq(std::string(_c6), std::string("bcarbon"))) {
              ukca_radaer_lfric.i_cpnt_type(n_loc_cpnt) = cp_bc;
            }
            else if (fstreq(std::string(_c6), std::string("ocarbon"))) {
              ukca_radaer_lfric.i_cpnt_type(n_loc_cpnt) = cp_oc;
            }
            else if (fstreq(std::string(_c6), std::string("nacl   "))) {
              ukca_radaer_lfric.i_cpnt_type(n_loc_cpnt) = cp_cl;
            }
            else if (fstreq(std::string(_c6), std::string("dust   "))) {
              ukca_radaer_lfric.i_cpnt_type(n_loc_cpnt) = cp_du;
            }
            else if (fstreq(std::string(_c6), std::string("sec_org"))) {
              ukca_radaer_lfric.i_cpnt_type(n_loc_cpnt) = cp_so;
            }
            else if (fstreq(std::string(_c6), std::string("no3    "))) {
              ukca_radaer_lfric.i_cpnt_type(n_loc_cpnt) = cp_no3;
            }
            else if (fstreq(std::string(_c6), std::string("nano3  "))) {
              ukca_radaer_lfric.i_cpnt_type(n_loc_cpnt) = cp_nn;
            }
            else if (fstreq(std::string(_c6), std::string("nh4    "))) {
              ukca_radaer_lfric.i_cpnt_type(n_loc_cpnt) = cp_nh4;
            }
            else if (fstreq(std::string(_c6), std::string("mp     "))) {
              ukca_radaer_lfric.i_cpnt_type(n_loc_cpnt) = cp_mp;
            }
            else {
              ierr = 2;
              cmessage = (std::string("Unexpected component name: ") + std::string(component_names(j)));
              throw std::runtime_error("ukca_radaer_lfric_settings: error exit (ereport)");
            }
            }
          }
        } }
      }
    }
  } }
  ukca_radaer_lfric.n_mode = n_loc_mode;
  ukca_radaer_lfric.n_cpnt = n_loc_cpnt;
  ukca_radaer_lfric.l_sustrat = l_ukca_radaer_sustrat;
  ukca_radaer_lfric.l_cornarrow_ins = mode(mode_sup_insol);
  if (((ukca_radaer_lfric.n_mode == 0) || (ukca_radaer_lfric.n_cpnt == 0))) {
    throw std::runtime_error("ukca_radaer_lfric_settings: lines 281-283 not ported (not run in the BOMEX reference)");
  }
}

}  // namespace lfric::physics::uk
