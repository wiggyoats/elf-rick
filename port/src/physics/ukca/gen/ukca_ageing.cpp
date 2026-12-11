// ukca_ageing (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_ageing.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/modules/ukca_mode_setup.hpp"
#include "physics/ukca/modules/ukca_setup_indices.hpp"

namespace lfric::physics::uk {

// ukca_ageing (ukca_ageing.f90 lines 50-496)
void ukca_ageing(int nbox, int nchemg, int nbudaer, double* nd_p, double* md_p, double* mdt_p, double* ageterm1_p, double* ageterm2_p, double* wetdp_p, double* bud_aer_mas_p) {
  using ukca_config_specification_mod::glomap_variables;
  using ukca_mode_setup::nmodes;
  using ukca_mode_setup::nmodes_sol;
  using ukca_mode_setup::nmodes_ins;
  using ukca_mode_setup::cp_su;
  using ukca_mode_setup::cp_bc;
  using ukca_mode_setup::cp_oc;
  using ukca_mode_setup::cp_so;
  using ukca_mode_setup::cp_mp;
  using ukca_mode_setup::mode_nuc_sol;
  using ukca_mode_setup::mode_cor_sol;
  using ukca_mode_setup::mode_ait_insol;
  using ukca_mode_setup::mode_acc_insol;
  using ukca_mode_setup::mode_cor_insol;
  using ukca_mode_setup::mode_sup_insol;
  using ukca_setup_indices::condensable;
  using ukca_setup_indices::condensable_choice;
  using ukca_setup_indices::mm_gas;
  using ukca_setup_indices::dimen;
  using ukca_setup_indices::nmasagedsuintr52;
  using ukca_setup_indices::nmasagedocintr52;
  using ukca_setup_indices::nmasagedsointr52;
  using ukca_setup_indices::nmasagedbcintr52;
  using ukca_setup_indices::nmasagedmpintr52;
  V2<double> nd{nd_p, 1, (nbox), 1, (nmodes)};
  V3<double> md{md_p, 1, (nbox), 1, (nmodes), 1, (glomap_variables.ncp)};
  V2<double> mdt{mdt_p, 1, (nbox), 1, (nmodes)};
  V3<double> ageterm1{ageterm1_p, 1, (nbox), 1, (nmodes_ins), 1, (nchemg)};
  V4<double> ageterm2{ageterm2_p, 1, (nbox), 1, (nmodes_sol), 1, (nmodes_ins), 1, (glomap_variables.ncp)};
  V2<double> wetdp{wetdp_p, 1, (nbox), 1, (nmodes)};
  V2<double> bud_aer_mas{bud_aer_mas_p, 1, (nbox), 0, (nbudaer) - (0) + 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_AGEING";
  [[maybe_unused]] V2<lg> component;
  [[maybe_unused]] V1<double> mm;
  [[maybe_unused]] V1<lg> mode;
  [[maybe_unused]] int* ncp = nullptr;
  [[maybe_unused]] V1<double> num_eps;
  [[maybe_unused]] int* topmode = nullptr;
  [[maybe_unused]] int jl = uninit_value<int>();
  [[maybe_unused]] int jv = uninit_value<int>();
  [[maybe_unused]] int imode = uninit_value<int>();
  [[maybe_unused]] int jmode = uninit_value<int>();
  [[maybe_unused]] int tmode = uninit_value<int>();
  [[maybe_unused]] int icp = uninit_value<int>();
  [[maybe_unused]] A1<int> cp_coag_added(1, glomap_variables.ncp);
  [[maybe_unused]] A1<double> totage(1, glomap_variables.ncp);
  [[maybe_unused]] double totage_jv = uninit_value<double>();
  [[maybe_unused]] A1<double> totage1(1, glomap_variables.ncp);
  [[maybe_unused]] A1<double> totage2(1, glomap_variables.ncp);
  [[maybe_unused]] double age1ptcl = uninit_value<double>();
  [[maybe_unused]] double naged = uninit_value<double>();
  [[maybe_unused]] A1<double> naged_jv(1, nchemg);
  [[maybe_unused]] double ndinsnew = uninit_value<double>();
  [[maybe_unused]] double ndsolnew = uninit_value<double>();
  [[maybe_unused]] A1<double> f_mm(1, glomap_variables.ncp);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  component = glomap_variables.component.view();
  mm = glomap_variables.mm.view();
  mode = glomap_variables.mode.view();
  ncp = &glomap_variables.ncp;
  num_eps = glomap_variables.num_eps.view();
  topmode = &glomap_variables.topmode;
  { const int _e1 = (*topmode);
  for (imode = mode_ait_insol; imode <= _e1; ++imode) {
    if (mode(imode)) {
      if ((imode < mode_sup_insol)) {
        tmode = (imode - 3);
      } else {
        tmode = (imode - 4);
      }
      { const int _e2 = nbox;
      for (jl = 1; jl <= _e2; ++jl) {
        if ((nd(jl, imode) > num_eps(imode))) {
          for (int _i3 = 1; _i3 <= glomap_variables.ncp; ++_i3)
            cp_coag_added(_i3) = 0;
          for (int _i4 = 1; _i4 <= glomap_variables.ncp; ++_i4)
            totage(_i4) = 0.0;
          for (int _i5 = 1; _i5 <= glomap_variables.ncp; ++_i5)
            totage1(_i5) = 0.0;
          for (int _i6 = 1; _i6 <= glomap_variables.ncp; ++_i6)
            totage2(_i6) = 0.0;
          for (int _i7 = 1; _i7 <= glomap_variables.ncp; ++_i7)
            f_mm(_i7) = 0.0;
          naged = 0.0;
          { const int _e8 = nchemg;
          for (jv = 1; jv <= _e8; ++jv) {
            totage_jv = 0.0;
            naged_jv(jv) = 0.0;
            if (condensable(jv)) {
              icp = condensable_choice(jv);
              f_mm(icp) = (mm_gas(jv) / mm(icp));
              totage_jv = (ageterm1(jl, (imode - 4), jv) / f_mm(icp));
              totage(icp) = (totage(icp) + totage_jv);
              totage1(icp) = (totage1(icp) + totage_jv);
              if ((cp_coag_added(icp) == 0)) {
                { const int _e9 = mode_cor_sol;
                for (jmode = mode_nuc_sol; jmode <= _e9; ++jmode) {
                  totage_jv = (totage_jv + (ageterm2(jl, jmode, (imode - 4), icp) / f_mm(icp)));
                  totage(icp) = (totage(icp) + (ageterm2(jl, jmode, (imode - 4), icp) / f_mm(icp)));
                  totage2(icp) = (totage2(icp) + (ageterm2(jl, jmode, (imode - 4), icp) / f_mm(icp)));
                } }
                cp_coag_added(icp) = 1;
              }
              age1ptcl = (((wetdp(jl, imode) * wetdp(jl, imode)) / dimen(jv)) / dimen(jv));
              naged_jv(jv) = ((totage_jv / age1ptcl) / 10.0);
              naged = (naged + naged_jv(jv));
            }
          } }
          if ((naged > num_eps(imode))) {
            if ((naged > nd(jl, imode))) {
              naged = nd(jl, imode);
              for (int _i10 = 1; _i10 <= glomap_variables.ncp; ++_i10)
                totage(_i10) = ((totage(_i10) * nd(jl, imode)) / naged);
            }
            ndinsnew = (nd(jl, imode) - naged);
            ndsolnew = (nd(jl, tmode) + naged);
            if (([&]() { double _sum12 = 0; for (int _i11 = 1; _i11 <= glomap_variables.ncp; ++_i11)  _sum12 += (totage(_i11)); return _sum12; }() > 0.0)) {
              { const int _e13 = (*ncp);
              for (icp = 1; icp <= _e13; ++icp) {
                if (component(tmode, icp)) {
                  if ((imode == mode_ait_insol)) {
                    if ((((icp == cp_su)) && ((nmasagedsuintr52 > 0)))) {
                      bud_aer_mas(jl, nmasagedsuintr52) = (bud_aer_mas(jl, nmasagedsuintr52) + (totage(icp) * f_mm(icp)));
                    }
                    if ((((icp == cp_oc)) && ((nmasagedocintr52 > 0)))) {
                      bud_aer_mas(jl, nmasagedocintr52) = (bud_aer_mas(jl, nmasagedocintr52) + (totage(icp) * f_mm(icp)));
                    }
                    if ((((icp == cp_so)) && ((nmasagedsointr52 > 0)))) {
                      bud_aer_mas(jl, nmasagedsointr52) = (bud_aer_mas(jl, nmasagedsointr52) + (totage(icp) * f_mm(icp)));
                    }
                    if ((((icp == cp_bc)) && ((nmasagedbcintr52 > 0)))) {
                      bud_aer_mas(jl, nmasagedbcintr52) = (bud_aer_mas(jl, nmasagedbcintr52) + (naged * md(jl, imode, icp)));
                    }
                    if ((((icp == cp_oc)) && ((nmasagedocintr52 > 0)))) {
                      bud_aer_mas(jl, nmasagedocintr52) = (bud_aer_mas(jl, nmasagedocintr52) + (naged * md(jl, imode, icp)));
                    }
                    if ((((icp == cp_mp)) && ((nmasagedmpintr52 > 0)))) {
                      bud_aer_mas(jl, nmasagedmpintr52) = (bud_aer_mas(jl, nmasagedmpintr52) + (naged * md(jl, imode, icp)));
                    }
                  }
                  if ((imode == mode_acc_insol)) {
                    throw std::runtime_error("ukca_ageing: lines 359-382 not ported (not run in the BOMEX reference)");
                  }
                  if ((imode == mode_cor_insol)) {
                    throw std::runtime_error("ukca_ageing: lines 387-410 not ported (not run in the BOMEX reference)");
                  }
                  if ((imode == mode_sup_insol)) {
                    throw std::runtime_error("ukca_ageing: lines 415-438 not ported (not run in the BOMEX reference)");
                  }
                  if (component(imode, icp)) {
                    md(jl, tmode, icp) = (((((nd(jl, tmode) * md(jl, tmode, icp)) + (naged * md(jl, imode, icp))) + (totage1(icp) * f_mm(icp)))) / ndsolnew);
                  } else {
                    md(jl, tmode, icp) = ((((nd(jl, tmode) * md(jl, tmode, icp)) + (totage1(icp) * f_mm(icp)))) / ndsolnew);
                  }
                }
              } }
            }
            nd(jl, imode) = ndinsnew;
            mdt(jl, imode) = 0.0;
            { const int _e14 = (*ncp);
            for (icp = 1; icp <= _e14; ++icp) {
              if (component(imode, icp)) {
                mdt(jl, imode) = (mdt(jl, imode) + md(jl, imode, icp));
              }
            } }
            nd(jl, tmode) = ndsolnew;
            mdt(jl, tmode) = 0.0;
            { const int _e15 = (*ncp);
            for (icp = 1; icp <= _e15; ++icp) {
              if (component(tmode, icp)) {
                mdt(jl, tmode) = (mdt(jl, tmode) + md(jl, tmode, icp));
              }
            } }
          }
        }
      } }
    }
  } }
  return;
}

}  // namespace lfric::physics::uk
