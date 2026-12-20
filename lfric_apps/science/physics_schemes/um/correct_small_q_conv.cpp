// correct_small_q_conv (UM convection), ported from the preprocessed Fortran; draft by f2c.py
#include "science/physics_schemes/um/correct_small_q_conv.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/fortran.hpp"
#include "support/farray.hpp"
#include "support/f2c_rt.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/wtrac_conv_mod.hpp"
#include "science/physics_schemes/um/modules/umprintmgr.hpp"

namespace lfric::physics {

// correct_small_q_conv (correct_small_q_conv.f90 lines 42-205)
void correct_small_q_conv(int ni, int npnts, int nlev, int n_wtrac, int* index1_p, double timestep, double qmin, double* r2rho_th_p, double* dr_across_th_p, double* q_p, std::string field_to_check, std::string conv_type, double* dqbydt_p, void* wtrac_e_p) {
  using wtrac_conv_mod::l_wtrac_conv;
  using umprintmgr::printstatus;
  using umprintmgr::prstatus_normal;
  V1<int> index1{index1_p, 1};
  V2<double> r2rho_th{r2rho_th_p, 1, (npnts), 1};
  V2<double> dr_across_th{dr_across_th_p, 1, (npnts), 1};
  V2<double> q{q_p, 1, (npnts), 1};
  V2<double> dqbydt{dqbydt_p, 1, (npnts), 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "CORRECT_SMALL_Q_CONV";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int i_wt = uninit_value<int>();
  [[maybe_unused]] double ratio_wt = uninit_value<double>();
  [[maybe_unused]] A1<double> qminincolumn(1, ni);
  [[maybe_unused]] A1<double> temp1(1, ni);
  [[maybe_unused]] A2<double> delta_dqbydt(1, ni, 1, nlev);
  [[maybe_unused]] lg flag_correct = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = ni;
  for (j = 1; j <= _e1; ++j) {
    i = index1(j);
    qminincolumn(j) = q(i, nlev);
  } }
  { const int _e2 = (nlev - 1);
  for (k = 1; k <= _e2; ++k) {
    { const int _e3 = ni;
    for (j = 1; j <= _e3; ++j) {
      i = index1(j);
      if ((q(i, k) < qminincolumn(j))) {
        qminincolumn(j) = q(i, k);
      }
    } }
  } }
  { const int _e4 = ni;
  for (j = 1; j <= _e4; ++j) {
    qminincolumn(j) = fmax2(qmin, qminincolumn(j));
  } }
  flag_correct = false;
  { const int _e5 = 2; const int _s6 = (-1);
  for (k = nlev; _s6 > 0 ? k <= _e5 : k >= _e5; k += _s6) {
    { const int _e7 = ni;
    for (j = 1; j <= _e7; ++j) {
      i = index1(j);
      delta_dqbydt(j, k) = 0.0;
      if ((dqbydt(i, k) != 0.0)) {
        temp1(j) = (q(i, k) + (dqbydt(i, k) * timestep));
        if ((temp1(j) < qminincolumn(j))) {
          delta_dqbydt(j, k) = ((((qminincolumn(j) - q(i, k))) / timestep) - dqbydt(i, k));
          dqbydt(i, (k - 1)) = (dqbydt(i, (k - 1)) - (((((((qminincolumn(j) - q(i, k))) / timestep) - dqbydt(i, k))) * ((r2rho_th(i, k) * dr_across_th(i, k)))) / ((r2rho_th(i, (k - 1)) * dr_across_th(i, (k - 1))))));
          dqbydt(i, k) = (((qminincolumn(j) - q(i, k))) / timestep);
          flag_correct = true;
        }
      }
    } }
  } }
  if (((l_wtrac_conv && (field_to_check == "water")) && flag_correct)) {
    throw std::runtime_error("correct_small_q_conv: lines 163-183 not ported (not run in the BOMEX reference)");
  }
  if ((field_to_check == "water")) {
    k = 1;
    { const int _e8 = ni;
    for (j = 1; j <= _e8; ++j) {
      i = index1(j);
      temp1(j) = (q(i, k) + (dqbydt(i, k) * timestep));
      if (((temp1(j) < qminincolumn(j)) && (printstatus >= prstatus_normal))) {
        throw std::runtime_error("correct_small_q_conv: lines 195-198 not ported (not run in the BOMEX reference)");
      }
    } }
  }
  return;
}

}  // namespace lfric::physics
