// trsrce-trsrce2a (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "ukca/gen/trsrce-trsrce2a.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "ukca/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/nlsizes_namelist_mod.hpp"
#include "science/physics_schemes/um/modules/conversions_mod.hpp"

namespace lfric::physics::uk {

// trsrce (trsrce-trsrce2a.f90 lines 41-230)
void trsrce(int rows, int row_length, int offx, int offy, int halo_i, int halo_j, double* r_theta_levels_p, double* r_rho_levels_p, double* theta_p, double* q_p, double* qcl_p, double* qcf_p, double* exner_p, double* rho_p, V2<double> tracer_v, V2<double> srce_v, int level, double timestep, int i_hour, int i_minute, double amp) {
  using planet_constants_mod::kappa;
  using planet_constants_mod::c_virtual;
  using planet_constants_mod::pref;
  using planet_constants_mod::cp;
  using nlsizes_namelist_mod::model_levels;
  using conversions_mod::pi;
  V3<double> r_theta_levels{r_theta_levels_p, (1 - halo_i), ((row_length + halo_i)) - ((1 - halo_i)) + 1, (1 - halo_j), ((rows + halo_j)) - ((1 - halo_j)) + 1, 0, (model_levels) - (0) + 1};
  V3<double> r_rho_levels{r_rho_levels_p, (1 - halo_i), ((row_length + halo_i)) - ((1 - halo_i)) + 1, (1 - halo_j), ((rows + halo_j)) - ((1 - halo_j)) + 1, 1, (model_levels)};
  V3<double> theta{theta_p, (1 - offx), ((row_length + offx)) - ((1 - offx)) + 1, (1 - offy), ((rows + offy)) - ((1 - offy)) + 1, 1, (model_levels)};
  V3<double> q{q_p, (1 - halo_i), ((row_length + halo_i)) - ((1 - halo_i)) + 1, (1 - halo_j), ((rows + halo_j)) - ((1 - halo_j)) + 1, 1, (model_levels)};
  V3<double> qcl{qcl_p, (1 - halo_i), ((row_length + halo_i)) - ((1 - halo_i)) + 1, (1 - halo_j), ((rows + halo_j)) - ((1 - halo_j)) + 1, 1, (model_levels)};
  V3<double> qcf{qcf_p, (1 - halo_i), ((row_length + halo_i)) - ((1 - halo_i)) + 1, (1 - halo_j), ((rows + halo_j)) - ((1 - halo_j)) + 1, 1, (model_levels)};
  V3<double> exner{exner_p, (1 - offx), ((row_length + offx)) - ((1 - offx)) + 1, (1 - offy), ((rows + offy)) - ((1 - offy)) + 1, 1, ((model_levels + 1))};
  V3<double> rho{rho_p, (1 - offx), ((row_length + offx)) - ((1 - offx)) + 1, (1 - offy), ((rows + offy)) - ((1 - offy)) + 1, 1, (model_levels)};
  V2<double> tracer = rebase(tracer_v, (1 - offx), (1 - offy));
  V2<double> srce = rebase(srce_v, 1, 1);
  const double factor = 1.0;
  const double tzero = 12.0;
  const std::string routinename = "TRSRCE";
  const int zhook_in = 0;
  const int zhook_out = 1;
  [[maybe_unused]] double dm = uninit_value<double>();
  [[maybe_unused]] double ts = uninit_value<double>();
  [[maybe_unused]] double thetav = uninit_value<double>();
  [[maybe_unused]] double exner_ave = uninit_value<double>();
  [[maybe_unused]] double rho_theta = uninit_value<double>();
  [[maybe_unused]] double rho1 = uninit_value<double>();
  [[maybe_unused]] double rho2 = uninit_value<double>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  ts = 1.0;
  if ((amp > 0.0)) {
    ts = (1.0 + (amp * std::cos((((((static_cast<double>(i_hour) + (static_cast<double>(i_minute) / 60.0)) - tzero)) * pi) / 12.0))));
  }
  ts = ((ts * timestep) * factor);
  if ((level < model_levels)) {
    { const int _e1 = rows;
    for (j = 1; j <= _e1; ++j) {
      { const int _e2 = row_length;
      for (i = 1; i <= _e2; ++i) {
        rho1 = (rho(i, j, level) / ((r_rho_levels(i, j, level) * r_rho_levels(i, j, level))));
        rho2 = (rho(i, j, (level + 1)) / ((r_rho_levels(i, j, (level + 1)) * r_rho_levels(i, j, (level + 1)))));
        dm = ((rho2 * ((r_theta_levels(i, j, level) - r_rho_levels(i, j, level)))) + (rho1 * ((r_rho_levels(i, j, (level + 1)) - r_theta_levels(i, j, level)))));
        if ((level == 1)) {
          dm = ((dm * ((r_rho_levels(i, j, 2) - r_theta_levels(i, j, 0)))) / ((r_rho_levels(i, j, 2) - r_rho_levels(i, j, 1))));
        }
        dm = (dm * ((((1.0 - q(i, j, level)) - qcl(i, j, level)) - qcf(i, j, level))));
        tracer(i, j) = (tracer(i, j) + ((srce(i, j) * ts) / dm));
      } }
    } }
  } else {
    { const int _e3 = rows;
    for (j = 1; j <= _e3; ++j) {
      { const int _e4 = row_length;
      for (i = 1; i <= _e4; ++i) {
        thetav = (theta(i, j, level) * ((((1.0 + ((q(i, j, level) * c_virtual))) - qcl(i, j, level)) - qcf(i, j, level))));
        exner_ave = (((frpow(exner(i, j, level), ((((kappa - 1.0)) / kappa))) + frpow(exner(i, j, (level + 1)), ((((kappa - 1.0)) / kappa))))) / 2.0);
        rho_theta = (pref / ((((kappa * cp) * exner_ave) * thetav)));
        rho1 = (rho(i, j, model_levels) / ((r_rho_levels(i, j, model_levels) * r_rho_levels(i, j, model_levels))));
        rho2 = (((rho1 + rho_theta)) * 0.5);
        dm = (rho2 * ((r_theta_levels(i, j, level) - r_rho_levels(i, j, level))));
        tracer(i, j) = (tracer(i, j) + ((srce(i, j) * ts) / dm));
      } }
    } }
  }
  return;
}

}  // namespace lfric::physics::uk
