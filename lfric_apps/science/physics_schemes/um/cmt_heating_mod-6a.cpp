// cmt_heating_mod-6a (UM convection), ported from the preprocessed Fortran; draft by f2c.py
#include "science/physics_schemes/um/cmt_heating_mod-6a.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/fortran.hpp"
#include "support/farray.hpp"
#include "support/f2c_rt.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"

namespace lfric::physics {

// cmt_heating (cmt_heating_mod-6a.f90 lines 47-139)
void cmt_heating(int npnts, int nlev, double* z_theta_p, double* z_rho_p, double* exner_layer_centres_p, double* u_p, double* v_p, double* dubydt_p, double* dvbydt_p, double* dthbydt_p) {
  using planet_constants_mod::cp;
  V2<double> z_theta{z_theta_p, 1, (npnts), 1};
  V2<double> z_rho{z_rho_p, 1, (npnts), 1};
  V2<double> exner_layer_centres{exner_layer_centres_p, 1, (npnts), 0};
  V2<double> u{u_p, 1, (npnts), 1};
  V2<double> v{v_p, 1, (npnts), 1};
  V2<double> dubydt{dubydt_p, 1, (npnts), 1};
  V2<double> dvbydt{dvbydt_p, 1, (npnts), 1};
  V2<double> dthbydt{dthbydt_p, 1, (npnts), 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "CMT_HEATING";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] double dzkm14 = uninit_value<double>();
  [[maybe_unused]] double dzkp14 = uninit_value<double>();
  [[maybe_unused]] double dzk = uninit_value<double>();
  [[maybe_unused]] double uhat = uninit_value<double>();
  [[maybe_unused]] double vhat = uninit_value<double>();
  [[maybe_unused]] double ududt = uninit_value<double>();
  [[maybe_unused]] double vdvdt = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = (nlev - 1);
  for (k = 1; k <= _e1; ++k) {
    { const int _e2 = npnts;
    for (i = 1; i <= _e2; ++i) {
      dzkm14 = (z_theta(i, k) - z_rho(i, k));
      dzkp14 = (z_rho(i, (k + 1)) - z_theta(i, k));
      dzk = (z_rho(i, (k + 1)) - z_rho(i, k));
      uhat = ((((dzkp14 * u(i, k)) + (dzkm14 * u(i, (k + 1))))) / dzk);
      vhat = ((((dzkp14 * v(i, k)) + (dzkm14 * v(i, (k + 1))))) / dzk);
      ududt = ((uhat * (((dzkp14 * dubydt(i, k)) + (dzkm14 * dubydt(i, (k + 1)))))) / dzk);
      vdvdt = ((vhat * (((dzkp14 * dvbydt(i, k)) + (dzkm14 * dvbydt(i, (k + 1)))))) / dzk);
      dthbydt(i, k) = (dthbydt(i, k) - (((ududt + vdvdt)) / ((cp * exner_layer_centres(i, k)))));
    } }
  } }
  return;
}

}  // namespace lfric::physics
