// Port of CASIM ventfac.f90.
#include "physics/casim/ventfac.hpp"

#include "physics/casim/mphys_constants.hpp"
#include "physics/casim/mphys_parameters.hpp"
#include "physics/casim/mphys_switches.hpp"
#include "physics/casim/passive_fields.hpp"
#include "physics/casim/special.hpp"

namespace lfric::physics::casim {

// ventilation_3M (ventfac.f90)
void ventilation_3m(int ixy_inner, int k, double& V, double n0, double lam, double mu, const hydro_params& params) {
  using mphys_constants::Dv;
  using mphys_constants::rho0;
  using mphys_constants::visair;
  using mphys_parameters::vent_1;
  using mphys_parameters::vent_2;
  using mphys_switches::l_kfsm;
  using passive_fields::rho;

  double a_x = params.a_x;
  double b_x = params.b_x;
  double f_x = params.f_x;

  double Sc = visair / Dv;

  double T1 = vent_1 * (mu + 1.0) / lam;
  double T2 = vent_2 * frpow(Sc, 1.0 / 3.0) *
              frpow(a_x * frpow(rho0 / rho(k, ixy_inner), 0.5) * rho(k, ixy_inner) / visair, 0.5);

  V = 2.0 * mphys_constants::pi * n0 * rho(k, ixy_inner) *
      (T1 + T2 * gammafunc(0.5 * b_x + mu + 2.5) / gammafunc(1.0 + mu) *
                frpow(1.0 + 0.5 * f_x / lam, -(0.5 * b_x + mu + 2.5)) * frpow(lam, -0.5 * b_x - 1.5));
  if (l_kfsm) V = 0.5 * V;
}

// ventilation_1M_2M (ventfac.f90)
void ventilation_1m_2m(int ixy_inner, int k, double& V, double n0, double lam, double mu, const hydro_params& params) {
  using mphys_constants::Dv;
  using mphys_constants::rho0;
  using mphys_constants::visair;
  using mphys_parameters::vent_1;
  using mphys_parameters::vent_2;
  using mphys_switches::l_kfsm;
  using passive_fields::rho;

  double a_x = params.a_x;
  double b_x = params.b_x;
  double f_x = params.f_x;

  double Sc = visair / Dv;

  double T1 = vent_1 * (mu + 1.0) / lam;
  double T2 = vent_2 * frpow(Sc, 1.0 / 3.0) * std::sqrt(a_x * std::sqrt(rho0 * rho(k, ixy_inner)) / visair);

  V = 2.0 * mphys_constants::pi * n0 * rho(k, ixy_inner) *
      (T1 + T2 * params.gam_0p5bx_mu_2p5 / params.gam_1_mu *
                frpow(1.0 + 0.5 * f_x / lam, -(0.5 * b_x + mu + 2.5)) * frpow(lam, -0.5 * b_x - 1.5));
  if (l_kfsm) V = 0.5 * V;
}

}  // namespace lfric::physics::casim
