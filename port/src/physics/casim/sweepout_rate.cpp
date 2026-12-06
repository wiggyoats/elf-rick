// Port of CASIM sweepout_rate.f90.
#include "physics/casim/sweepout_rate.hpp"

#include "physics/casim/mphys_constants.hpp"
#include "physics/casim/special.hpp"

namespace lfric::physics::casim {

// sweepout (sweepout_rate.f90)
double sweepout(double n0, double lam, double mu, const hydro_params& params, double rho, const bool* mass_weight) {
  using mphys_constants::pi;
  using mphys_constants::rho0;

  double arg3 = 3.0 + params.b_x + mu;
  double coef = 1.0;
  if (mass_weight != nullptr) {
    if (*mass_weight) {
      arg3 = arg3 + params.d_x;
      coef = params.c_x;
    }
  }

  double G3_b_mu = gammafunc(arg3);
  double G1_mu = gammafunc(1.0 + mu);
  return coef * (pi * n0 * params.a_x / 4.0) * G3_b_mu / G1_mu * frpow(1.0 + params.f_x / lam, -arg3) *
         frpow(lam, 1 + mu - arg3) * frpow(rho0 / rho, params.g_x);
}

// sweepout_1M2M (sweepout_rate.f90)
double sweepout_1m2m(double n0, double lam, const hydro_params& params, double rho, const bool* mass_weight) {
  using mphys_constants::pi;
  using mphys_constants::rho0;

  double arg3 = 3.0 + params.b_x + params.fix_mu;
  double G3_b_mu = params.gam_3_bx_mu;
  double coef = 1.0;

  if (mass_weight != nullptr) {
    if (*mass_weight) {
      arg3 = arg3 + params.d_x;
      G3_b_mu = params.gam_3_bx_mu_dx;
      coef = params.c_x;
    }
  }

  double G1_mu = params.gam_1_mu;

  return coef * (pi * n0 * params.a_x / 4.0) * G3_b_mu / G1_mu * frpow(1.0 + params.f_x / lam, -arg3) *
         frpow(lam, 1 + params.fix_mu - arg3) * frpow(rho0 / rho, params.g_x);
}

// binary_collection (sweepout_rate.f90)
double binary_collection(double n0_Xin, double lam_X, double mu_X, double n0_Yin, double lam_Y, double mu_Y,
                         const hydro_params& params_X, const hydro_params& params_Y, double rho,
                         const bool* mass_weight) {
  using mphys_constants::pi;
  using mphys_constants::rho0;

  double arg1_X = 1.0 + mu_X;
  double arg2_X = 2.0 + mu_X;
  double arg3_X = 3.0 + mu_X;
  double arg1_Y = 1.0 + mu_Y;
  double arg2_Y = 2.0 + mu_Y;
  double arg3_Y = 3.0 + mu_Y;
  double coef = 1.0;
  if (mass_weight != nullptr) {
    if (*mass_weight) {
      arg1_Y = arg1_Y + params_Y.d_x;
      arg2_Y = arg2_Y + params_Y.d_x;
      arg3_Y = arg3_Y + params_Y.d_x;
      coef = params_Y.c_x;
    }
  }

  double G1_X = gammafunc(arg1_X);
  double G2_X = gammafunc(arg2_X);
  double G3_X = gammafunc(arg3_X);
  double G1_Y = gammafunc(arg1_Y);
  double G2_Y = gammafunc(arg2_Y);
  double G3_Y = gammafunc(arg3_Y);

  double l_X1 = frpow(lam_X, -arg1_X);
  double l_X2 = frpow(lam_X, -arg2_X);
  double l_X3 = frpow(lam_X, -arg3_X);
  double l_Y1 = frpow(lam_Y, -arg1_Y);
  double l_Y2 = frpow(lam_Y, -arg2_Y);
  double l_Y3 = frpow(lam_Y, -arg3_Y);

  double n0_X = n0_Xin * frpow(lam_X, mu_X + 1.0) / gammafunc(1.0 + mu_X);
  double n0_Y = n0_Yin * frpow(lam_Y, mu_Y + 1.0) / gammafunc(1.0 + mu_Y);

  double V_X = params_X.a_x * frpow(lam_X, -params_X.b_x) * frpow(rho0 / rho, params_X.g_x) *
               gammafunc(1.0 + mu_X + params_X.d_x + params_X.b_x) / gammafunc(1.0 + mu_X + params_X.d_x);

  double V_Y = params_Y.a_x * frpow(lam_Y, -params_Y.b_x) * frpow(rho0 / rho, params_Y.g_x) *
               gammafunc(1.0 + mu_Y + params_Y.d_x + params_Y.b_x) / gammafunc(1.0 + mu_Y + params_Y.d_x);

  double delV = fmax2(fmax2(V_X, V_Y) / 4.0, std::fabs(V_X - V_Y));

  return coef * 0.25 * pi * n0_X * n0_Y * delV *
         (l_X3 * l_Y1 * G1_Y * G3_X + 2.0 * l_X2 * l_Y2 * G2_Y * G2_X + l_X1 * l_Y3 * G3_Y * G1_X);
}

// binary_collection_1M2M (sweepout_rate.f90)
double binary_collection_1m2m(double n0_Xin, double lam_X, double n0_Yin, double lam_Y,
                              const hydro_params& params_X, const hydro_params& params_Y, double rho,
                              const bool* mass_weight) {
  using mphys_constants::pi;
  using mphys_constants::rho0;

  double mu_X = params_X.fix_mu;
  double mu_Y = params_Y.fix_mu;

  double arg1_X = 1.0 + params_X.fix_mu;
  double arg2_X = 2.0 + params_X.fix_mu;
  double arg3_X = 3.0 + params_X.fix_mu;
  double arg1_Y = 1.0 + params_Y.fix_mu;
  double arg2_Y = 2.0 + params_Y.fix_mu;
  double arg3_Y = 3.0 + params_Y.fix_mu;

  double G1_X = params_X.gam_1_mu;
  double G2_X = params_X.gam_2_mu;
  double G3_X = params_X.gam_3_mu;
  double G1_Y = params_Y.gam_1_mu;
  double G2_Y = params_Y.gam_2_mu;
  double G3_Y = params_Y.gam_3_mu;
  double coef = 1.0;
  if (mass_weight != nullptr) {
    if (*mass_weight) {
      arg1_Y = arg1_Y + params_Y.d_x;
      arg2_Y = arg2_Y + params_Y.d_x;
      arg3_Y = arg3_Y + params_Y.d_x;
      G1_Y = params_Y.gam_1_mu_dx;
      G2_Y = params_Y.gam_2_mu_dx;
      G3_Y = params_Y.gam_3_mu_dx;
      coef = params_Y.c_x;
    }
  }

  double l_X1 = frpow(lam_X, -arg1_X);
  double l_X2 = frpow(lam_X, -arg2_X);
  double l_X3 = frpow(lam_X, -arg3_X);
  double l_Y1 = frpow(lam_Y, -arg1_Y);
  double l_Y2 = frpow(lam_Y, -arg2_Y);
  double l_Y3 = frpow(lam_Y, -arg3_Y);

  double n0_X = n0_Xin * frpow(lam_X, mu_X + 1.0) / gammafunc(1.0 + mu_X);
  double n0_Y = n0_Yin * frpow(lam_Y, mu_Y + 1.0) / gammafunc(1.0 + mu_Y);

  double V_X = params_X.a_x * frpow(lam_X, -params_X.b_x) * frpow(rho0 / rho, params_X.g_x) *
               params_X.gam_1_mu_dx_bx / params_X.gam_1_mu_dx;

  double V_Y = params_Y.a_x * frpow(lam_Y, -params_Y.b_x) * frpow(rho0 / rho, params_Y.g_x) *
               params_Y.gam_1_mu_dx_bx / params_Y.gam_1_mu_dx;

  double delV = fmax2(fmax2(V_X, V_Y) / 4.0, std::fabs(V_X - V_Y));

  return coef * 0.25 * pi * n0_X * n0_Y * delV *
         (l_X3 * l_Y1 * G1_Y * G3_X + 2.0 * l_X2 * l_Y2 * G2_Y * G2_X + l_X1 * l_Y3 * G3_Y * G1_X);
}

}  // namespace lfric::physics::casim
