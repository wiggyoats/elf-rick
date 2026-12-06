// module lookup (lookup.f90). Module variables in namespace lookup; routines in lfric::physics::casim.
// get_lam_n0 is the generic of four specifics, overloaded by argument count:
//   3M (m1,m2,m3,params,mu,lam,n0)   2M (m1,m2,params,lam,n0,id)
//   1M (m1,params,lam,n0)  [n0 intent(in)]   1M_KF (m1,params,lam,n0,id)  [n0 intent(in)]
// Optional dummies are pointers (nullptr when absent).
#pragma once

#include "physics/casim/casim_common.hpp"
#include "physics/casim/mphys_parameters.hpp"
#include "physics/casim/mphys_switches.hpp"
#include "physics/casim/special.hpp"

namespace lfric::physics::casim::lookup {

constexpr int nmu = 501;
inline double min_mu = 0.0;  // ( max_mu = 35 )
inline A1<double> mu_g, mu_i;
inline A1<double> mu_g_sed, mu_i_sed;

}  // namespace lfric::physics::casim::lookup

namespace lfric::physics::casim {

double gfunc(double mu, double p1, double p2, double p3);
double hfunc(double m1, double m2, double m3, double p1, double p2, double p3);
inline double Gfunc(double mu, double p1, double p2, double p3) { return gfunc(mu, p1, p2, p3); }
inline double Hfunc(double m1, double m2, double m3, double p1, double p2, double p3) {
  return hfunc(m1, m2, m3, p1, p2, p3);
}

// ind and val are nmu long (assumed-shape dummies in Fortran; lbound taken from the view).
void set_mu_lookup(double p1, double p2, double p3, V1<double> ind, V1<double> val);

void get_slope_generic(const hydro_params& params, double& n0, double& lam, double& mu, double mass,
                       const double* num = nullptr, const double* m3 = nullptr);

// lams has 2 elements
void get_slope_generic_kf(int ixy_inner, int k, hydro_params& params, double& n0, double& lam, double& mu,
                          V1<double> lams, double mass, double Tk, const double* num = nullptr,
                          const double* m3 = nullptr);

void get_mu(double m1, double m2, double m3, double p1, double p2, double p3, double& mu,
            const V1<double>* mu_g_o = nullptr, const V1<double>* mu_i_o = nullptr);

void get_lam_n0_3m(double m1, double m2, double m3, const hydro_params& params, double mu, double& lam,
                   double& n0);
void get_lam_n0_2m(double m1, double m2, const hydro_params& params, double& lam, double& n0, int id);
void get_lam_n0_1m(double m1, const hydro_params& params, double& lam, double n0);
void get_lam_n0_1m_kf(double m1, const hydro_params& params, double& lam, double n0, int id);

inline void get_lam_n0(double m1, double m2, double m3, const hydro_params& params, double mu, double& lam,
                       double& n0) {
  get_lam_n0_3m(m1, m2, m3, params, mu, lam, n0);
}
inline void get_lam_n0(double m1, double m2, const hydro_params& params, double& lam, double& n0, int id) {
  get_lam_n0_2m(m1, m2, params, lam, n0, id);
}
inline void get_lam_n0(double m1, const hydro_params& params, double& lam, double n0) {
  get_lam_n0_1m(m1, params, lam, n0);
}
inline void get_lam_n0(double m1, const hydro_params& params, double& lam, double n0, int id) {
  get_lam_n0_1m_kf(m1, params, lam, n0, id);
}

void get_n0(double m, double p, double mu, double lam, double& n0);
double moment(double n0, double lam, double mu, double p);

}  // namespace lfric::physics::casim
