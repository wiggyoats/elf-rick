// module lookup (lookup.f90)
#include "physics/casim/lookup.hpp"

namespace lfric::physics::casim {

// Gfunc (lookup.f90)
double gfunc(double mu, double p1, double p2, double p3) {
  double k3 = p2 - p1;
  double k1 = (p3 - p2) / k3;
  double k2 = (p1 - p3) / k3;
  return frpow(gammafunc(1.0 + mu + p1), k1) * frpow(gammafunc(1.0 + mu + p2), k2) * gammafunc(1.0 + mu + p3);
}

// Hfunc (lookup.f90)
double hfunc(double m1, double m2, double m3, double p1, double p2, double p3) {
  double k3 = p2 - p1;
  double k1 = (p3 - p2) / k3;
  double k2 = (p1 - p3) / k3;
  return std::exp(k1 * std::log(m1) + k2 * std::log(m2) + std::log(m3));
}

// set_mu_lookup (lookup.f90)
void set_mu_lookup(double p1, double p2, double p3, V1<double> ind, V1<double> val) {
  using lookup::min_mu;
  using lookup::nmu;
  using mphys_switches::max_mu;
  // assumed-shape dummies: lbound is 1 inside the routine, ubound = nmu (the arrays are allocated nmu long)
  int lb = 1;
  int ub = nmu;

  for (int i = lb; i <= ub; ++i) {
    ind(ind.lo + i - 1) = min_mu + (max_mu - min_mu) / (nmu - 1.0) * (i - 1);
    val(val.lo + i - 1) = gfunc(ind(ind.lo + i - 1), p1, p2, p3);
  }
}

// get_slope_generic (lookup.f90)
void get_slope_generic(const hydro_params& params, double& n0, double& lam, double& mu, double mass,
                       const double* num, const double* m3) {
  (void)m3;
  double m1 = mass / params.c_x;
  double m2;

  if (params.l_2m) {
    m2 = *num;
    mu = params.fix_mu;
    get_lam_n0_2m(m1, m2, params, lam, n0, params.id);
  } else {
    mu = params.fix_mu;
    n0 = params.fix_n0;
    get_lam_n0_1m(m1, params, lam, n0);
  }
  if (lam <= 0) {
    throw std::runtime_error("get_slope_generic: ERROR in lookup (bad values: lam <= 0)");
  }
}

// get_slope_generic_kf (lookup.f90)
void get_slope_generic_kf(int ixy_inner, int k, hydro_params& params, double& n0, double& lam, double& mu,
                          V1<double> lams, double mass, double Tk, const double* num, const double* m3) {
  (void)ixy_inner; (void)k; (void)lams; (void)Tk; (void)num; (void)m3;
  using mphys_switches::l_kfsm;

  if (l_kfsm) throw std::runtime_error("get_slope_generic_kf: l_kfsm not ported");

  double m1 = mass / params.c_x;

  mu = params.fix_mu;
  n0 = params.fix_n0;
  get_lam_n0_1m_kf(m1, params, lam, n0, params.id);

  if (lam <= 0) {
    throw std::runtime_error("get_slope_generic_kf: ERROR in lookup (bad values: lam <= 0)");
  }
}

// get_mu (lookup.f90)
void get_mu(double m1, double m2, double m3, double p1, double p2, double p3, double& mu,
            const V1<double>* mu_g_o, const V1<double>* mu_i_o) {
  using lookup::nmu;
  using mphys_switches::max_mu;

  A1<double> muG(1, nmu), muI(1, nmu);
  if (mu_g_o != nullptr && mu_i_o != nullptr) {
    for (int i = 1; i <= nmu; ++i) {
      muG(i) = (*mu_g_o)(mu_g_o->lo + i - 1);
      muI(i) = (*mu_i_o)(mu_i_o->lo + i - 1);
    }
  } else {
    for (int i = 1; i <= nmu; ++i) {
      muG(i) = lookup::mu_g(lookup::mu_g.lo + i - 1);
      muI(i) = lookup::mu_i(lookup::mu_i.lo + i - 1);
    }
  }

  double k1 = p3 - p2;
  double k2 = p1 - p3;

  double pos = fsign(1.0, k1 * k2);  // scaling to +-1 preserves precision for < condition

  double G = hfunc(m1, m2, m3, p1, p2, p3);

  if (pos * G < pos * muG(1)) {
    mu = -1.0e-10;  // small and negative so that it is picked up in checks later on
  } else {
    int i;
    for (i = 1; i <= nmu - 1; ++i) {
      if ((muG(i) - G) * (muG(i + 1) - G) <= 0.0) break;
    }

    if (i == nmu) {
      mu = max_mu;
    } else {
      mu = muI(i) + (G - muG(i)) / (muG(i + 1) - muG(i)) * (muI(i + 1) - muI(i));
    }
  }
}

// get_lam_n0_3M (lookup.f90)
void get_lam_n0_3m(double m1, double m2, double m3, const hydro_params& params, double mu, double& lam,
                   double& n0) {
  (void)m3;
  double l2 = 1.0 / (params.p2 - params.p1);

  lam = frpow((gammafunc(1.0 + mu + params.p2) / gammafunc(1.0 + mu + params.p1)) * (m1 / m2), l2);

  double m = m2;
  double p = params.p2;

  n0 = frpow(lam, p) * m * gammafunc(1.0 + mu) / gammafunc(1.0 + mu + p);
}

// get_lam_n0_2M (lookup.f90)
void get_lam_n0_2m(double m1, double m2, const hydro_params& params, double& lam, double& n0, int id) {
  using mphys_switches::l_kfsm;

  if (l_kfsm && id == 3) {
    // field formulation of ice psd, p2 can vary
    lam = frpow((params.gam_1_mu_p1 / gammafunc(1.0 + params.fix_mu + params.p2)) * (m2 / m1),
                1.0 / (params.p1 - params.p2));

    double m = m2;
    double p = params.p2;

    n0 = frpow(lam, p) * m * params.gam_1_mu / gammafunc(1.0 + params.fix_mu + p);
  } else {
    lam = frpow((params.gam_1_mu_p1 / params.gam_1_mu_p2) * (m2 / m1), params.inv_p1_p2);

    n0 = frpow(lam, params.p2) * m2 * params.gam_1_mu / params.gam_1_mu_p2;
  }
}

// get_lam_n0_1M (lookup.f90); n0 is intent(in)
void get_lam_n0_1m(double m1, const hydro_params& params, double& lam, double n0) {
  // m1**(-1.0) is compiled by gfortran as 1.0/m1
  lam = frpow(n0 * params.gam_1_mu_p1 / params.gam_1_mu * (1.0 / m1), params.inv_p1);
}

// get_lam_n0_1M_KF (lookup.f90); n0 is intent(in)
void get_lam_n0_1m_kf(double m1, const hydro_params& params, double& lam, double n0, int id) {
  using mphys_switches::l_kfsm;
  double na, nb;

  if (l_kfsm && id == 2) {
    // Rain: Abel and Boutle (2012)
    na = 0.22;
    nb = 2.2;
    lam = frpow(na * params.gam_1_mu_p1 * (1.0 / m1), 1.0 / (1 + params.fix_mu + params.p1 - nb));
  } else if (l_kfsm && id == 5) {
    // Graupel: Swann (LEM)
    na = 5.0e25;
    nb = -4.0;
    lam = frpow(na * params.gam_1_mu_p1 * (1.0 / m1), 1.0 / (1 + params.fix_mu + params.p1 - nb));
  } else {
    lam = frpow(n0 * params.gam_1_mu_p1 / params.gam_1_mu * (1.0 / m1), params.inv_p1);
  }
}

// get_n0 (lookup.f90)
void get_n0(double m, double p, double mu, double lam, double& n0) {
  n0 = m / (gammafunc(1 + mu + p) * frpow(lam, -p) / gammafunc(1 + mu));
}

// moment (lookup.f90)
double moment(double n0, double lam, double mu, double p) {
  return n0 * gammafunc(1 + mu + p) * frpow(lam, -p) / gammafunc(1 + mu);
}

}  // namespace lfric::physics::casim
