// Port of CASIM aerosol_routines.f90 (module aerosol_routines); see aerosol_routines.hpp for what is ported.
#include "physics/casim/aerosol_routines.hpp"

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <stdexcept>

#include "physics/casim/lognormal_funcs.hpp"
#include "physics/casim/mphys_constants.hpp"
#include "physics/casim/special.hpp"
#include "physics/fortran.hpp"
#include "physics/casim/mphys_parameters.hpp"
#include "physics/casim/mphys_switches.hpp"
#include "physics/casim/thresholds.hpp"

namespace lfric::physics::casim {

// allocate_aerosol (aerosol_routines.f90)
void allocate_aerosol(aerosol_phys* aerophys, int nphys, aerosol_chem* aerochem, int nchem, int nmodes,
                      const aerosol_phys* initphys, const aerosol_chem* initchem) {
  // First allocate aerophys
  for (int k = 1; k <= nphys; ++k) {
    aerosol_phys& a = aerophys[k - 1];
    a.nmodes = nmodes;
    a.N.allocate(std::max(1, nmodes));
    a.M.allocate(std::max(1, nmodes));
    a.rd.allocate(std::max(1, nmodes));
    a.sigma.allocate(std::max(1, nmodes));
    a.rpart.allocate(std::max(1, nmodes));

    if (initphys != nullptr) a = *initphys;
  }

  // Then allocate aerochem
  for (int k = 1; k <= nchem; ++k) {
    aerosol_chem& c = aerochem[k - 1];
    c.nmodes = nmodes;
    c.vanthoff.allocate(std::max(1, nmodes));
    c.massmole.allocate(std::max(1, nmodes));
    c.density.allocate(std::max(1, nmodes));
    c.epsv.allocate(std::max(1, nmodes));
    c.beta.allocate(std::max(1, nmodes));
    c.bk.allocate(std::max(1, nmodes));

    // Fortran tests present(initphys) here but assigns initchem (looks like a bug: never reached with only one present)
    if (initphys != nullptr) {
      if (initchem == nullptr) throw std::runtime_error("allocate_aerosol: initphys present without initchem");
      c = *initchem;
    }
  }
}

// deallocate_aerosol (aerosol_routines.f90)
void deallocate_aerosol(aerosol_phys* aerophys, int nphys, aerosol_chem* aerochem, int nchem) {
  for (int k = 1; k <= nphys; ++k) {
    aerosol_phys& a = aerophys[k - 1];
    a.N.d = std::vector<double>();
    a.M.d = std::vector<double>();
    a.rd.d = std::vector<double>();
    a.sigma.d = std::vector<double>();
    a.rpart.d = std::vector<double>();
  }
  for (int k = 1; k <= nchem; ++k) {
    aerosol_chem& c = aerochem[k - 1];
    c.vanthoff.d = std::vector<double>();
    c.massmole.d = std::vector<double>();
    c.density.d = std::vector<double>();
    c.epsv.d = std::vector<double>();
    c.beta.d = std::vector<double>();
    c.bk.d = std::vector<double>();
  }
}

// examine_aerosol (aerosol_routines.f90). With aerosol processing (l_process) the activated aerosol is also
// diagnosed: not ported.
void examine_aerosol(V2<double> aerofields, V2<double> qfields, V1<aerosol_phys> aerophys, V1<aerosol_chem> aerochem,
                     V1<aerosol_active> aeroact, V1<aerosol_phys> dustphys, V1<aerosol_chem> dustchem,
                     V1<aerosol_active> dustact, V1<aerosol_active> aeroice, V1<aerosol_active> dustliq, int icall) {
  using mphys_parameters::nz;
  using namespace mphys_switches;
  (void)aeroice; (void)dustliq; (void)icall;
  if (l_process) throw std::runtime_error("examine_aerosol: aerosol processing (l_process) not ported");
  for (int k = 1; k <= nz; ++k) {
    const double density = aerochem(k).density(1);
    for (int imode = 1; imode <= aero_index.nccn; ++imode) {
      const double mode_N = aerofields(k, aero_index.ccn_n(imode));
      const double mode_M = aerofields(k, aero_index.ccn_m(imode));
      const double mode_K = aerofields(k, aero_index.ccn_k(imode));
      if (mode_N > thresholds::ccn_tidy && mode_M > thresholds::ccn_tidy * DBL_EPSILON) {
        aerophys(k).N(imode) = mode_N;
        aerophys(k).M(imode) = mode_M;
        aerophys(k).rd(imode) = MNtoRm(mode_M, mode_N, density, aerophys(k).sigma(imode));
        aerochem(k).bk(imode) = mode_K;
      } else {
        aerophys(k).N(imode) = 0.0;
        aerophys(k).M(imode) = 0.0;
        aerophys(k).rd(imode) = 0.0;
        aerochem(k).bk(imode) = 0.0;
      }
    }
    aerosol_active& a = aeroact(k);
    a.nact = 0.0;
    a.mact = 0.0;
    a.rcrit = 999.0;
    a.mact_mean = 0.0;
    a.nact2 = 0.0;
    a.nact1 = 0.0;
    a.mact1 = 0.0;
    a.rcrit1 = 999.0;
    a.rcrit2 = 999.0;
    a.mact2 = 0.0;
    a.mact2_mean = 0.0;
    a.mact1_mean = 0.0;
    a.nratio1 = 0.0;
    a.nratio2 = 0.0;
  }
  if (!l_warm) {
    for (int k = 1; k <= nz; ++k) {
      const double density = dustchem(k).density(1);
      (void)qfields;
      for (int imode = 1; imode <= aero_index.nin; ++imode) {
        double mode_N = aerofields(k, aero_index.in_n(imode));
        double mode_M = aerofields(k, aero_index.in_m(imode));
        if (mode_M < 0 || mode_N < 0) {
          // (the Fortran warns once, "Using pragmatic hack to continue")
          aerosol_routines::l_warned_of_prag_hack = true;
          if (mode_M < 0) mode_M = thresholds::aeromass_small;
          if (mode_N < 0) mode_N = thresholds::aeronumber_small;
        }
        dustphys(k).N(imode) = mode_N;
        dustphys(k).M(imode) = mode_M;
        dustphys(k).rd(imode) = MNtoRm(mode_M, mode_N, density, dustphys(k).sigma(imode));
      }
      aerosol_active& d = dustact(k);
      d.nact = 0.0;
      d.mact = 0.0;
      d.rcrit = 999.0;
      d.mact_mean = 0.0;
      d.nact1 = 0.0;
      d.nratio1 = 0.0;
      d.mact1 = 0.0;
      d.rcrit1 = 999.0;
      d.mact1_mean = 0.0;
      d.mact2 = 0.0;
      d.nact2 = 0.0;
      d.nratio2 = 0.0;
      d.rcrit2 = 999.0;
      d.mact2_mean = 0.0;
      d.mact3 = 0.0;
      d.nact3 = 0.0;
      d.nratio3 = 0.0;
      d.rcrit3 = 999.0;
      d.mact3_mean = 0.0;
    }
  }
}

// AbdulRazzakGhan2000 (aerosol_routines.f90)
void abdulrazzakghan2000(double w, double p, double T, const aerosol_phys& phys, const aerosol_chem& chem,
                         V1<double> nccn, double& smax, const aerosol_active* active_phys, double& nccn_active,
                         bool& l_useactive) {
  using namespace mphys_constants;
  using mphys_switches::l_active_inarg2000;
  using mphys_switches::l_ukca_casim;
  using thresholds::ccn_tidy;
  l_useactive = false;
  if (active_phys) l_useactive = active_phys->nact > ccn_tidy && l_active_inarg2000;
  if (l_useactive) throw std::runtime_error("abdulrazzakghan2000: already activated aerosol (l_useactive) not ported");
  nccn_active = 0.0;
  const int nmodes = phys.nmodes;
  std::vector<double> s_cr(std::size_t(std::max(nmodes, 0)));

  const double Tc = T - 273.15;  // Temperature (C)
  const double Ak = 2.0 * Mw * zetasa / (Ru * T * rhow);
  const double alpha = g * (Lv / (mp_eps * cp * T) - 1) / (T * Rd);
  const double es = (100.0 * 6.1121) * std::exp((18.678 - Tc / (234.5)) * Tc / (257.14 + Tc));
  const double gamma_var = mp_eps * p / es + fipow(Lv, 2) / (Rv * fipow(T, 2) * cp);
  const double bigG = 1.0 / (rhow * (Rv * T / (es * Dv) + Lv * (Lv / (Rv * T) - 1) / (ka * T)));
  const double zeta = (2.0 / 3.0) * Ak * frpow(w * alpha / bigG, 0.5);
  double rsmax2 = 0.0;
  for (int i = 1; i <= nmodes; ++i) {
    if (phys.N(i) > ccn_tidy) {
      double Bk;
      if (l_ukca_casim)
        Bk = chem.bk(i);
      else
        Bk = chem.vanthoff(i) * Mw * chem.density(i) / (chem.massmole(i) * rhow);
      s_cr[std::size_t(i - 1)] = (2.0 / std::sqrt(Bk)) * frpow(Ak / (3.0 * phys.rd(i)), 1.5);
      const double eta = frpow(w * alpha / bigG, 1.5) / (2.0 * pi * rhow * gamma_var * phys.N(i));
      const double f1 = 0.5 * std::exp(2.5 * fipow(std::log(phys.sigma(i)), 2));
      const double f2 = 1.0 + 0.25 * std::log(phys.sigma(i));
      const double sc = s_cr[std::size_t(i - 1)];
      rsmax2 = rsmax2 + (f1 * frpow(zeta / eta, 1.5) + f2 * frpow(sc * sc / (eta + 3.0 * zeta), .75)) / (sc * sc);
    }
  }
  smax = std::sqrt(1.0 / rsmax2);
  for (int i = 1; i <= nmodes; ++i) nccn(i) = 0.0;
  for (int i = 1; i <= nmodes; ++i) {
    if (phys.N(i) > ccn_tidy) {
      const double error_func =
          1.0 - std::erf(2.0 * std::log(s_cr[std::size_t(i - 1)] / smax) / (3.0 * std::sqrt(2.0) * std::log(phys.sigma(i))));
      nccn(i) = 0.5 * phys.N(i) * error_func;
      nccn(i) = fmin2(nccn(i), .999 * phys.N(i));
      if (nccn(i) < ccn_tidy) nccn(i) = 0.0;
    }
  }
  for (int i = 1; i <= nmodes; ++i) nccn(i) = .99 * nccn(i);  // Don't allow all aerosol to be removed.
}

// moment_logn (aerosol_routines.f90)
double moment_logn(double N, double rm, double sigma, double p) {
  return N * frpow(rm, p) * std::exp(.5 * p * p * fipow(std::log(sigma), 2));
}

// upperpartial_moment_logn (aerosol_routines.f90)
double upperpartial_moment_logn(double N, double rm, double sigma, double p, double rcrit) {
  if (rcrit == 0.0) return moment_logn(N, rm, sigma, p);
  return N * frpow(rm, p) * std::exp(.5 * p * p * fipow(std::log(sigma), 2)) * .5 *
         casim_erfc((std::log(rcrit / rm) / std::log(sigma) - p * std::log(sigma)) / std::sqrt(2.0));
}

// invert_partial_moment_betterapprox (aerosol_routines.f90)
double invert_partial_moment_betterapprox(double mup, double p, double N, double rm, double sigma) {
  constexpr double small_frac = 1e-6;
  double frac;
  if (mup == 0.0)
    frac = DBL_EPSILON;
  else
    frac = mup / (N * frpow(rm, p)) * std::exp(-.5 * p * p * std::log(sigma) * std::log(sigma));
  if (frac >= 1.0 - DBL_EPSILON) frac = .999;
  if (frac > small_frac) {
    const double x = normal_quantile(frac);
    return rm * std::exp(x * std::log(sigma) + p * std::log(sigma) * std::log(sigma));
  }
  return 0.0;
}

// normal_quantile (aerosol_routines.f90)
double normal_quantile(double p) {
  const double c0 = 2.515517, c1 = 0.802853, c2 = 0.010328;
  const double d1 = 1.432788, d2 = 0.189269, d3 = 0.001308;
  double pp = p, x;
  if (p <= DBL_EPSILON) {
    x = DBL_MAX;
  } else if (p >= 1.0 - DBL_EPSILON) {
    x = -DBL_MAX;
  } else {
    if (p > 0.5) pp = 1.0 - p;
    const double t = std::sqrt(std::log(1.0 / (pp * pp)));
    x = t - (c0 + c1 * t + c2 * t * t) / (1.0 + d1 * t + d2 * t * t + d3 * t * t * t);
    if (p > 0.5) x = -x;
  }
  return x;
}

}  // namespace lfric::physics::casim
