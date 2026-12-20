// lift_cond_lev (UM convection/lift_cond_lev_5a.f90), l_mr_physics only.
#include "science/physics_schemes/um/lift_cond_lev_5a.hpp"

#include <cmath>
#include <stdexcept>

#include "support/fortran.hpp"
#include "science/physics_schemes/um/modules/bl_option_mod.hpp"
#include "science/physics_schemes/um/modules/gen_phys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"

namespace lfric::physics {

void lift_cond_lev(int npnts, int nlev, V1<int> k_plume, V1<double> pstar, V2<double> q, V2<double> t,
                   V2<double> p_theta_lev, V2<double> exner_rho, V2<double> z_rho, V1<double> T_lcl, V1<double> p_lcl,
                   V1<double> z_lcl, V1<double> qsat_lcl) {
  using bl_option_mod::one;
  using bl_option_mod::zero;
  using planet_constants_mod::kappa;
  using planet_constants_mod::pref;
  using planet_constants_mod::recip_kappa;
  using planet_constants_mod::repsilon;
  constexpr double a_bolton = 55.0, b_bolton = 2840.0, c_bolton = 3.5, d_bolton = 4.805;
  if (!gen_phys_inputs_mod::l_mr_physics) throw std::runtime_error("lift_cond_lev: l_mr_physics false not ported");

  for (int i = 1; i <= npnts; ++i) {
    const double vap_press = 0.01 * q(i, k_plume(i)) * p_theta_lev(i, k_plume(i)) / (repsilon + q(i, k_plume(i)));
    if (vap_press > zero) {
      T_lcl(i) = a_bolton + b_bolton / (c_bolton * std::log(t(i, k_plume(i))) - std::log(vap_press) - d_bolton);
      p_lcl(i) = p_theta_lev(i, k_plume(i)) * frpow(T_lcl(i) / t(i, k_plume(i)), recip_kappa);
    } else {
      T_lcl(i) = zero;
      p_lcl(i) = zero;
    }
  }
  qsat_mix(&qsat_lcl(1), &T_lcl(1), &p_lcl(1), npnts);

  for (int i = 1; i <= npnts; ++i) {
    const double exner_lcl = frpow(p_lcl(i) / pref, kappa);
    const double exner_surf = frpow(pstar(i) / pref, kappa);
    int k = 1;
    if (exner_lcl >= exner_surf) {
      z_lcl(i) = zero;
    } else if (exner_lcl < exner_surf && exner_lcl > exner_rho(i, k)) {
      const double factor = (exner_rho(i, k) - exner_lcl) / (exner_rho(i, k) - exner_surf);
      z_lcl(i) = (one - factor) * z_rho(i, k);
    }
    for (k = 2; k <= nlev; ++k) {
      if (exner_lcl >= exner_rho(i, k) && exner_lcl < exner_rho(i, k - 1)) {
        const double factor = (exner_rho(i, k) - exner_lcl) / (exner_rho(i, k) - exner_rho(i, k - 1));
        z_lcl(i) = (one - factor) * z_rho(i, k) + factor * z_rho(i, k - 1);
      }
    }
    if (exner_lcl < exner_rho(i, nlev)) z_lcl(i) = z_rho(i, nlev);
    z_lcl(i) = fmax2(z_lcl(i), z_rho(i, 2));
  }
}

}  // namespace lfric::physics
