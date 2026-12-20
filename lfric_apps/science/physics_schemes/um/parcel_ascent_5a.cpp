// parcel_ascent (UM convection/parcel_ascent_5a.f90), undilute ascent, l_mr_physics.
#include "science/physics_schemes/um/parcel_ascent_5a.hpp"

#include <stdexcept>

#include "support/fortran.hpp"
#include "science/physics_schemes/um/modules/bl_option_mod.hpp"
#include "science/physics_schemes/um/modules/cv_run_mod.hpp"
#include "science/physics_schemes/um/modules/gen_phys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/water_constants_mod.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"

namespace lfric::physics {

void parcel_ascent(int npnts, int model_levels, V1<int> nlcl, V1<int> k_plume, bool l_dilute, V1<double> sl_plume,
                   V1<double> qw_plume, V2<double> t, V2<double> tl, V2<double> qcl, V2<double> qcf, V2<double> qw,
                   V2<double> t_dens_env, V2<double> p_theta_lev, V2<double> exner_theta_levels, V2<double> z_theta,
                   V2<double> entrain_fraction, V2<double> T_parc, V2<double> t_parc_dil, V2<double> ql_parc,
                   V2<double> buoyancy, V2<double> buoyancy_dil, V2<double> env_svl, V2<double> par_svl,
                   V2<double> par_svl_dil, V2<double> denv_bydz, V2<double> dpar_bydz, V2<double> dqsatdz) {
  using namespace bl_option_mod;
  using namespace planet_constants_mod;
  using water_constants_mod::lc;
  using water_constants_mod::tm;
  (void)nlcl; (void)entrain_fraction; (void)t_parc_dil; (void)buoyancy_dil; (void)par_svl_dil;
  if (l_dilute) throw std::runtime_error("parcel_ascent: dilute ascent not ported");
  if (cv_run_mod::plume_water_load != 0) throw std::runtime_error("parcel_ascent: plume_water_load not ported");
  if (!gen_phys_inputs_mod::l_mr_physics) throw std::runtime_error("parcel_ascent: l_mr_physics false not ported");
  const double gamma_dry = grcp;

  A1<double> th_ref(1, npnts), th_par_km1(1, npnts), t_ref(1, npnts);
  A2<double> qsat_env(1, npnts, 1, model_levels), qsat_lev(1, npnts, 1, model_levels), t_dens_parc(1, npnts, 1, model_levels),
      qv_parc(1, npnts, 1, model_levels);

  for (int ii = 1; ii <= npnts; ++ii) {
    th_ref(ii) = tl(ii, k_plume(ii)) / exner_theta_levels(ii, k_plume(ii));
    th_par_km1(ii) = th_ref(ii);
  }
  for (int k = 1; k <= model_levels; ++k) qsat_mix(&qsat_env(1, k), &t(1, k), &p_theta_lev(1, k), npnts);

  for (int k = 1; k <= model_levels; ++k) {
    for (int ii = 1; ii <= npnts; ++ii) t_ref(ii) = th_ref(ii) * exner_theta_levels(ii, k);
    qsat_mix(&qsat_lev(1, k), &t_ref(1), &p_theta_lev(1, k), npnts);

    for (int ii = 1; ii <= npnts; ++ii) {
      double lrcp_const, l_const, lrcp_const_env, l_const_env;
      if (t_ref(ii) > tm) {
        lrcp_const = lcrcp;
        l_const = lc;
      } else {
        lrcp_const = lsrcp;
        l_const = ls;
      }
      if (t(ii, k) > tm) {
        lrcp_const_env = lcrcp;
        l_const_env = lc;
      } else {
        lrcp_const_env = lsrcp;
        l_const_env = ls;
      }
      const double dq_sat_env = repsilon * l_const_env * qsat_env(ii, k) / (r * fipow(t(ii, k), 2));
      const double dq_sat_par = repsilon * l_const * qsat_lev(ii, k) / (r * fipow(t_ref(ii), 2));

      double q_liq_parc = fmax2(zero, (qw_plume(ii) - qsat_lev(ii, k) -
                                       dq_sat_par * (sl_plume(ii) - gamma_dry * z_theta(ii, k) - t_ref(ii))) /
                                          (one + lrcp_const * dq_sat_par));
      const double q_liq_env =
          fmax2(zero, (qw(ii, k) - qsat_env(ii, k) - dq_sat_env * (tl(ii, k) - t(ii, k))) / (one + lrcp_const_env * dq_sat_env));
      ql_parc(ii, k) = q_liq_parc + qcl(ii, k) + qcf(ii, k) - q_liq_env;
      T_parc(ii, k) = sl_plume(ii) - gamma_dry * z_theta(ii, k) + lrcp_const * ql_parc(ii, k);

      if (t_ref(ii) <= tm && T_parc(ii, k) > tm) {
        const double lrcp_const_parc = lcrcp;
        q_liq_parc = fmax2(zero, (qw_plume(ii) - qsat_lev(ii, k) -
                                  dq_sat_par * (sl_plume(ii) - gamma_dry * z_theta(ii, k) - t_ref(ii))) /
                                     (one + lrcp_const_parc * dq_sat_par));
        ql_parc(ii, k) = q_liq_parc + qcl(ii, k) + qcf(ii, k) - q_liq_env;
        T_parc(ii, k) = sl_plume(ii) - gamma_dry * z_theta(ii, k) + lrcp_const_parc * ql_parc(ii, k);
      }
      T_parc(ii, k) = fmax2(T_parc(ii, k), 1.0e-12);

      const double q_vap_parc = qw_plume(ii) - ql_parc(ii, k);
      qv_parc(ii, k) = q_vap_parc;
      t_dens_parc(ii, k) = T_parc(ii, k) * (one + c_virtual * q_vap_parc - ql_parc(ii, k));

      if (k > 1 && k < model_levels - 1) {
        const double z_pr = (z_theta(ii, k + 1) - z_theta(ii, k)) / (z_theta(ii, k) - z_theta(ii, k - 1));
        const double th_par = T_parc(ii, k) / exner_theta_levels(ii, k);
        th_ref(ii) = th_par * (one + z_pr) - th_par_km1(ii) * z_pr;
        if (th_ref(ii) <= zero) th_ref(ii) = th_par_km1(ii);
        if (th_par > zero) th_par_km1(ii) = th_par;
      }
    }
  }

  for (int k = 1; k <= model_levels; ++k)
    for (int ii = 1; ii <= npnts; ++ii) {
      buoyancy(ii, k) = t_dens_parc(ii, k) - t_dens_env(ii, k);
      env_svl(ii, k) = t_dens_env(ii, k) + gamma_dry * z_theta(ii, k);
      par_svl(ii, k) = t_dens_parc(ii, k) + gamma_dry * z_theta(ii, k);
    }

  for (int k = 1; k <= model_levels; ++k) {
    if (k >= 2) {
      qsat_mix(&qsat_lev(1, k), &T_parc(1, k), &p_theta_lev(1, k), npnts);
      for (int ii = 1; ii <= npnts; ++ii) {
        const double dz = z_theta(ii, k) - z_theta(ii, k - 1);
        dpar_bydz(ii, k) = (par_svl(ii, k) - par_svl(ii, k - 1)) / dz;
        denv_bydz(ii, k) = (env_svl(ii, k) - env_svl(ii, k - 1)) / dz;
        const double dtdz = (T_parc(ii, k) - T_parc(ii, k - 1)) / dz;
        double l_const;
        if (T_parc(ii, k) > tm) l_const = lc;
        else l_const = ls;
        dqsatdz(ii, k) = (qsat_lev(ii, k) / (r * T_parc(ii, k))) * (dtdz * repsilon * l_const / T_parc(ii, k) + g);
      }
    } else {
      for (int ii = 1; ii <= npnts; ++ii) {
        dpar_bydz(ii, k) = zero;
        denv_bydz(ii, k) = zero;
        dqsatdz(ii, k) = zero;
      }
    }
  }
}

}  // namespace lfric::physics
