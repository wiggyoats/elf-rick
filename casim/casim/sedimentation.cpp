// Port of CASIM sedimentation.f90.
#include "physics/casim/sedimentation.hpp"

#include <cfloat>

#include "physics/casim/casim_parent.hpp"
#include "physics/casim/distributions.hpp"
#include "physics/casim/mphys_constants.hpp"
#include "physics/casim/mphys_switches.hpp"
#include "physics/casim/passive_fields.hpp"
#include "physics/casim/process_routines.hpp"
#include "physics/casim/special.hpp"
#include "physics/casim/thresholds.hpp"
#include "physics/um/lsp_sedim_eulexp.hpp"

namespace lfric::physics::casim {

using namespace sedimentation;

// initialise_sedr
void initialise_sedr() {
  const int nz = mphys_parameters::nz;
  flux_n1 = A1<double>(1, nz);
  flux_n2 = A1<double>(1, nz);
  flux_n3 = A1<double>(1, nz);
  Grho = A1<double>(1, nz);
}

// finalise_sedr
void finalise_sedr() {
  flux_n1 = A1<double>();
  flux_n2 = A1<double>();
  flux_n3 = A1<double>();
  Grho = A1<double>();
}

// select case (params%id) of sedr / sedr_1M_2M
static void select_processes(const hydro_params& params, process_name& iproc, process_name& iaproc) {
  using namespace process_routines;
  switch (params.id) {
    case 1: iproc = i_psedl; iaproc = i_asedl; break;  // cloud
    case 2: iproc = i_psedr; iaproc = i_asedr; break;  // rain
    case 3: iproc = i_psedi; iaproc = i_dsedi; break;  // ice
    case 4: iproc = i_pseds; iaproc = i_dseds; break;  // snow
    case 5: iproc = i_psedg; iaproc = i_dsedg; break;  // graupel
    default: break;
  }
}

// sedr (sedimentation.f90): original CASIM sedimentation (gamma functions evaluated every call)
void sedr(int ixy_inner, V2<double> qfields, V1<aerosol_active> /*aeroact*/, V1<aerosol_active> /*dustact*/,
          const hydro_params& params, V2<process_rate> procs, V2<process_rate> /*aerosol_procs*/,
          V1<double> precip1d, const bool* l_doaerosol) {
  using mphys_parameters::nz;
  using mphys_parameters::cloud_params;
  using mphys_parameters::ice_params;
  using mphys_parameters::rain_params;
  using mphys_switches::l_abelshipway;
  using mphys_switches::l_kfsm;
  using mphys_switches::l_sed_3mdiff;
  using mphys_switches::l_sed_icecloud_as_1m;
  using mphys_constants::rho0;
  using passive_fields::dz;
  using passive_fields::rdz_on_rho;
  using passive_fields::rho;
  using thresholds::thresh_small;
  (void)dz;

  double dn1, dn2;
  double m1, m2;
  double n1, n2;
  double hydro_mass;
  double n0 = uninit_value<double>(), lam = uninit_value<double>(), mu = uninit_value<double>();
  double u1r = uninit_value<double>(), u2r = uninit_value<double>(), u1r2, u2r2;
  double p1, p2;
  double sp1, sp2;
  double a_x, b_x, f_x, c_x;
  double a2_x, b2_x, f2_x;
  bool l_fluxin, l_fluxout;
  process_name iproc, iaproc;
  bool l_da_local;

  l_da_local = false;
  if (l_doaerosol != nullptr) l_da_local = *l_doaerosol;
  if (l_da_local) throw std::runtime_error("sedr: aerosol sedimentation (l_doaerosol) not ported");
  if (l_kfsm) throw std::runtime_error("sedr: l_kfsm not ported");
  if (l_sed_3mdiff) throw std::runtime_error("sedr: l_sed_3mdiff not ported");

  // precip diag
  for (int k = 1; k <= nz; ++k) {
    precip1d(k) = 0.0;
    flux_n1(k) = 0.0;
    Grho(k) = frpow(rho0 / rho(k, ixy_inner), params.g_x);
  }

  m1 = 0.0;
  m2 = 0.0;

  p1 = params.p1;
  p2 = params.p2;

  sp1 = params.p1;
  sp2 = params.p2;

  // we don't want flexible approach in this version....
  if (p1 != sp1 || p2 != sp2) throw std::runtime_error("sedr: Cannot have flexible sedimentation options with CASIM aerosol");

  a_x = params.a_x;
  b_x = params.b_x;

  f_x = params.f_x;
  c_x = params.c_x;
  a2_x = params.a2_x;
  b2_x = params.b2_x;
  f2_x = params.f2_x;

  if (params.l_2m)
    for (int k = 1; k <= nz; ++k) flux_n2(k) = 0.0;

  select_processes(params, iproc, iaproc);

  for (int k = nz - 1; k >= 1; --k) {
    // initialize to zero
    dn1 = 0.0;
    dn2 = 0.0;
    n1 = 0.0;
    n2 = 0.0;
    m1 = 0.0;
    m2 = 0.0;

    hydro_mass = qfields(k, params.i_1m);
    if (params.l_2m) m2 = qfields(k, params.i_2m);

    l_fluxin = false;
    l_fluxout = false;
    if (hydro_mass > thresh_small(params.i_1m)) l_fluxout = true;
    if (qfields(k + 1, params.i_1m) > thresh_small(params.i_1m)) l_fluxin = true;

    a_x = params.a_x;
    b_x = params.b_x;

    if (l_fluxout) {
      m1 = (hydro_mass / c_x);

      n0 = distributions::dist_n0(k, params.id);
      mu = distributions::dist_mu(k, params.id);
      lam = distributions::dist_lambda(k, params.id);
      (void)n0;

      n1 = m1 * rho(k, ixy_inner);
      n2 = m2 * rho(k, ixy_inner);

      u1r = a_x * Grho(k) *
            (frpow(lam, 1.0 + mu + sp1) * frpow(lam + f_x, -(1.0 + mu + sp1 + b_x))) *
            (gammafunc(1.0 + mu + sp1 + b_x) / gammafunc(1.0 + mu + sp1));

      if (params.l_2m)
        u2r = a_x * Grho(k) *
              (frpow(lam, 1.0 + mu + sp2) * frpow(lam + f_x, -(1.0 + mu + sp2 + b_x))) *
              (gammafunc(1.0 + mu + sp2 + b_x) / gammafunc(1.0 + mu + sp2));

      if (l_abelshipway && params.id == rain_params.id) {  // rain can use abel and shipway formulation
        u1r2 = a2_x * Grho(k) *
               (frpow(lam, 1.0 + mu + sp1) * frpow(lam + f2_x, -(1.0 + mu + sp1 + b2_x))) *
               (gammafunc(1.0 + mu + sp1 + b2_x) / gammafunc(1.0 + mu + sp1));
        u1r = u1r + u1r2;

        if (params.l_2m) {
          u2r2 = a2_x * Grho(k) *
                 (frpow(lam, 1.0 + mu + sp2) * frpow(lam + f2_x, -(1.0 + mu + sp2 + b2_x))) *
                 (gammafunc(1.0 + mu + sp2 + b2_x) / gammafunc(1.0 + mu + sp2));
          u2r = u2r + u2r2;
        }
      }

      // fall speeds shouldn't get too big...
      u1r = fmin2(u1r, params.maxv);

      // For clouds and ice, we only use a 1M representation of sedimentation
      if (params.id == cloud_params.id || params.id == ice_params.id) {
        if (l_sed_icecloud_as_1m) {
          if (params.l_2m) u2r = u1r;
        } else {
          if (params.l_2m) u2r = fmin2(u2r, params.maxv);
        }
      } else {
        if (params.l_2m) u2r = fmin2(u2r, params.maxv);
      }

      // fall speeds shouldn't be negative
      u1r = fmax2(u1r, 0.0);
      if (params.l_2m) u2r = fmax2(u2r, 0.0);

      flux_n1(k) = n1 * u1r;

      if (params.l_2m) flux_n2(k) = n2 * u2r;

      precip1d(k) = flux_n1(k) * c_x;
    }

    if (l_fluxout) {  // flux out (flux(k+1) will be zero if no flux in)
      dn1 = (flux_n1(k + 1) - flux_n1(k)) * rdz_on_rho(k, ixy_inner);
      if (params.l_2m) dn2 = (flux_n2(k + 1) - flux_n2(k)) * rdz_on_rho(k, ixy_inner);
    } else if (l_fluxin) {  // flux in, but not out
      dn1 = flux_n1(k + 1) * rdz_on_rho(k, ixy_inner);
      if (params.l_2m) dn2 = flux_n2(k + 1) * rdz_on_rho(k, ixy_inner);
    }

    procs(params.i_1m, iproc.id).column_data(k) = c_x * dn1;

    if (params.l_2m) procs(params.i_2m, iproc.id).column_data(k) = dn2;
  }
  (void)m1;
  (void)a2_x;
}

// sedr_1M_2M (sedimentation.f90): uses pre-calculated gamma functions (fixed shape), 1M or 2M only
void sedr_1m_2m(int ixy_inner, double step_length, V2<double> qfields, V1<aerosol_active> /*aeroact*/,
                V1<aerosol_active> /*dustact*/, const hydro_params& params, V2<process_rate> procs,
                V2<process_rate> /*aerosol_procs*/, V1<double> precip1d, const bool* l_doaerosol) {
  using mphys_parameters::nz;
  using mphys_parameters::cloud_params;
  using mphys_parameters::graupel_params;
  using mphys_parameters::ice_params;
  using mphys_parameters::rain_params;
  using mphys_parameters::snow_params;
  using mphys_switches::l_abelshipway;
  using mphys_switches::l_kfsm;
  using mphys_switches::l_sed_eulexp;
  using mphys_switches::l_sed_graupel_1m;
  using mphys_switches::l_sed_icecloud_as_1m;
  using mphys_switches::l_sed_rain_1m;
  using mphys_switches::l_sed_snow_1m;
  using mphys_constants::rho0;
  using passive_fields::dz;
  using passive_fields::rdz_on_rho;
  using passive_fields::rho;
  using thresholds::thresh_small;
  using casim_parent_mod::casim_parent;
  using casim_parent_mod::parent_um;

  double dn1, dn2;
  double m1, m2;
  double n1, n2;
  double hydro_mass;
  double n0, lam, mu;
  double u1r = uninit_value<double>(), u2r = uninit_value<double>(), u1r2, u2r2;
  double p1, p2;
  double sp1, sp2;
  double a_x, f_x, c_x;
  double a2_x, f2_x;
  bool l_fluxin, l_fluxout;

  // variables needed for lsp_sedim_eulexp (real_lsprec = real32)
  float lsp_sedim_c_x;
  float u1r_above, u2r_above;
  float m0;
  int points;
  float dhi[1], dhir[1], rhor[1], rhoin[1], mixratio_thislayer[1], flux_fromabove[1], fallspeed_fromabove[1],
      fallspeed_thislayer[1], total_flux_out[1];

  process_name iproc, iaproc;
  bool l_da_local;
  bool l_sedim_generic;

  if (l_doaerosol != nullptr) {
    l_da_local = *l_doaerosol;
  } else {
    l_da_local = false;
  }
  if (l_da_local) throw std::runtime_error("sedr_1M_2M: aerosol sedimentation (l_doaerosol) not ported");
  if (l_kfsm) throw std::runtime_error("sedr_1M_2M: l_kfsm not ported");

  l_sedim_generic = false;
  a_x = params.a_x;

  // precip diag
  for (int k = 1; k <= nz; ++k) {
    precip1d(k) = 0.0;
    flux_n1(k) = 0.0;
    Grho(k) = frpow(rho0 / rho(k, ixy_inner), params.g_x);
  }

  p1 = params.p1;
  p2 = params.p2;

  sp1 = params.p1;
  sp2 = params.p2;

  // we don't want flexible approach in this version....
  if (p1 != sp1 || p2 != sp2) throw std::runtime_error("sedr_1M_2M: Cannot have flexible sedimentation options with CASIM aerosol");

  f_x = params.f_x;
  c_x = params.c_x;
  lsp_sedim_c_x = float(c_x);
  a2_x = params.a2_x;
  f2_x = params.f2_x;

  if (params.l_2m)
    for (int k = 1; k <= nz; ++k) flux_n2(k) = 0.0;

  select_processes(params, iproc, iaproc);

  // initialise terminal velocity for level+1 before loop starts
  u1r_above = 0.0f;
  u2r_above = 0.0f;

  for (int k = nz - 1; k >= 1; --k) {
    // initialize to zero
    dn1 = 0.0;
    dn2 = 0.0;
    n1 = 0.0;
    n2 = 0.0;
    m2 = 0.0;

    hydro_mass = qfields(k, params.i_1m);
    if (params.l_2m) m2 = qfields(k, params.i_2m);

    if (casim_parent == parent_um && l_sed_eulexp) {
      l_fluxin = true;
      l_fluxout = true;
    } else {
      l_fluxin = false;
      l_fluxout = false;
      if (hydro_mass > thresh_small(params.i_1m)) l_fluxout = true;
      if (qfields(k + 1, params.i_1m) > thresh_small(params.i_1m)) l_fluxin = true;
    }

    a_x = params.a_x;
    (void)l_sedim_generic;

    if (l_fluxout) {
      m1 = (hydro_mass / c_x);

      n0 = distributions::dist_n0(k, params.id);
      mu = distributions::dist_mu(k, params.id);
      lam = distributions::dist_lambda(k, params.id);
      (void)n0;
      (void)mu;

      n1 = m1 * rho(k, ixy_inner);
      n2 = m2 * rho(k, ixy_inner);

      if (lam > 0.0) {
        u1r = a_x * Grho(k) *
              (frpow(lam, params.exp_1_mu_sp1) * frpow(lam + f_x, -(params.exp_1_mu_sp1_bx))) *
              (params.gam_1_mu_sp1_bx / params.gam_1_mu_sp1);
        if (params.l_2m)
          u2r = a_x * Grho(k) *
                (frpow(lam, params.exp_1_mu_sp2) * frpow(lam + f_x, -(params.exp_1_mu_sp2_bx))) *
                (params.gam_1_mu_sp2_bx / params.gam_1_mu_sp2);

        if (l_abelshipway && params.id == rain_params.id) {  // rain can use abel and shipway formulation
          u1r2 = a2_x * Grho(k) *
                 (frpow(lam, params.exp_1_mu_sp1) * frpow(lam + f2_x, -(params.exp_1_mu_sp1_b2x))) *
                 (params.gam_1_mu_sp1_b2x / params.gam_1_mu_sp1);
          u1r = u1r + u1r2;

          if (params.l_2m) {
            u2r2 = a2_x * Grho(k) *
                   (frpow(lam, params.exp_1_mu_sp2) * frpow(lam + f2_x, -(params.exp_1_mu_sp2_b2x))) *
                   (params.gam_1_mu_sp2_b2x / params.gam_1_mu_sp2);
            u2r = u2r + u2r2;
          }
        }

        // fall speeds shouldn't get too big...
        u1r = fmin2(u1r, params.maxv);

        // For clouds and ice, we only use a 1M representation of sedimentation
        if (params.id == cloud_params.id || params.id == ice_params.id) {
          if (l_sed_icecloud_as_1m) {
            if (params.l_2m) u2r = u1r;
          } else {
            if (params.l_2m) u2r = fmin2(u2r, params.maxv);
          }
        } else {
          if (params.l_2m) u2r = fmin2(u2r, params.maxv);
        }

        if ((params.id == rain_params.id && l_sed_rain_1m) || (params.id == snow_params.id && l_sed_snow_1m) ||
            (params.id == graupel_params.id && l_sed_graupel_1m)) {
          if (params.l_2m) u2r = u1r;
        }

        // fall speeds shouldn't be negative (can happen with original AS formulation)
        u1r = fmax2(u1r, 0.0);
        if (params.l_2m) u2r = fmax2(u2r, 0.0);
      } else {
        u1r = 0.0;
        if (params.l_2m) u2r = 0.0;
      }
      flux_n1(k) = n1 * u1r;

      if (params.l_2m) flux_n2(k) = n2 * u2r;

      // derive the sedimentation flux
      if (casim_parent == parent_um && l_sed_eulexp) {
        // use the method, which is based on UM and is most appropriate (and stable) for long timesteps
        if (hydro_mass < thresh_small(params.i_1m)) {
          u1r = 0.0;
          n1 = 0.0;
          if (params.l_2m) {
            u2r = 0.0;
            n2 = 0.0;
          }
        }

        points = 1;
        m0 = float(1e-10 / double(lsp_sedim_c_x));
        dhi[0] = float(step_length / dz(k, ixy_inner));
        dhir[0] = float(dz(k, ixy_inner) / step_length);
        rhoin[0] = float(rho(k, ixy_inner));
        rhor[0] = float(1.0 / rho(k, ixy_inner));
        mixratio_thislayer[0] = float(double(lsp_sedim_c_x) * n1 / rho(k, ixy_inner));
        flux_fromabove[0] = float(double(lsp_sedim_c_x) * flux_n1(k + 1));
        fallspeed_fromabove[0] = u1r_above;
        fallspeed_thislayer[0] = float(u1r);
        total_flux_out[0] = 0.0f;

        lsp_sedim_eulexp(points, m0, dhi, dhir, rhoin, rhor, flux_fromabove, fallspeed_thislayer,
                         mixratio_thislayer, fallspeed_fromabove, total_flux_out);
        flux_n1(k) = double(total_flux_out[0] / lsp_sedim_c_x);
        u1r_above = fallspeed_thislayer[0];

        if (params.l_2m) {
          points = 1;
          m0 = float(1e-10 / double(lsp_sedim_c_x));
          dhi[0] = float(step_length / dz(k, ixy_inner));
          dhir[0] = float(dz(k, ixy_inner) / step_length);
          rhoin[0] = float(rho(k, ixy_inner));
          rhor[0] = float(1.0 / rho(k, ixy_inner));
          mixratio_thislayer[0] = float(n2 / rho(k, ixy_inner));
          flux_fromabove[0] = float(flux_n2(k + 1));
          fallspeed_fromabove[0] = u2r_above;
          fallspeed_thislayer[0] = float(u2r);
          total_flux_out[0] = 0.0f;

          lsp_sedim_eulexp(points, m0, dhi, dhir, rhoin, rhor, flux_fromabove, fallspeed_thislayer,
                           mixratio_thislayer, fallspeed_fromabove, total_flux_out);
          flux_n2(k) = double(total_flux_out[0]);
          u2r_above = fallspeed_thislayer[0];
        }

        if (flux_n1(k) < DBL_EPSILON) {
          flux_n1(k) = 0.0;
          u1r_above = 0.0f;
        }

        // if the fallspeed is within a typical number value of the precision used in lsp_sedim_eulexp,
        // there is the chance a floating point error will occur on the next level down
        if (params.l_2m && (flux_n2(k) < DBL_EPSILON || double(u2r_above) < 1.0e5 * double(FLT_MIN))) {
          flux_n2(k) = 0.0;
          u2r_above = 0.0f;
        }
      }

      precip1d(k) = flux_n1(k) * c_x;  // diagnostic for precip
    }

    if (l_fluxout) {  // flux out (flux(k+1) will be zero if no flux in)
      dn1 = (flux_n1(k + 1) - flux_n1(k)) * rdz_on_rho(k, ixy_inner);
      if (params.l_2m) dn2 = (flux_n2(k + 1) - flux_n2(k)) * rdz_on_rho(k, ixy_inner);
    } else if (l_fluxin) {  // flux in, but not out
      dn1 = flux_n1(k + 1) * rdz_on_rho(k, ixy_inner);
      if (params.l_2m) dn2 = flux_n2(k + 1) * rdz_on_rho(k, ixy_inner);
    }

    procs(params.i_1m, iproc.id).column_data(k) = c_x * dn1;

    if (params.l_2m) procs(params.i_2m, iproc.id).column_data(k) = dn2;
  }
}

// terminal_velocity_CFL
void terminal_velocity_cfl(double dt, double vt, int& nsubseds_hydro, double& sed_length_hydro, int nsubseds_max,
                           double sed_length_max, double mindz) {
  using mphys_switches::cfl_vt_max;
  double cfl_vt = (dt * vt) / mindz;

  if (cfl_vt > cfl_vt_max) {
    nsubseds_hydro = std::max(1, int(std::ceil(cfl_vt / cfl_vt_max)));
    sed_length_hydro = dt / double(nsubseds_hydro);

    if (sed_length_hydro < sed_length_max) {
      nsubseds_hydro = nsubseds_max;
      sed_length_hydro = sed_length_max;
    }
  } else {
    nsubseds_hydro = 1;
    sed_length_hydro = dt;
  }
}

}  // namespace lfric::physics::casim
