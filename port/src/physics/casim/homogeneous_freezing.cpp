// homogeneous_freezing (homogeneous_freezing.f90)
#include "physics/casim/homogeneous_freezing.hpp"

#include "physics/casim/distributions.hpp"
#include "physics/casim/mphys_constants.hpp"
#include "physics/casim/mphys_parameters.hpp"
#include "physics/casim/mphys_switches.hpp"
#include "physics/casim/passive_fields.hpp"
#include "physics/casim/process_routines.hpp"
#include "physics/casim/qsat_casim_func.hpp"
#include "physics/casim/special.hpp"
#include "physics/casim/thresholds.hpp"

namespace lfric::physics::casim {

// ihom_rain (homogeneous_freezing.f90): immersion freezing of rain drops (Bigg 1953)
void ihom_rain(int ixy_inner, double dt, int nz, V1<lg> l_Tcold, V2<double> qfields, V1<lg> l_sigevap,
               V1<aerosol_active> aeroact, V1<aerosol_active> dustliq, V2<process_rate> procs,
               V2<process_rate> aerosol_procs) {
  using passive_fields::exner;
  using passive_fields::rho;
  using mphys_switches::i_am4;
  using mphys_switches::i_am7;
  using mphys_switches::i_am8;
  using mphys_switches::i_am9;
  using mphys_switches::i_ng;
  using mphys_switches::i_nr;
  using mphys_switches::i_qg;
  using mphys_switches::i_qr;
  using mphys_switches::i_th;
  using mphys_switches::l_process;
  using process_routines::i_dhomr;
  using process_routines::i_homr;
  using mphys_parameters::graupel_params;
  using mphys_parameters::rain_params;
  using mphys_constants::pi;
  using thresholds::thresh_small;
  using distributions::dist_lambda;
  using distributions::dist_mu;
  using distributions::dist_n0;

  double dmass = uninit_value<double>(), dnumber = uninit_value<double>(), dmac = uninit_value<double>(),
         coef = uninit_value<double>(), dmadl = uninit_value<double>();
  double n0 = uninit_value<double>(), lam = uninit_value<double>(), mu = uninit_value<double>();
  double th = uninit_value<double>();
  double qr = uninit_value<double>(), nr = uninit_value<double>();
  double Tc = uninit_value<double>();

  const double A_bigg = 0.66, B_bigg = 100.0;

  bool l_condition = false, l_freezeall = false;
  const bool l_ziegler = true;

  for (int k = 1; k <= nz; ++k) {
    if (l_Tcold(k)) {
      th = qfields(k, i_th);
      Tc = th * exner(k, ixy_inner) - 273.15;
      qr = qfields(k, i_qr);
      if (rain_params.l_2m) {
        nr = qfields(k, i_nr);
      } else {
        nr = 1000.;  // PRAGMATIC SM HACK
      }

      l_condition = (Tc < -4.0 && qr > thresh_small(i_qr) && !l_sigevap(k));
      l_freezeall = false;
      if (l_condition) {
        n0 = dist_n0(k, rain_params.id);
        mu = dist_mu(k, rain_params.id);
        lam = dist_lambda(k, rain_params.id);

        if (l_ziegler) {
          dnumber = (((B_bigg * (std::exp(-A_bigg * Tc) - 1.0)) * rho(k, ixy_inner)) * qr) / rain_params.density;
          dnumber = fmin2(dnumber, nr / dt);
          dmass = (qr / nr) * dnumber;
        } else {
          coef = (((((B_bigg * (pi / 6.0)) * (std::exp(-A_bigg * Tc) - 1.0)) / rho(k, ixy_inner)) * n0) /
                  ((lam * lam) * lam)) /
                 gammafunc(1.0 + mu);

          dmass = ((coef * rain_params.c_x) * frpow(lam, -rain_params.d_x)) *
                  gammafunc((4.0 + mu) + rain_params.d_x);

          dnumber = coef * gammafunc(4.0 + mu);
        }

        // PRAGMATIC HACK - FIX ME: if most of the drops are frozen, do all of them
        if (dmass * dt > 0.95 * qr || dnumber * dt > 0.95 * nr) {
          dmass = qr / dt;
          dnumber = nr / dt;
          l_freezeall = true;
        }
        (void)l_freezeall;

        procs(i_qr, i_homr.id).column_data(k) = -dmass;
        procs(i_qg, i_homr.id).column_data(k) = dmass;

        if (rain_params.l_2m) {
          procs(i_nr, i_homr.id).column_data(k) = -dnumber;
        }
        if (graupel_params.l_2m) {
          procs(i_ng, i_homr.id).column_data(k) = dnumber;
        }
        // 3-moment code is commented out in the Fortran

        if (l_process) {
          dmac = (dnumber * aeroact(k).mact2_mean) * aeroact(k).nratio2;
          dmac = fmin2(dmac, aeroact(k).mact2 / dt);

          aerosol_procs(i_am8, i_dhomr.id).column_data(k) = dmac;
          aerosol_procs(i_am4, i_dhomr.id).column_data(k) = -dmac;

          // Dust already in the liquid phase
          dmadl = (dnumber * dustliq(k).mact2_mean) * dustliq(k).nratio2;
          dmadl = fmin2(dmadl, dustliq(k).mact2 / dt);
          if (dmadl != 0.0) {
            aerosol_procs(i_am9, i_dhomr.id).column_data(k) = -dmadl;
            aerosol_procs(i_am7, i_dhomr.id).column_data(k) = dmadl;
          }
        }
      }
    }
  }
}

// ihom_droplets (homogeneous_freezing.f90): homogeneous freezing of cloud drops (Wisener 1972)
void ihom_droplets(int ixy_inner, double dt, int nz, V1<lg> l_Tcold, V2<double> qfields,
                   V1<aerosol_active> aeroact, V1<aerosol_active> dustliq, V2<process_rate> procs,
                   V2<process_rate> aerosol_procs) {
  using passive_fields::exner;
  using passive_fields::pressure;
  using passive_fields::rho;
  using passive_fields::w;
  using mphys_switches::i_am4;
  using mphys_switches::i_am7;
  using mphys_switches::i_am8;
  using mphys_switches::i_am9;
  using mphys_switches::i_ni;
  using mphys_switches::i_nl;
  using mphys_switches::i_qi;
  using mphys_switches::i_ql;
  using mphys_switches::i_qv;
  using mphys_switches::i_th;
  using mphys_switches::l_process;
  using process_routines::i_dhomc;
  using process_routines::i_homc;
  using mphys_parameters::cloud_params;
  using mphys_parameters::ice_params;
  using mphys_parameters::T_hom_freeze;
  using mphys_constants::cp;
  using mphys_constants::Dv;
  using mphys_constants::g;
  using mphys_constants::Lf;
  using mphys_constants::Lv;
  using mphys_constants::pi;
  using mphys_constants::Rd;
  using mphys_constants::Rv;
  using thresholds::thresh_tidy;

  double dmass = uninit_value<double>(), dnumber = uninit_value<double>(), dmac = uninit_value<double>(),
         dmadl = uninit_value<double>();
  double th = uninit_value<double>();
  double qv = uninit_value<double>(), ql = uninit_value<double>();
  double Tc = uninit_value<double>();
  double Tk = uninit_value<double>(), cap = uninit_value<double>(), rhoi = uninit_value<double>(),
         Ei = uninit_value<double>(), Ew = uninit_value<double>(), bm = uninit_value<double>(),
         Ai = uninit_value<double>(), B0 = uninit_value<double>(), Bis = uninit_value<double>(),
         aw = uninit_value<double>(), dnumberi = uninit_value<double>(), ka = uninit_value<double>(),
         min_homog_ni = uninit_value<double>(), dniraw = uninit_value<double>(), d0_homog = uninit_value<double>();
  const bool l_use_critical_w = true;  // ni controlled by w and environmental conditions
  const bool l_use_ni_limit = false;   // ni limited to max per timestep
  bool l_condition = false;

  for (int k = 1; k <= nz; ++k) {
    if (l_Tcold(k)) {
      th = qfields(k, i_th);
      Tc = th * exner(k, ixy_inner) - 273.15;
      ql = qfields(k, i_ql);

      l_condition = (Tc < T_hom_freeze && ql > thresh_tidy(i_ql));
      if (l_condition) {
        dmass = fmin2(ql, (cp * (T_hom_freeze - Tc)) / Lf) / dt;
        if (cloud_params.l_2m) {
          dnumber = (dmass * (qfields(k, i_nl))) / ql;
          dnumberi = dnumber;  // this will be overwritten if l_use_critical_W is used

          // limit production to 1/cc in timestep
          if (l_use_ni_limit) {
            dnumberi = fmin2(dnumber, 1e2);
            dmass = (qfields(k, i_ql) * dnumberi) / qfields(k, i_nl);
          }

          if (l_use_critical_w) {
            // alternative limiter based on w (Field et al. 2014)
            qv = qfields(k, i_qv);
            Tk = th * exner(k, ixy_inner);
            ka = ((5.69 + 0.017 * (Tk - 273.15)) * 1e-5) * 418.6;

            cap = 1.0;  // assume spheres and radius used
            rhoi = 200.0;
            min_homog_ni = 1e2;  // kg-1
            d0_homog = 50e-6;    // m

            Ei = (qisaturation(Tk, pressure(k, ixy_inner) / 100.) * pressure(k, ixy_inner)) /
                 (qisaturation(Tk, pressure(k, ixy_inner) / 100.) + 0.62198);  // vap press over ice [Pa]
            Ew = (qsaturation(Tk, pressure(k, ixy_inner) / 100.) * pressure(k, ixy_inner)) /
                 (qsaturation(Tk, pressure(k, ixy_inner) / 100.) + 0.62198);  // vap press over liq [Pa]

            bm = 1.0 / qv + (Lv * Lf) / ((cp * Rv) * fipow(Tk, 2));
            Ai = 1.0 / ((rhoi * fipow(Lf, 2)) / ((ka * Rv) * fipow(Tk, 2)) + ((rhoi * Rv) * Tk) / (Ei * Dv));
            B0 = ((((4.0 * pi) * cap) * rhoi) * Ai) / rho(k, ixy_inner);
            Bis = (bm * B0) * (Ew / Ei - 1.0);
            aw = (g / (Rd * Tk)) * ((Lv * Rd) / ((cp * Rv) * Tk) - 1.0);

            dnumberi = ((fmax2(w(k, ixy_inner), 0.0) * (aw / Bis)) / d0_homog) / dt;  // convert to a rate
            dniraw = dnumberi;
            (void)dniraw;
            // make max just below limit
            dnumberi = fmin2(dnumber * 0.90, fmax2(min_homog_ni, dnumberi));
          }
        }

        procs(i_ql, i_homc.id).column_data(k) = -dmass;
        procs(i_qi, i_homc.id).column_data(k) = dmass;

        if (cloud_params.l_2m) {
          procs(i_nl, i_homc.id).column_data(k) = -dnumber;
          if (ice_params.l_2m) {
            procs(i_ni, i_homc.id).column_data(k) = dnumberi;
          }
        }

        if (l_process) {
          dmac = (dnumber * aeroact(k).mact1_mean) * aeroact(k).nratio1;
          dmac = fmin2(dmac, aeroact(k).mact1 / dt);

          aerosol_procs(i_am8, i_dhomc.id).column_data(k) = dmac;
          aerosol_procs(i_am4, i_dhomc.id).column_data(k) = -dmac;

          // Dust already in the liquid phase
          dmadl = (dnumber * dustliq(k).mact1_mean) * dustliq(k).nratio1;
          dmadl = fmin2(dmadl, dustliq(k).mact1 / dt);
          if (dmadl != 0.0) {
            aerosol_procs(i_am9, i_dhomc.id).column_data(k) = -dmadl;
            aerosol_procs(i_am7, i_dhomc.id).column_data(k) = dmadl;
          }
        }
      }
    }
  }
}

}  // namespace lfric::physics::casim
