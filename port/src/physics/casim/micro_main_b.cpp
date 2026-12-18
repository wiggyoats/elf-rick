// Port of CASIM micro_main.f90: microphysics_common (the control routine of the microphysics).
#include <algorithm>
#include <array>
#include <initializer_list>

#include "physics/casim/aerosol_routines.hpp"
#include "physics/casim/micro_main.hpp"

#include "physics/casim/accretion.hpp"
#include "physics/casim/adjust_deposition.hpp"
#include "physics/casim/aggregation.hpp"
#include "physics/casim/autoconversion.hpp"
#include "physics/casim/breakup.hpp"
#include "physics/casim/casim_parent.hpp"
#include "physics/casim/casim_stph.hpp"
#include "physics/casim/condensation.hpp"
#include "physics/casim/distributions.hpp"
#include "physics/casim/evaporation.hpp"
#include "physics/casim/generic_diagnostic_variables.hpp"
#include "physics/casim/graupel_embryo.hpp"
#include "physics/casim/graupel_wetgrowth.hpp"
#include "physics/casim/homogeneous_freezing.hpp"
#include "physics/casim/ice_accretion.hpp"
#include "physics/casim/ice_deposition.hpp"
#include "physics/casim/ice_melting.hpp"
#include "physics/casim/ice_multiplication.hpp"
#include "physics/casim/ice_nucleation.hpp"
#include "physics/casim/mphys_parameters.hpp"
#include "physics/casim/mphys_switches.hpp"
#include "physics/casim/mphys_tidy.hpp"
#include "physics/casim/passive_fields.hpp"
#include "physics/casim/preconditioning.hpp"
#include "physics/casim/process_routines.hpp"
#include "physics/casim/sedimentation.hpp"
#include "physics/casim/snow_autoconversion.hpp"
#include "physics/casim/sum_procs.hpp"
#include "physics/casim/type_process.hpp"

namespace lfric::physics::casim {

using namespace micro_main;

namespace {

// (/ a, b, c /): a Fortran array constructor of process names, as a view valid for the whole expression
inline V1<process_name> pnv(std::initializer_list<process_name> l) {
  return V1<process_name>{const_cast<process_name*>(l.begin()), 1, int(l.size())};
}

}  // namespace

// local named process-name list `name` (a view) for optional arguments that need an lvalue
#define PNLIST(name, ...)                          \
  process_name name##_arr[] = {__VA_ARGS__};       \
  V1<process_name> name{name##_arr, 1, int(sizeof(name##_arr) / sizeof(name##_arr[0]))}

// microphysics_common (micro_main.f90)
void microphysics_common(int nxy_inner_loop, int ixy_outer, int is_in, int js_in, int je_in, double dt,
                         V3<double> qfields, V3<double> cffields, V3<double> dqfields, V3<double> tend,
                         V3<process_rate> procs, V2<double> precip, V1<double> precip_l, V1<double> precip_r,
                         V1<double> precip_i, V1<double> precip_s, V1<double> precip_g, V2<double> precip_r1d,
                         V2<double> precip_s1d, V2<double> precip_so1d, V2<double> precip_g1d,
                         V1<aerosol_phys> aerophys, V1<aerosol_chem> aerochem, V1<aerosol_active> aeroact,
                         V1<aerosol_phys> dustphys, V1<aerosol_chem> dustchem, V1<aerosol_active> dustact,
                         V1<aerosol_active> aeroice, V1<aerosol_active> dustliq, V3<double> aerofields,
                         V3<double> daerofields, V3<double> aerosol_tend, V3<process_rate> aerosol_procs,
                         V1<double> rhcrit_1d) {
  using casim_parent_mod::casim_parent;
  using casim_parent_mod::parent_um;
  using generic_diagnostic_variables::casdiags;
  using mphys_parameters::cloud_params;
  using mphys_parameters::graupel_params;
  using mphys_parameters::ice_params;
  using mphys_parameters::nq;
  using mphys_parameters::nxy_inner;
  using mphys_parameters::nz;
  using mphys_parameters::rain_params;
  using mphys_parameters::snow_params;
  using mphys_switches::aerosol_option;
  using mphys_switches::i_hstart;
  using mphys_switches::l_g;
  using mphys_switches::l_gamma_online;
  using mphys_switches::l_harrington;
  using mphys_switches::l_idep;
  using mphys_switches::l_isub;
  using mphys_switches::l_kfsm;
  using mphys_switches::l_no_pgacs_in_sumprocs;
  using mphys_switches::l_onlycollect;
  using mphys_switches::l_passive;
  using mphys_switches::l_pos1;
  using mphys_switches::l_pos2;
  using mphys_switches::l_pos3;
  using mphys_switches::l_pos4;
  using mphys_switches::l_pos5;
  using mphys_switches::l_pos6;
  using mphys_switches::l_prf_cfrac;
  using mphys_switches::l_process;
  using mphys_switches::l_reisner_graupel_embryo;
  using mphys_switches::l_sed;
  using mphys_switches::l_sg;
  using mphys_switches::l_subseds_maxv;
  using mphys_switches::l_tidy_negonly;
  using mphys_switches::max_sed_length;
  using mphys_switches::max_step_length;
  using mphys_switches::ntotalq;
  using mphys_switches::pswitch;
  using passive_fields::min_dz;
  using passive_fields::tdegk;
  using preconditioning::precondition;
  using process_routines::i_atidy2;
  using process_routines::i_dgacr;
  using process_routines::i_dhomc;
  using process_routines::i_dhomr;
  using process_routines::i_diacw;
  using process_routines::i_dgacw;
  using process_routines::i_dimlt;
  using process_routines::i_dnuc;
  using process_routines::i_draci;
  using process_routines::i_dsacr;
  using process_routines::i_dsacw;
  using process_routines::i_dsmlt;
  using process_routines::i_dssub;
  using process_routines::i_dsub;
  using process_routines::i_aacw;
  using process_routines::i_aaut;
  using process_routines::i_arevp;
  using process_routines::i_cond;
  using process_routines::i_gacr;
  using process_routines::i_gacs;
  using process_routines::i_gacw;
  using process_routines::i_gaci;
  using process_routines::i_gdep;
  using process_routines::i_gmlt;
  using process_routines::i_gshd;
  using process_routines::i_gsub;
  using process_routines::i_homc;
  using process_routines::i_homr;
  using process_routines::i_idep;
  using process_routines::i_idps;
  using process_routines::i_ihal;
  using process_routines::i_iacw;
  using process_routines::i_iics;
  using process_routines::i_imlt;
  using process_routines::i_inuc;
  using process_routines::i_isub;
  using process_routines::i_pracr;
  using process_routines::i_pracw;
  using process_routines::i_praut;
  using process_routines::i_prevp;
  using process_routines::i_psedg;
  using process_routines::i_psedi;
  using process_routines::i_psedl;
  using process_routines::i_psedr;
  using process_routines::i_pseds;
  using process_routines::i_raci;
  using process_routines::i_sacr;
  using process_routines::i_sacw;
  using process_routines::i_saci;
  using process_routines::i_sagg;
  using process_routines::i_saut;
  using process_routines::i_sbrk;
  using process_routines::i_sdep;
  using process_routines::i_smlt;
  using process_routines::i_ssub;
  using process_routines::i_tidy2;

  (void)aerophys; (void)aerochem; (void)dustchem; (void)daerofields; (void)aerosol_tend;
  (void)aerophys; (void)dustphys;

  double mindz = uninit_value<double>();
  double step_length = uninit_value<double>();
  double sed_length = uninit_value<double>(), sed_length_cloud = uninit_value<double>(),
         sed_length_rain = uninit_value<double>(), sed_length_ice = uninit_value<double>(),
         sed_length_snow = uninit_value<double>(), sed_length_graupel = uninit_value<double>();

  int ix = uninit_value<int>(), jy = uninit_value<int>(), ixy_inner = uninit_value<int>(),
      ixy = uninit_value<int>(), i_column = uninit_value<int>();
  int n = uninit_value<int>(), k = uninit_value<int>(), nsed = uninit_value<int>(), iq = uninit_value<int>();

  bool l_Twarm = false;  // temperature above freezing

  constexpr int level1 = 1;

  // Local working precipitation rates
  A1<double> precip_l_w(1, nxy_inner);
  A1<double> precip_r_w(1, nxy_inner);
  A1<double> precip_i_w(1, nxy_inner);
  A1<double> precip_g_w(1, nxy_inner);
  A1<double> precip_s_w(1, nxy_inner);

  A2<double> precip1d(1, nz, 1, nxy_inner);
  A2<double> precip_l_w1d(1, nz, 1, nxy_inner);
  A2<double> precip_r_w1d(1, nz, 1, nxy_inner);
  A2<double> precip_i_w1d(1, nz, 1, nxy_inner);
  A2<double> precip_g_w1d(1, nz, 1, nxy_inner);
  A2<double> precip_s_w1d(1, nz, 1, nxy_inner);

  int nsubsteps = uninit_value<int>(), nsubseds = uninit_value<int>(), n_inner = uninit_value<int>();

  double inv_nsubsteps = uninit_value<double>(), inv_nsubseds = uninit_value<double>(),
         inv_allsubs = uninit_value<double>();
  double inv_nsubseds_cloud = uninit_value<double>(), inv_nsubseds_ice = uninit_value<double>(),
         inv_nsubseds_rain = uninit_value<double>(), inv_nsubseds_snow = uninit_value<double>(),
         inv_nsubseds_graupel = uninit_value<double>();
  double inv_allsubs_cloud = uninit_value<double>(), inv_allsubs_ice = uninit_value<double>(),
         inv_allsubs_rain = uninit_value<double>(), inv_allsubs_snow = uninit_value<double>(),
         inv_allsubs_graupel = uninit_value<double>();

  int nsubseds_cloud = uninit_value<int>(), nsubseds_ice = uninit_value<int>(), nsubseds_rain = uninit_value<int>(),
      nsubseds_snow = uninit_value<int>(), nsubseds_graupel = uninit_value<int>();

  (void)inv_nsubsteps; (void)inv_nsubseds; (void)inv_nsubseds_cloud; (void)inv_nsubseds_ice;
  (void)inv_nsubseds_rain; (void)inv_nsubseds_snow; (void)inv_nsubseds_graupel;

  const bool t_true = true;

  // Apply RP scheme
  if (casim_stph::l_rp2_casim) throw std::runtime_error("microphysics_common: l_rp2_casim not ported");

  // Derive the number of microphysical substeps.
  nsubsteps = std::max(1, int(std::ceil(dt / max_step_length)));
  step_length = dt / nsubsteps;
  inv_nsubsteps = 1.0 / double(nsubsteps);

  // Derive the maximum number of sedimentation substeps, which are performed every microphysics step.
  nsubseds = std::max(1, int(std::ceil(step_length / max_sed_length)));
  sed_length = step_length / nsubseds;
  inv_nsubseds = 1.0 / double(nsubseds);

  inv_allsubs = 1.0 / double(nsubseds * nsubsteps);

  nsubseds_cloud = nsubseds;
  sed_length_cloud = sed_length;
  inv_nsubseds_cloud = inv_nsubseds;
  inv_allsubs_cloud = inv_allsubs;
  // rain
  nsubseds_rain = nsubseds;
  sed_length_rain = sed_length;
  inv_nsubseds_rain = inv_nsubseds;
  inv_allsubs_rain = inv_allsubs;
  if (!l_warm_loc) {
    // ice
    nsubseds_ice = nsubseds;
    sed_length_ice = sed_length;
    inv_nsubseds_ice = inv_nsubseds;
    inv_allsubs_ice = inv_allsubs;
    // snow
    nsubseds_snow = nsubseds;
    sed_length_snow = sed_length;
    inv_nsubseds_snow = inv_nsubseds;
    inv_allsubs_snow = inv_allsubs;
    // graupel
    nsubseds_graupel = nsubseds;
    sed_length_graupel = sed_length;
    inv_nsubseds_graupel = inv_nsubseds;
    inv_allsubs_graupel = inv_allsubs;
  }

  // starting inner loop here --
  for (ixy_inner = 1; ixy_inner <= nxy_inner_loop; ++ixy_inner) {
    ixy = (ixy_outer - 1) * nxy_inner + ixy_inner;
    jy = (((ixy - 1) % (je_in - js_in + 1)) + (je_in - js_in + 1)) % (je_in - js_in + 1) + js_in;
    ix = (ixy - 1) / (je_in - js_in + 1) + is_in;

    V2<double> cf = slice3(cffields, ixy_inner);
    V2<double> qm = slice3(qfields_mod.view(), ixy_inner);

    if (l_subseds_maxv) {
      if (casim_parent == parent_um) {
        mindz = 20.0;
      } else {
        mindz = min_dz(ixy_inner);
      }
      // cloud
      terminal_velocity_cfl(step_length, cloud_params.maxv, nsubseds_cloud, sed_length_cloud, nsubseds, sed_length,
                            mindz);
      inv_nsubseds_cloud = 1.0 / double(nsubseds_cloud);
      inv_allsubs_cloud = 1.0 / double(nsubseds_cloud * nsubsteps);
      // rain
      terminal_velocity_cfl(step_length, rain_params.maxv, nsubseds_rain, sed_length_rain, nsubseds, sed_length,
                            mindz);
      inv_nsubseds_rain = 1.0 / double(nsubseds_rain);
      inv_allsubs_rain = 1.0 / double(nsubseds_rain * nsubsteps);
      if (!l_warm_loc) {
        // ice
        terminal_velocity_cfl(step_length, ice_params.maxv, nsubseds_ice, sed_length_ice, nsubseds, sed_length,
                              mindz);
        inv_nsubseds_ice = 1.0 / double(nsubseds_ice);
        inv_allsubs_ice = 1.0 / double(nsubseds_ice * nsubsteps);
        // snow
        terminal_velocity_cfl(step_length, snow_params.maxv, nsubseds_snow, sed_length_snow, nsubseds, sed_length,
                              mindz);
        inv_nsubseds_snow = 1.0 / double(nsubseds_snow);
        inv_allsubs_snow = 1.0 / double(nsubseds_snow * nsubsteps);
        // graupel
        terminal_velocity_cfl(step_length, graupel_params.maxv, nsubseds_graupel, sed_length_graupel, nsubseds,
                              sed_length, mindz);
        inv_nsubseds_graupel = 1.0 / double(nsubseds_graupel);
        inv_allsubs_graupel = 1.0 / double(nsubseds_graupel * nsubsteps);
      }
    }  // l_subseds_maxv

    for (iq = 1; iq <= nq; ++iq)
      for (k = 1; k <= nz; ++k) qfields_in(k, iq, ixy_inner) = qfields(k, iq, ixy_inner);  // initial values of q

    if (l_tendency_loc) {  // parent model uses tendencies
      for (iq = 1; iq <= nq; ++iq)
        for (k = 1; k <= nz; ++k)
          qfields_mod(k, iq, ixy_inner) = qfields_in(k, iq, ixy_inner) + dt * dqfields(k, iq, ixy_inner);
    } else {  // parent model uses increments
      for (iq = 1; iq <= nq; ++iq)
        for (k = 1; k <= nz; ++k)
          qfields_mod(k, iq, ixy_inner) = qfields_in(k, iq, ixy_inner) + dqfields(k, iq, ixy_inner);
    }

    if (!l_passive) {
      tidy_qin(ixy_inner, qm, nullptr);
    }

    // Determine (and possibly limit) size distribution
    query_distributions(ixy_inner, cloud_params, qm, cf);
    query_distributions(ixy_inner, rain_params, qm, cf);
    if (!l_warm_loc) {
      query_distributions(ixy_inner, ice_params, qm, cf);
      query_distributions(ixy_inner, snow_params, qm, cf);
      query_distributions(ixy_inner, graupel_params, qm, cf);
    }

    for (iq = 1; iq <= nq; ++iq)
      for (k = 1; k <= nz; ++k) qfields(k, iq, ixy_inner) = qfields_mod(k, iq, ixy_inner);

    if (aerosol_option > 0) {
      const int na = aerofields.ub(2);
      for (int ia = 1; ia <= na; ++ia)
        for (k = 1; k <= nz; ++k) {
          aerofields_in(k, ia, ixy_inner) = aerofields(k, ia, ixy_inner);  // initial values of aerosol
          aerofields_mod(k, ia, ixy_inner) = aerofields(k, ia, ixy_inner);
        }
      for (int ia = 1; ia <= na; ++ia)
        for (k = 1; k <= nz; ++k) {
          if (l_tendency_loc)  // parent model uses tendencies
            aerofields_mod(k, ia, ixy_inner) = aerofields_in(k, ia, ixy_inner) + dt * daerofields(k, ia, ixy_inner);
          else  // parent model uses increments
            aerofields_mod(k, ia, ixy_inner) = aerofields_in(k, ia, ixy_inner) + daerofields(k, ia, ixy_inner);
        }
      if (l_process) throw std::runtime_error("microphysics_common: tidy_ain (l_process) not ported");
      for (int ia = 1; ia <= na; ++ia)
        for (k = 1; k <= nz; ++k) aerofields(k, ia, ixy_inner) = aerofields_mod(k, ia, ixy_inner);
    }
  }  // ixy_inner

  // switch n and ixy_inner loop using an "if" condition
  for (n = 1; n <= nsubsteps; ++n) {
    n_inner = 0;  // (how many columns has precondition=true under n-loop)

    for (ixy_inner = 1; ixy_inner <= nxy_inner_loop; ++ixy_inner) {
      ixy = (ixy_outer - 1) * nxy_inner + ixy_inner;
      jy = (((ixy - 1) % (je_in - js_in + 1)) + (je_in - js_in + 1)) % (je_in - js_in + 1) + js_in;
      ix = (ixy - 1) / (je_in - js_in + 1) + is_in;

      preconditioner(ixy_inner, slice3(qfields, ixy_inner));

      if (casdiags.l_mphys_pts) {
        // Set microphysics points flag based on precondition
        for (k = 1; k <= nz; ++k) casdiags.mphys_pts(ix, jy, k) = precondition(k, ixy_inner);
      }

      // Early exit if we will have nothing to do (i.e. no hydrometeors and subsaturated)
      bool any_precondition = false;
      for (k = 1; k <= nz; ++k)
        if (precondition(k, ixy_inner)) any_precondition = true;
      if (any_precondition) {
        // Derive aerosol distribution parameters
        if (aerosol_option > 0) {
          V2<double> af = slice3(aerofields, ixy_inner);
          V2<double> qf = slice3(qfields, ixy_inner);
          examine_aerosol(af, qf, aerophys, aerochem, aeroact, dustphys, dustchem, dustact, aeroice,
                          dustliq, 1);
        }

        // collect the columns that have "precondition" true
        n_inner = n_inner + 1;
        columns(n_inner) = ixy_inner;
      }
    }  // ixy_inner

    // The microphysics will only do in columns with precondtion = true
    if (n_inner == 0) break;  // nothing to do for all columns

    for (i_column = 1; i_column <= n_inner; ++i_column) {
      ixy_inner = columns(i_column);

      ixy = (ixy_outer - 1) * nxy_inner + ixy_inner;
      jy = (((ixy - 1) % (je_in - js_in + 1)) + (je_in - js_in + 1)) % (je_in - js_in + 1) + js_in;
      ix = (ixy - 1) / (je_in - js_in + 1) + is_in;

      // Fortran actual arguments x(:,:,ixy_inner) / x(:,ixy_inner)
      V2<double> qf = slice3(qfields, ixy_inner);
      V2<double> cf = slice3(cffields, ixy_inner);
      V2<double> af = slice3(aerofields, ixy_inner);
      V2<double> tn = slice3(tend, ixy_inner);
      V2<double> qm = slice3(qfields_mod.view(), ixy_inner);
      V2<process_rate> pr = slice3(procs, ixy_inner);
      V2<process_rate> apr = slice3(aerosol_procs, ixy_inner);
      V1<lg> tcold = col(l_Tcold.view(), ixy_inner);
      V1<lg> sigev = col(l_sigevap.view(), ixy_inner);
      V1<double> p1d = col(precip1d.view(), ixy_inner);

      for (k = 1; k <= nz; ++k) {
        l_Twarm = tdegk(k, ixy_inner) > 273.15;
        l_Tcold(k, ixy_inner) = lg(!l_Twarm);
      }

      // =================================
      // WARM MICROPHYSICAL PROCESSES....
      // =================================

      // Do the autoconversion to rain
      if (*pswitch.l_praut) {
        raut(ixy_inner, step_length, qf, cf, af, pr, apr);
      }

      // Do the rain accreting cloud
      if (*pswitch.l_pracw) {
        racw(ixy_inner, step_length, qf, cf, af, pr, rain_params, apr);
      }

      // Do the rain self-collection
      if (*pswitch.l_pracr) {
        racr(ixy_inner, step_length, qf, pr);
      }

      // Do the evaporation of rain
      if (*pswitch.l_prevp) {
        // initialise l_sigevap to false for all levels so that previous "trues" are not included when
        // rain_precondition is false
        for (k = 1; k <= nz; ++k) l_sigevap(k, ixy_inner) = lg(0);
        revp(ixy_inner, step_length, nz, qf, cf, aerophys, aerochem, aeroact, dustliq, pr, apr, sigev);
      }

      // =================================
      // ICE MICROPHYSICAL PROCESSES....
      // =================================
      // Start of all ice processes that occur at T < 0C
      if (!l_warm_loc) {
        // Condensation/immersion/contact nucleation of cloud ice
        if (*pswitch.l_pinuc) {
          inuc(ixy_inner, step_length, nz, tcold, qf, cf, pr, dustphys, aeroact, dustliq, &apr);
        }

        // Autoconverion to snow
        if (*pswitch.l_psaut && !l_kfsm) {
          saut(ixy_inner, step_length, nz, tcold, qf, pr);
        }
        // Accretion processes
        // Ice -> Cloud -> Ice
        if (*pswitch.l_piacw) {
          iacc(ixy_inner, step_length, nz, tcold, ice_params, cloud_params, ice_params, qf, cf, pr, sigev, aeroact,
               dustliq, apr, nullptr);
        }
        // Snow -> Cloud -> Snow
        if (l_sg) {
          if (*pswitch.l_psacw && !l_kfsm) {
            iacc(ixy_inner, step_length, nz, tcold, snow_params, cloud_params, snow_params, qf, cf, pr, sigev,
                 aeroact, dustliq, apr, nullptr);
          }

          // Snow -> Ice -> Snow
          if (*pswitch.l_psaci && !l_kfsm) {
            iacc(ixy_inner, step_length, nz, tcold, snow_params, ice_params, snow_params, qf, cf, pr, sigev,
                 aeroact, dustliq, apr, nullptr);
          }

          if (*pswitch.l_praci) {
            // Rain -> Ice -> Graupel AND Rain -> Ice -> snow, decision made in iacc
            iacc(ixy_inner, step_length, nz, tcold, rain_params, ice_params, graupel_params, qf, cf, pr, sigev,
                 aeroact, dustliq, apr, &snow_params);
            // only one call needed and the decision of graupel or snow is made within iacc
            // NOTE: this will break kfsm!!
          }
          if (*pswitch.l_psacr && !l_kfsm) {
            // Snow -> Rain -> Graupel AND Snow -> Rain -> Snow, decision made in iacc
            iacc(ixy_inner, step_length, nz, tcold, snow_params, rain_params, graupel_params, qf, cf, pr, sigev,
                 aeroact, dustliq, apr, &snow_params);
          }
          if (l_g) {
            // Graupel -> Cloud -> Graupel
            if (*pswitch.l_pgacw) {
              iacc(ixy_inner, step_length, nz, tcold, graupel_params, cloud_params, graupel_params, qf, cf, pr,
                   sigev, aeroact, dustliq, apr, nullptr);
            }
            // Graupel -> Rain -> Graupel
            if (*pswitch.l_pgacr) {
              iacc(ixy_inner, step_length, nz, tcold, graupel_params, rain_params, graupel_params, qf, cf, pr,
                   sigev, aeroact, dustliq, apr, nullptr);
            }

            // Graupel -> Ice -> Graupel
            if (*pswitch.l_pgaci) {
              iacc(ixy_inner, step_length, nz, tcold, graupel_params, ice_params, graupel_params, qf, cf, pr,
                   sigev, aeroact, dustliq, apr, nullptr);
            }

            // Graupel -> Snow -> Graupel
            if (*pswitch.l_pgacs) {
              iacc(ixy_inner, step_length, nz, tcold, graupel_params, snow_params, graupel_params, qf, cf, pr,
                   sigev, aeroact, dustliq, apr, nullptr);
            }
          }
        }

        // Small snow accreting cloud should be sent to graupel (Ikawa & Saito 1991)
        if (!l_kfsm && l_reisner_graupel_embryo) {
          // Only do this process when Kalli's single moment code is not in use and l_reisner_graupel_embryo is
          // true; otherwise we ignore it.
          if (l_g && !l_onlycollect) {
            graupel_embryos(ixy_inner, step_length, nz, tcold, qf, cf, pr);
          }  // l_g
        }  // not l_kfsm and precondition

        // Wet deposition/shedding (resulting from graupel accretion processes)
        // NB This alters some of the accretion processes, so must come after their calculation and before they
        // are used/rescaled elsewhere
        if (l_g && !l_onlycollect) {
          wetgrowth(ixy_inner, nz, tcold, qf, cf, pr, sigev);
        }

        // Aggregation (self-collection)
        if (*pswitch.l_psagg && !l_kfsm) {
          ice_aggregation(ixy_inner, step_length, nz, tcold, snow_params, qf, pr);
        }

        // Break up (snow only)
        if (*pswitch.l_psbrk && !l_kfsm) {
          ice_breakup(nz, tcold, snow_params, qf, pr);
        }

        // Ice multiplication (Hallet-mossop)
        if (*pswitch.l_pihal && !l_kfsm) {
          hallet_mossop(ixy_inner, step_length, nz, cf, pr);
        }

        // Homogeneous freezing (rain and cloud)
        if (*pswitch.l_phomr) {
          ihom_rain(ixy_inner, step_length, nz, tcold, qf, sigev, aeroact, dustliq, pr, apr);
        }

        if (*pswitch.l_phomc) {
          ihom_droplets(ixy_inner, step_length, nz, tcold, qf, aeroact, dustliq, pr, apr);
        }

        // Droplet shattering
        if (*pswitch.l_pidps && !l_kfsm) {
          droplet_shattering(ixy_inner, step_length, nz, cf, qf, pr);
        }

        // Ice-ice collision (breakup)
        if (*pswitch.l_piics && !l_kfsm) {
          ice_collision(ixy_inner, step_length, nz, cf, pr);
        }

        // Deposition/sublimation of ice/snow/graupel
        if (*pswitch.l_pidep) {
          idep(ixy_inner, step_length, nz, tcold, ice_params, qf, cf, pr, dustact, aeroice, apr);
        }

        if (*pswitch.l_psdep && !l_kfsm) {
          idep(ixy_inner, step_length, nz, tcold, snow_params, qf, cf, pr, dustact, aeroice, apr);
        }

        if (*pswitch.l_pgdep) {
          idep(ixy_inner, step_length, nz, tcold, graupel_params, qf, cf, pr, dustact, aeroice, apr);
        }

        if (l_harrington && !l_onlycollect) {
          adjust_dep(nz, tcold, pr);
        }

        // Make sure we don't remove more than saturation allows
        if (l_idep) {
          ensure_saturated(ixy_inner, nz, tcold, step_length, qf, pr, pnv({i_idep, i_sdep, i_gdep}));
        }
        // Make sure we don't put back more than saturation allows
        if (l_isub) {
          ensure_saturated(ixy_inner, nz, tcold, step_length, qf, pr, pnv({i_isub, i_ssub, i_gsub}));
        }
        // END all processes at T < 0C
        //
        // start all ice processes that occur T > 0C, i.e. melting
        // Melting of ice/snow/graupel
        if (*pswitch.l_psmlt && !l_kfsm) {
          melting(ixy_inner, step_length, nz, snow_params, qf, cf, pr, sigev, aeroice, dustact, apr);
        }
        if (*pswitch.l_pgmlt) {
          melting(ixy_inner, step_length, nz, graupel_params, qf, cf, pr, sigev, aeroice, dustact, apr);
        }
        if (*pswitch.l_pimlt) {
          melting(ixy_inner, step_length, nz, ice_params, qf, cf, pr, sigev, aeroice, dustact, apr);
        }
      }  // end if .not. warm_loc

      // Make sure we don't remove more than we have to start with
      if (!l_warm_loc) {
        if (l_pos1) {
          PNLIST(dep, i_aaut, i_aacw, i_diacw, i_dsacw, i_dgacw, i_dhomc, i_dnuc);
          ensure_positive(nz, step_length, qf, pr, cloud_params,
                          pnv({i_praut, i_pracw, i_iacw, i_sacw, i_gacw, i_homc, i_inuc}), nullptr, &apr, &dep,
                          nullptr);
        }

        if (l_pos2) {
          PNLIST(nonsc, i_ihal, i_idps, i_iics, i_gshd, i_inuc, i_homc, i_iacw, i_idep);
          PNLIST(dep, i_draci, i_dsub, i_dimlt);
          ensure_positive(nz, step_length, qf, pr, ice_params,
                          pnv({i_raci, i_saci, i_gaci, i_saut, i_isub, i_imlt}), &nonsc, &apr, &dep, nullptr);
        }

        if (l_pos3) {
          PNLIST(nonsc, i_praut, i_pracw, i_raci, i_gshd, i_smlt, i_gmlt);
          PNLIST(dep, i_arevp, i_dsacr, i_dgacr, i_dhomr);
          ensure_positive(nz, step_length, qf, pr, rain_params, pnv({i_prevp, i_sacr, i_gacr, i_homr}), &nonsc,
                          &apr, &dep, nullptr);
        }

        if (l_pos4) {
          PNLIST(nonsc, i_sdep, i_sacw, i_saut, i_saci, i_raci, i_gshd, i_ihal, i_iics);
          PNLIST(dep, i_dsmlt, i_dsacr, i_dssub);
          ensure_positive(nz, step_length, qf, pr, snow_params, pnv({i_gacs, i_smlt, i_sacr, i_ssub}), &nonsc,
                          &apr, &dep, nullptr);
        }
      } else {
        if (*pswitch.l_praut && *pswitch.l_pracw) {
          if (l_pos5) {
            PNLIST(dep, i_aaut, i_aacw);
            ensure_positive(nz, step_length, qf, pr, cloud_params, pnv({i_praut, i_pracw}), nullptr, &apr, &dep,
                            nullptr);
          }
        }

        if (*pswitch.l_prevp) {
          if (l_pos6) {
            PNLIST(nonsc, i_praut, i_pracw);
            PNLIST(dep, i_arevp);
            ensure_positive(nz, step_length, qf, pr, rain_params, pnv({i_prevp}), &nonsc, &apr, &dep, nullptr);
          }
        }
      }

      // Collect terms we have so far
      {
        const bool l_thermalexchange = true;
        sum_procs(ixy_inner, step_length, nz, pr, tn, pnv({i_praut, i_pracw, i_pracr, i_prevp}),
                  &l_thermalexchange, nullptr, &qf, &l_passive);
      }

      if (!l_warm_loc) {
        const bool l_thermalexchange = true;
        const int i_thirdmoment = 2;
        if (!l_no_pgacs_in_sumprocs) {
          sum_procs(ixy_inner, step_length, nz, pr, tn,
                    pnv({i_idep, i_sdep, i_gdep, i_iacw, i_sacr, i_sacw, i_saci, i_raci, i_gacw, i_gacr, i_gaci,
                         i_gacs, i_ihal, i_iics, i_idps, i_gshd, i_sbrk, i_saut, i_sagg, i_isub, i_ssub, i_gsub}),
                    &l_thermalexchange, &i_thirdmoment, &qf, &l_passive);
        } else {
          sum_procs(ixy_inner, step_length, nz, pr, tn,
                    pnv({i_idep, i_sdep, i_gdep, i_iacw, i_sacr, i_sacw, i_saci, i_raci, i_gacw, i_gacr, i_gaci,
                         i_ihal, i_iics, i_idps, i_gshd, i_sbrk, i_saut, i_sagg, i_isub, i_ssub, i_gsub}),
                    &l_thermalexchange, &i_thirdmoment, &qf, &l_passive);
        }

        sum_procs(ixy_inner, step_length, nz, pr, tn, pnv({i_inuc, i_imlt, i_smlt, i_gmlt, i_homr, i_homc}),
                  &l_thermalexchange, nullptr, &qf, &l_passive);
      }

      update_q(qm, qf, tn, nullptr, &t_true);

      if (l_process) throw std::runtime_error("microphysics_common: l_process not ported");

      // Do the condensation/evaporation of cloud and activation of new drops

      if (casim_parent == parent_um && l_prf_cfrac) {
        // In um and using Paul's cloud fraction so just do update of fields
        query_distributions(ixy_inner, cloud_params, qf, cf);
        query_distributions(ixy_inner, rain_params, qf, cf);
        if (!l_warm_loc) {
          query_distributions(ixy_inner, ice_params, qf, cf);
          query_distributions(ixy_inner, snow_params, qf, cf);
          query_distributions(ixy_inner, graupel_params, qf, cf);
        }

      } else {  // Not in UM or not using Paul's cloud fraction in UM
        if (*pswitch.l_pcond) {
          condevp(ixy_inner, step_length, nz, qf, pr, aerophys, aerochem, aeroact, dustphys, dustchem, dustliq,
                  &apr, rhcrit_1d);
          // Collect terms we have so far
          {
            const bool l_thermalexchange = true;
            sum_procs(ixy_inner, step_length, nz, pr, tn, pnv({i_cond}), &l_thermalexchange, nullptr, &qf,
                      &l_passive);
          }

          update_q(qm, qf, tn, nullptr, &t_true);
        }  // pswitch%l_pcond

        // Re-Determine (and possibly limit) size distribution
        query_distributions(ixy_inner, cloud_params, qf, cf);
        query_distributions(ixy_inner, rain_params, qf, cf);
        if (!l_warm_loc) {
          query_distributions(ixy_inner, ice_params, qf, cf);
          query_distributions(ixy_inner, snow_params, qf, cf);
          query_distributions(ixy_inner, graupel_params, qf, cf);
        }

        if (l_process) throw std::runtime_error("microphysics_common: l_process not ported");

      }  // (casim_parent == parent_um .and. l_prf_cfrac)

      // Do the sedimentation

      precip_l_w(ixy_inner) = 0.0;
      precip_r_w(ixy_inner) = 0.0;
      precip_i_w(ixy_inner) = 0.0;
      precip_g_w(ixy_inner) = 0.0;
      precip_s_w(ixy_inner) = 0.0;

      for (k = 1; k <= nz; ++k) {
        precip_l_w1d(k, ixy_inner) = 0.0;
        precip_r_w1d(k, ixy_inner) = 0.0;
        precip_i_w1d(k, ixy_inner) = 0.0;
        precip_g_w1d(k, ixy_inner) = 0.0;
        precip_s_w1d(k, ixy_inner) = 0.0;
      }

      if (casdiags.l_process_rates) {
        gather_process_diagnostics(ixy_inner, ix, jy, k_start, k_end, 0);
      }

      // sedr or sedr_1M_2M for one species (l_gamma_online: the original CASIM sedimentation, which
      // calculates the gamma function every timestep)
      auto sed_call = [&](double sl, V1<aerosol_active> ac, V1<aerosol_active> du, const hydro_params& prm) {
        if (l_gamma_online) {
          sedr(ixy_inner, qf, ac, du, prm, pr, apr, p1d, &l_process);
        } else {
          sedr_1m_2m(ixy_inner, sl, qf, ac, du, prm, pr, apr, p1d, &l_process);
        }
      };
      // precip_X_w(ixy_inner) = precip_X_w(ixy_inner) + precip1d(level1,ixy_inner) and the 1d version
      auto accumulate = [&](A1<double>& pw, A2<double>& pw1d) {
        pw(ixy_inner) = pw(ixy_inner) + precip1d(level1, ixy_inner);
        for (int kk = 1; kk <= nz; ++kk) pw1d(kk, ixy_inner) = pw1d(kk, ixy_inner) + precip1d(kk, ixy_inner);
      };
      // re-determine (and possibly limit) size distribution of the five (or two) species
      auto requery_all = [&]() {
        query_distributions(ixy_inner, cloud_params, qf, cf);
        query_distributions(ixy_inner, rain_params, qf, cf);
        if (!l_warm_loc) {
          query_distributions(ixy_inner, ice_params, qf, cf);
          query_distributions(ixy_inner, snow_params, qf, cf);
          query_distributions(ixy_inner, graupel_params, qf, cf);
        }
      };

      if (l_sed) {
        if (!l_subseds_maxv) {  // need to add check for 3M code

          // Standard (original) method: the number of substeps for all hydrometeors is derived using
          // max_sed_length and this substep is applied to all hydrometeors
          for (nsed = 1; nsed <= nsubseds; ++nsed) {
            if (nsed > 1) {
              // Reset process rates if they are to be re-used
              zero_procs(procs, ixy_inner);
              if (l_process) throw std::runtime_error("microphysics_common: l_process not ported");
              // Re-Determine (and possibly limit) size distribution
              requery_all();
              // Re-Derive aerosol distribution parameters
              if (l_process) throw std::runtime_error("microphysics_common: l_process not ported");
            }  // nsed > 1

            if (*pswitch.l_psedl) {
              sed_call(sed_length, aeroact, dustliq, cloud_params);

              accumulate(precip_l_w, precip_l_w1d);

              sum_procs(ixy_inner, sed_length, nz, pr, tn, pnv({i_psedl}), nullptr, nullptr, &qf, nullptr);
            }

            if (*pswitch.l_psedr) {
              sed_call(sed_length, aeroact, dustliq, rain_params);

              accumulate(precip_r_w, precip_r_w1d);

              sum_procs(ixy_inner, sed_length, nz, pr, tn, pnv({i_psedr}), nullptr, nullptr, &qf, nullptr);
            }

            if (!l_warm_loc) {
              if (*pswitch.l_psedi) {
                sed_call(sed_length, aeroice, dustact, ice_params);
                accumulate(precip_i_w, precip_i_w1d);

                sum_procs(ixy_inner, sed_length, nz, pr, tn, pnv({i_psedi}), nullptr, nullptr, &qf, nullptr);
              }

              if (*pswitch.l_pseds && !l_kfsm) {
                sed_call(sed_length, aeroice, dustact, snow_params);
                accumulate(precip_s_w, precip_s_w1d);

                sum_procs(ixy_inner, sed_length, nz, pr, tn, pnv({i_pseds}), nullptr, nullptr, &qf, nullptr);
              }

              if (*pswitch.l_psedg) {
                sed_call(sed_length, aeroice, dustact, graupel_params);
                accumulate(precip_g_w, precip_g_w1d);

                sum_procs(ixy_inner, sed_length, nz, pr, tn, pnv({i_psedg}), nullptr, nullptr, &qf, nullptr);
              }
            }  // .not. l_warm_loc

            update_q(qm, qf, tn, nullptr, &t_true);

            if (l_process) throw std::runtime_error("microphysics_common: l_process not ported");

            if (casdiags.l_process_rates) {
              gather_process_diagnostics(ixy_inner, ix, jy, k_start, k_end, 1);
            }

          }  // nsed

        } else {  // l_subseds_maxv = true
          // Sedimentation using a CFL based on the prescribed max terminal velocity (mphys_params) for each
          // hydrometeor. This creates a number of substeps for each hydrometeor and hence a loop for each
          // hydrometeor
          if (*pswitch.l_psedl) {
            for (nsed = 1; nsed <= nsubseds_cloud; ++nsed) {
              if (nsed > 1) {
                // Re-Determine (and possibly limit) size distribution
                query_distributions(ixy_inner, cloud_params, qf, cf);
                // Re-Derive aerosol distribution parameters
                if (l_process) throw std::runtime_error("microphysics_common: l_process not ported");
              }

              sed_call(sed_length_cloud, aeroact, dustliq, cloud_params);

              accumulate(precip_l_w, precip_l_w1d);

              if (casdiags.l_process_rates) {
                gather_process_diagnostics(ixy_inner, ix, jy, k_start, k_end, 1);
              }

              sum_procs(ixy_inner, sed_length_cloud, nz, pr, tn, pnv({i_psedl}), nullptr, nullptr, &qf, nullptr);

              update_q(qm, qf, tn, nullptr, &t_true);

              if (l_process) throw std::runtime_error("microphysics_common: l_process not ported");
              // Reset process rates if they are to be re-used
              {
                zero_procs(procs, ixy_inner, i_psedl);
              }
            }  // nsed
          }  // pswitch%l_psedl

          if (*pswitch.l_psedr) {
            for (nsed = 1; nsed <= nsubseds_rain; ++nsed) {
              if (nsed > 1) {
                // Re-Determine (and possibly limit) size distribution
                query_distributions(ixy_inner, rain_params, qf, cf);
                // Re-Derive aerosol distribution parameters
                if (l_process) throw std::runtime_error("microphysics_common: l_process not ported");
              }
              sed_call(sed_length_rain, aeroact, dustliq, rain_params);

              accumulate(precip_r_w, precip_r_w1d);

              if (casdiags.l_process_rates) {
                gather_process_diagnostics(ixy_inner, ix, jy, k_start, k_end, 1);
              }

              sum_procs(ixy_inner, sed_length_rain, nz, pr, tn, pnv({i_psedr}), nullptr, nullptr, &qf, nullptr);
              update_q(qm, qf, tn, nullptr, &t_true);
              if (l_process) throw std::runtime_error("microphysics_common: l_process not ported");
              // Reset process rates if they are to be re-used
              {
                zero_procs(procs, ixy_inner, i_psedr);
              }
            }  // nsed
          }  // pswitch%l_psedr

          if (!l_warm_loc) {
            if (*pswitch.l_psedi) {
              for (nsed = 1; nsed <= nsubseds_ice; ++nsed) {
                if (nsed > 1) {
                  // Re-Determine (and possibly limit) size distribution
                  query_distributions(ixy_inner, ice_params, qf, cf);
                  // Re-Derive aerosol distribution parameters
                  if (l_process) throw std::runtime_error("microphysics_common: l_process not ported");
                }
                sed_call(sed_length_ice, aeroice, dustact, ice_params);

                accumulate(precip_i_w, precip_i_w1d);

                if (casdiags.l_process_rates) {
                  gather_process_diagnostics(ixy_inner, ix, jy, k_start, k_end, 1);
                }

                sum_procs(ixy_inner, sed_length_ice, nz, pr, tn, pnv({i_psedi}), nullptr, nullptr, &qf, nullptr);
                update_q(qm, qf, tn, nullptr, &t_true);
                if (l_process) throw std::runtime_error("microphysics_common: l_process not ported");
                // Reset process rates if they are to be re-used
                {
                  zero_procs(procs, ixy_inner, i_psedi);
                }
              }  // nsed
            }  // pswitch%l_psedi

            if (*pswitch.l_pseds) {
              for (nsed = 1; nsed <= nsubseds_snow; ++nsed) {
                if (nsed > 1) {
                  // Re-Determine (and possibly limit) size distribution
                  query_distributions(ixy_inner, snow_params, qf, cf);
                  // Re-Derive aerosol distribution parameters
                  if (l_process) throw std::runtime_error("microphysics_common: l_process not ported");
                }

                sed_call(sed_length_snow, aeroice, dustact, snow_params);

                accumulate(precip_s_w, precip_s_w1d);

                if (casdiags.l_process_rates) {
                  gather_process_diagnostics(ixy_inner, ix, jy, k_start, k_end, 1);
                }

                sum_procs(ixy_inner, sed_length_snow, nz, pr, tn, pnv({i_pseds}), nullptr, nullptr, &qf, nullptr);
                update_q(qm, qf, tn, nullptr, &t_true);
                if (l_process) throw std::runtime_error("microphysics_common: l_process not ported");
                // Reset process rates if they are to be re-used
                {
                  zero_procs(procs, ixy_inner, i_pseds);
                }
              }  // nsed
            }  // pswitch%l_pseds

            if (*pswitch.l_psedg) {
              for (nsed = 1; nsed <= nsubseds_graupel; ++nsed) {
                if (nsed > 1) {
                  // Re-Determine (and possibly limit) size distribution
                  query_distributions(ixy_inner, graupel_params, qf, cf);
                  // Re-Derive aerosol distribution parameters
                  if (l_process) throw std::runtime_error("microphysics_common: l_process not ported");
                }
                sed_call(sed_length_graupel, aeroice, dustact, graupel_params);

                accumulate(precip_g_w, precip_g_w1d);

                if (casdiags.l_process_rates) {
                  gather_process_diagnostics(ixy_inner, ix, jy, k_start, k_end, 1);
                }

                sum_procs(ixy_inner, sed_length_graupel, nz, pr, tn, pnv({i_psedg}), nullptr, nullptr, &qf, nullptr);
                update_q(qm, qf, tn, nullptr, &t_true);
                if (l_process) throw std::runtime_error("microphysics_common: l_process not ported");
                // Reset process rates if they are to be re-used
                {
                  zero_procs(procs, ixy_inner, i_psedg);
                }
              }  // nsed
            }  // pswitch%l_psedg
          }  // l_warm_loc
        }  // .not. l_subseds_maxv
      }  // l_sed

      precip_l(ixy_inner) = precip_l(ixy_inner) + precip_l_w(ixy_inner);
      // For diagnostic purposes, set precip_r, precip_s and precip to pass out
      // For the UM, rainfall rate is assumed as sum of all liquid components
      // (so includes sedimentation of rain and liquid cloud)
      precip_r(ixy_inner) = precip_r(ixy_inner) + precip_r_w(ixy_inner);

      // For the UM, snowfall rate is assumed to be a sum of all solid components
      // (so includes ice, snow and graupel)
      precip_s(ixy_inner) = precip_s(ixy_inner) + precip_s_w(ixy_inner);
      precip_i(ixy_inner) = precip_i(ixy_inner) + precip_i_w(ixy_inner);
      // For the UM, graupel rate is just itself
      precip_g(ixy_inner) = precip_g(ixy_inner) + precip_g_w(ixy_inner);

      for (k = 1; k <= nz; ++k) {
        precip_r1d(k, ixy_inner) = precip_r1d(k, ixy_inner) + precip_l_w1d(k, ixy_inner) + precip_r_w1d(k, ixy_inner);
        precip_g1d(k, ixy_inner) = precip_g1d(k, ixy_inner) + precip_g_w1d(k, ixy_inner);
        precip_s1d(k, ixy_inner) = precip_s1d(k, ixy_inner) + precip_s_w1d(k, ixy_inner) +
                                   precip_i_w1d(k, ixy_inner) + precip_g_w1d(k, ixy_inner);
        precip_so1d(k, ixy_inner) = precip_so1d(k, ixy_inner) + precip_s_w1d(k, ixy_inner) + precip_i_w1d(k, ixy_inner);
      }

      if (nsubsteps > 1) {
        // Reset process rates if they are to be re-used
        zero_procs(procs, ixy_inner);
        if (l_process) throw std::runtime_error("microphysics_common: l_process not ported");
        // Re-Determine (and possibly limit) size distribution
        requery_all();
      }
    }  // i_column
  }  // nsubsteps

  for (ixy_inner = 1; ixy_inner <= nxy_inner_loop; ++ixy_inner) {
    ixy = (ixy_outer - 1) * nxy_inner + ixy_inner;
    jy = (((ixy - 1) % (je_in - js_in + 1)) + (je_in - js_in + 1)) % (je_in - js_in + 1) + js_in;
    ix = (ixy - 1) / (je_in - js_in + 1) + is_in;

    V2<double> qf = slice3(qfields, ixy_inner);
    V2<double> tn = slice3(tend, ixy_inner);
    V2<double> qm = slice3(qfields_mod.view(), ixy_inner);
    V2<process_rate> pr = slice3(procs, ixy_inner);
    V2<process_rate> apr = slice3(aerosol_procs, ixy_inner);
    V2<double> af = slice3(aerofields, ixy_inner);

    // We want the mean precipitation over the parent timestep - so divide by the total number of substeps -
    // multiply by inv_allsubs is quicker
    precip_l(ixy_inner) = precip_l(ixy_inner) * inv_allsubs_cloud;
    precip_r(ixy_inner) = precip_r(ixy_inner) * inv_allsubs_rain;
    precip_i(ixy_inner) = precip_i(ixy_inner) * inv_allsubs_ice;
    precip_s(ixy_inner) = precip_s(ixy_inner) * inv_allsubs_snow;
    precip_g(ixy_inner) = precip_g(ixy_inner) * inv_allsubs_graupel;

    // UM precip rates are
    precip_r(ixy_inner) = precip_l(ixy_inner) + precip_r(ixy_inner);
    precip_s(ixy_inner) = precip_i(ixy_inner) + precip_s(ixy_inner) + precip_g(ixy_inner);

    for (k = 1; k <= nz; ++k) {
      precip_r1d(k, ixy_inner) = precip_r1d(k, ixy_inner) * inv_allsubs;
      precip_s1d(k, ixy_inner) = precip_s1d(k, ixy_inner) * inv_allsubs;
      precip_so1d(k, ixy_inner) = precip_so1d(k, ixy_inner) * inv_allsubs;
      precip_g1d(k, ixy_inner) = precip_g1d(k, ixy_inner) * inv_allsubs;
    }  // k

    // Precip is a sum of everything, so just add rain and snow together which has all components added.
    // Do not add precip_g, otherwise graupel contributions will be double-counted
    precip(ix, jy) = precip_r(ixy_inner) + precip_s(ixy_inner);

    // Tidy up any small/negative numbers we may have generated.
    if (*pswitch.l_tidy2) {
      qtidy(ixy_inner, step_length, nz, qf, pr, af, aeroact, dustact, aeroice, dustliq, apr, i_tidy2, i_atidy2,
            &l_tidy_negonly);

      sum_procs(ixy_inner, step_length, nz, pr, tn, pnv({i_tidy2}), nullptr, nullptr, &qf, &l_passive);

      update_q(qm, qf, tn, nullptr, nullptr);

      if (l_process) throw std::runtime_error("microphysics_common: l_process not ported");
    }

    // Add on initial adjustments that may have been made

    if (l_tendency_loc) {  // Convert back from cumulative value to tendency
      for (iq = 1; iq <= nq; ++iq)
        for (k = 1; k <= nz; ++k)
          tend(k, iq, ixy_inner) = tend(k, iq, ixy_inner) + qfields_mod(k, iq, ixy_inner) -
                                   qfields_in(k, iq, ixy_inner) - dqfields(k, iq, ixy_inner) * dt;
      for (iq = 1; iq <= nq; ++iq)
        for (k = 1; k <= nz; ++k) tend(k, iq, ixy_inner) = tend(k, iq, ixy_inner) / dt;
    } else {
      for (iq = 1; iq <= nq; ++iq)
        for (k = 1; k <= nz; ++k)
          tend(k, iq, ixy_inner) = tend(k, iq, ixy_inner) + qfields_mod(k, iq, ixy_inner) -
                                   qfields_in(k, iq, ixy_inner) - dqfields(k, iq, ixy_inner);
      // prevent negative values
      for (iq = i_hstart; iq <= ntotalq; ++iq) {
        for (k = 1; k <= nz; ++k) {
          tend(k, iq, ixy_inner) =
              fmax2(tend(k, iq, ixy_inner), -(qfields_in(k, iq, ixy_inner) - dqfields(k, iq, ixy_inner)));
        }
      }
    }

    if (aerosol_option > 0) {
      // processing
      if (l_process) throw std::runtime_error("microphysics_common: l_process not ported");
    }
  }  // ixy_inner
}

#undef PNLIST

}  // namespace lfric::physics::casim
