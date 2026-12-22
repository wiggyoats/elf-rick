// Port of CASIM micro_main.f90: initialise_micromain, finalise_micromain, shipway_microphysics, update_q,
// gather_process_diagnostics. microphysics_common is in micro_main_b.cpp.
#include "casim/micro_main.hpp"

#include "casim/aerosol_routines.hpp"
#include "casim/casim_parent.hpp"
#include "casim/casim_reflec_mod.hpp"
#include "casim/casim_runtime.hpp"
#include "casim/casim_stph.hpp"
#include "casim/condensation.hpp"
#include "casim/distributions.hpp"
#include "casim/generic_diagnostic_variables.hpp"
#include "casim/hail_diag_fast_mod.hpp"
#include "casim/mphys_constants.hpp"
#include "casim/mphys_parameters.hpp"
#include "casim/mphys_switches.hpp"
#include "casim/mphys_tidy.hpp"
#include "casim/passive_fields.hpp"
#include "casim/preconditioning.hpp"
#include "casim/process_routines.hpp"
#include "casim/sum_procs.hpp"
#include "casim/type_process.hpp"

namespace lfric::physics::casim {

using namespace micro_main;

// initialise_micromain (micro_main.f90)
void initialise_micromain(int il, int iu, int jl, int ju, int kl, int ku, int is_in, int ie_in, int js_in,
                          int je_in, int ks_in, int ke_in, bool l_tendency) {
  using mphys_parameters::nspecies;
  using mphys_parameters::nxy_inner;
  using mphys_parameters::ZERO_REAL_WP;
  using mphys_switches::aero_index;
  using mphys_switches::aerosol_option;
  using mphys_switches::hydro_complexity;
  using mphys_switches::iopt_act;
  using mphys_switches::iopt_shipway_act;
  using mphys_switches::l_process;
  using mphys_switches::l_warm;
  using mphys_switches::ntotala;
  using mphys_switches::ntotalq;

  int nprocs = uninit_value<int>();  // number of process rates stored
  int naero = uninit_value<int>();   // number of aerosol fields

  l_warm_loc = l_warm;  // original setting

  i_start = is_in;
  i_end = ie_in;
  j_start = js_in;
  j_end = je_in;
  k_start = ks_in;
  k_end = ke_in;

  // allocate(rhcrit_1d(kl:ku)); rhcrit_1d(:) = 1.0 (parent model can overwrite this if needed)
  passive_fields::rhcrit_1d = A1<double>(kl, ku, 1.0);

  l_tendency_loc = l_tendency;

  // nq=sum(hydro_complexity%nmoments)+2 ! also includes vapour and theta
  {
    int s = 0;
    for (int i = 1; i <= hydro_complexity.nspecies; ++i) s = s + hydro_complexity.nmoments(i);
    mphys_parameters::nq = s + 2;
  }
  mphys_parameters::nz = k_end - k_start + 1;
  const int nz = mphys_parameters::nz;
  const int nq = mphys_parameters::nq;
  nprocs = hydro_complexity.nprocesses;

  preconditioning::precondition = A2<lg>(1, nz, 1, nxy_inner, lg(1));  // assume all points need to be considered
  l_Tcold = A2<lg>(1, nz, 1, nxy_inner, lg(0));    // set at the beginning of microphysics_common
  l_sigevap = A2<lg>(1, nz, 1, nxy_inner, lg(0));
  qfields = A3<double>(1, nz, 1, nq, 1, nxy_inner, ZERO_REAL_WP);
  dqfields = A3<double>(1, nz, 1, nq, 1, nxy_inner, ZERO_REAL_WP);
  procs = A3<process_rate>(1, ntotalq, 1, nprocs, 1, nxy_inner);
  tend = A3<double>(1, nz, 1, nq, 1, nxy_inner);
  sum_process::tend_temp = A2<double>(1, nz, 1, nq);
  cffields = A3<double>(1, nz, 1, 5, 1, nxy_inner, ZERO_REAL_WP);  // 5 'cloud' fractions

  // Allocate aerosol storage
  if (aerosol_option > 0) {
    naero = ntotala;
    const int naeroprocs = mphys_switches::aero_complexity.nprocesses;
    aerofields = A3<double>(1, nz, 1, naero, 1, nxy_inner, ZERO_REAL_WP);
    daerofields = A3<double>(1, nz, 1, naero, 1, nxy_inner, ZERO_REAL_WP);
    aerosol_procs = A3<process_rate>(1, ntotala, 1, naeroprocs, 1, nxy_inner);
    aerosol_tend = A3<double>(1, nz, 1, naero, 1, nxy_inner);
    sum_process::aerosol_tend_temp = A2<double>(1, nz, 1, naero);
  } else {
    // Dummy arrays required
    aerofields = A3<double>(1, 1, 1, 1, 1, nxy_inner);
    daerofields = A3<double>(1, 1, 1, 1, 1, nxy_inner);
    aerosol_procs = A3<process_rate>(1, 1, 1, 1, 1, nxy_inner);
    aerosol_tend = A3<double>(1, 1, 1, 1, 1, nxy_inner);
    sum_process::aerosol_tend_temp = A2<double>(1, 1, 1, 1);
  }

  aerophys = A1<aerosol_phys>(1, nz);
  aerochem = A1<aerosol_chem>(1, nz);
  aeroact = A1<aerosol_active>(1, nz);

  allocate_aerosol(aerophys, aerochem, aero_index.nccn);
  dustphys = A1<aerosol_phys>(1, nz);
  dustchem = A1<aerosol_chem>(1, nz);
  dustact = A1<aerosol_active>(1, nz);
  allocate_aerosol(dustphys, dustchem, aero_index.nin);

  aeroice = A1<aerosol_active>(1, nz);
  dustliq = A1<aerosol_active>(1, nz);

  // Preserve initial values for non-Shipway activation
  double beta_init = uninit_value<double>();
  if (iopt_act == iopt_shipway_act) {
    beta_init = 0.5;
  } else {
    beta_init = 1.0;
  }

  // Temporary initialization of chem and sigma
  for (int k = 1; k <= int(aerophys.v.size()); ++k) {
    aerophys(k).sigma.fill(mphys_constants::fixed_aerosol_sigma);
    aerophys(k).rpart.fill(0.0);
    aerochem(k).vanthoff.fill(3.0);
    aerochem(k).massmole.fill(132.0e-3);
    aerochem(k).density.fill(mphys_constants::fixed_aerosol_density);
    aerochem(k).epsv.fill(1.0);
    aerochem(k).beta.fill(beta_init);
  }
  for (int k = 1; k <= int(dustphys.v.size()); ++k) {
    dustphys(k).sigma.fill(mphys_constants::fixed_aerosol_sigma);
    dustphys(k).rpart.fill(0.0);
    dustchem(k).vanthoff.fill(3.0);
    dustchem(k).massmole.fill(132.0e-3);
    dustchem(k).density.fill(mphys_constants::fixed_aerosol_density);
    dustchem(k).epsv.fill(1.0);
    dustchem(k).beta.fill(beta_init);
  }

  // allocate space for the process rates
  allocate_procs(nxy_inner, procs.view(), nz, nprocs, ntotalq);
  if (l_process) {
    (void)ntotala;
    throw std::runtime_error("initialise_micromain: l_process not ported");
  }

  // allocate diagnostics
  precip = A2<double>(il, iu, jl, ju);

  initialise_passive_fields(k_start, k_end);

  qfields_in = A3<double>(1, nz, 1, nq, 1, nxy_inner);
  qfields_mod = A3<double>(1, nz, 1, nq, 1, nxy_inner);
  if (aerosol_option > 0) {
    aerofields_in = A3<double>(1, nz, 1, naero, 1, nxy_inner);
    aerofields_mod = A3<double>(1, nz, 1, naero, 1, nxy_inner);
  }
  initialise_distributions(nz, nspecies);
  initialise_mphystidy();
  condevp_initialise();
  // Here the Fortran initialises some things for the Shipway(2015) aerosol activation.
  if (iopt_act == iopt_shipway_act) throw std::runtime_error("initialise_micromain: shipway activation not ported");

  setup_reflec_constants();

  // Array needed for inner loop
  columns = A1<int>(1, nxy_inner);
}

// finalise_micromain (micro_main.f90)
void finalise_micromain() {
  using mphys_parameters::nxy_inner;
  using mphys_switches::l_process;

  // deallocate diagnostics
  precip = A2<double>();

  // deallocate process rates
  deallocate_procs(nxy_inner, procs.view());

  procs = A3<process_rate>();
  qfields = A3<double>();
  tend = A3<double>();
  sum_process::tend_temp = A2<double>();
  preconditioning::precondition = A2<lg>();
  cffields = A3<double>();

  // aerosol fields
  if (l_process) throw std::runtime_error("finalise_micromain: l_process not ported");

  dustliq = A1<aerosol_active>();
  aeroice = A1<aerosol_active>();

  deallocate_aerosol(aerophys, aerochem);
  aerophys = A1<aerosol_phys>();
  aerochem = A1<aerosol_chem>();
  aeroact = A1<aerosol_active>();
  deallocate_aerosol(dustphys, dustchem);
  dustphys = A1<aerosol_phys>();
  dustchem = A1<aerosol_chem>();
  dustact = A1<aerosol_active>();
  aerosol_procs = A3<process_rate>();
  aerosol_tend = A3<double>();
  sum_process::aerosol_tend_temp = A2<double>();
  aerofields = A3<double>();
  daerofields = A3<double>();
  passive_fields::rhcrit_1d = A1<double>();
  qfields_in = A3<double>();
  qfields_mod = A3<double>();
  aerofields_in = A3<double>();  // if (allocated(...)) deallocate
  aerofields_mod = A3<double>();
  distributions::dist_lambda = decltype(distributions::dist_lambda){};
  distributions::dist_mu = decltype(distributions::dist_mu){};
  distributions::dist_n0 = decltype(distributions::dist_n0){};
  distributions::dist_lams = decltype(distributions::dist_lams){};
  mphys_parameters::a_s = A1<double>();
  mphys_parameters::b_s = A1<double>();
  finalise_mphystidy();
  condevp_finalise();

  // Array needed for inner loop
  columns = A1<int>();
}

// shipway_microphysics (micro_main.f90)
void shipway_microphysics(int il, int iu, int jl, int ju, int kl, int ku, double dt,
                          V3<double> qv, V3<double> q1, V3<double> q2, V3<double> q3, V3<double> q4,
                          V3<double> q5, V3<double> q6, V3<double> q7, V3<double> q8, V3<double> q9,
                          V3<double> q10, V3<double> q11, V3<double> q12, V3<double> q13,
                          V3<double> theta, V3<double> a1, V3<double> a2, V3<double> a3, V3<double> a4,
                          V3<double> a5, V3<double> a6, V3<double> a7, V3<double> a8, V3<double> a9,
                          V3<double> a10, V3<double> a11, V3<double> a12, V3<double> a13, V3<double> a14,
                          V3<double> a15, V3<double> a16, V3<double> a17, V3<double> a18, V3<double> a19,
                          V3<double> a20, V3<double> exner, V3<double> pressure, V3<double> rho, V3<double> w,
                          V3<double> tke, V3<double> dz, V3<double> cfliq, V3<double> cfice, V3<double> cfsnow,
                          V3<double> cfrain, V3<double> cfgr, V3<double> dqv, V3<double> dq1, V3<double> dq2,
                          V3<double> dq3, V3<double> dq4, V3<double> dq5, V3<double> dq6, V3<double> dq7,
                          V3<double> dq8, V3<double> dq9, V3<double> dq10, V3<double> dq11, V3<double> dq12,
                          V3<double> dq13, V3<double> dth, V3<double> da1, V3<double> da2, V3<double> da3,
                          V3<double> da4, V3<double> da5, V3<double> da6, V3<double> da7, V3<double> da8,
                          V3<double> da9, V3<double> da10, V3<double> da11, V3<double> da12, V3<double> da13,
                          V3<double> da14, V3<double> da15, V3<double> da16, V3<double> da17, int is_in,
                          int ie_in, int js_in, int je_in) {
  using casim_parent_mod::casim_parent;
  using casim_parent_mod::parent_monc;
  using generic_diagnostic_variables::casdiags;
  using mphys_constants::cp;
  using mphys_constants::Lv;
  using mphys_parameters::cloud_params;
  using mphys_parameters::graupel_params;
  using mphys_parameters::ice_params;
  using mphys_parameters::nxy_inner;
  using mphys_parameters::nz;
  using mphys_parameters::rain_params;
  using mphys_parameters::snow_params;
  using mphys_switches::aerosol_option;
  using mphys_switches::i_cfg;
  using mphys_switches::i_cfi;
  using mphys_switches::i_cfl;
  using mphys_switches::i_cfr;
  using mphys_switches::i_cfs;
  using mphys_switches::i_m3g;
  using mphys_switches::i_m3r;
  using mphys_switches::i_m3s;
  using mphys_switches::i_ng;
  using mphys_switches::i_ni;
  using mphys_switches::i_nl;
  using mphys_switches::i_nr;
  using mphys_switches::i_ns;
  using mphys_switches::i_qg;
  using mphys_switches::i_qi;
  using mphys_switches::i_ql;
  using mphys_switches::i_qr;
  using mphys_switches::i_qs;
  using mphys_switches::i_qv;
  using mphys_switches::i_th;
  using mphys_switches::l_process;
  using mphys_switches::l_warm;
  using mphys_switches::nq_g;
  using mphys_switches::nq_i;
  using mphys_switches::nq_l;
  using mphys_switches::nq_r;
  using mphys_switches::nq_s;
  using passive_fields::rexner;
  using process_routines::i_cond;

  (void)il; (void)iu; (void)jl; (void)ju; (void)kl; (void)ku;
  (void)a1; (void)a2; (void)a3; (void)a4; (void)a5; (void)a6; (void)a7; (void)a8; (void)a9; (void)a10;
  (void)a11; (void)a12; (void)a13; (void)a14; (void)a15; (void)a16; (void)a17; (void)a18; (void)a19; (void)a20;
  (void)da1; (void)da2; (void)da3; (void)da4; (void)da5; (void)da6; (void)da7; (void)da8; (void)da9;
  (void)da10; (void)da11; (void)da12; (void)da13; (void)da14; (void)da15; (void)da16; (void)da17;

  int k = uninit_value<int>(), i = uninit_value<int>(), j = uninit_value<int>(), ixy = uninit_value<int>();
  int nxy_all = uninit_value<int>(), ixy_outer = uninit_value<int>(), ixy_inner = uninit_value<int>();
  int nxy_inner_loop = uninit_value<int>();

  A1<double> precip_l(1, nxy_inner);
  A1<double> precip_r(1, nxy_inner);
  A1<double> precip_i(1, nxy_inner);
  A1<double> precip_s(1, nxy_inner);
  A1<double> precip_g(1, nxy_inner);

  // (precip_l1d / precip_i1d of the Fortran are only ever zeroed, never read)
  A2<double> precip_r1d(1, nz, 1, nxy_inner);
  A2<double> precip_s1d(1, nz, 1, nxy_inner);
  A2<double> precip_so1d(1, nz, 1, nxy_inner);
  A2<double> precip_g1d(1, nz, 1, nxy_inner);

  double waterpath = uninit_value<double>();

  int kc = uninit_value<int>();  // Casim Z-level

  if (casim_parent == parent_monc) casim_runtime::casim_time = casim_runtime::casim_time + dt;

  // Views of the dummy arrays as Fortran assumed-shape dummies (lower bounds 1)
  auto as1 = [](V3<double> a) {
    a.lo1 = 1;
    a.lo2 = 1;
    a.lo3 = 1;
    return a;
  };

  nxy_all = (je_in - js_in + 1) * (ie_in - is_in + 1);
  for (ixy_outer = 1; ixy_outer <= int(std::ceil(double(nxy_all) / nxy_inner)); ++ixy_outer) {
    nxy_inner_loop = std::min(nxy_inner, nxy_all - (ixy_outer - 1) * nxy_inner);
    for (ixy_inner = 1; ixy_inner <= nxy_inner_loop; ++ixy_inner) {
      ixy = (ixy_outer - 1) * nxy_inner + ixy_inner;
      j = (((ixy - 1) % (je_in - js_in + 1)) + (je_in - js_in + 1)) % (je_in - js_in + 1) + js_in;
      i = (ixy - 1) / (je_in - js_in + 1) + is_in;

      precip_l(ixy_inner) = 0.0;
      precip_r(ixy_inner) = 0.0;
      precip_i(ixy_inner) = 0.0;
      precip_s(ixy_inner) = 0.0;
      precip_g(ixy_inner) = 0.0;

      for (int kk = 1; kk <= nz; ++kk) {
        precip_r1d(kk, ixy_inner) = 0.0;
        precip_s1d(kk, ixy_inner) = 0.0;
        precip_g1d(kk, ixy_inner) = 0.0;
        precip_so1d(kk, ixy_inner) = 0.0;
      }
      for (int iq = 1; iq <= mphys_parameters::nq; ++iq)
        for (int kk = 1; kk <= nz; ++kk) tend(kk, iq, ixy_inner) = mphys_parameters::ZERO_REAL_WP;
      zero_procs(procs.view(), ixy_inner);
      // aerosol_tend(:,:,ixy_inner)=ZERO_REAL_WP
      for (int ia = aerosol_tend.lb(2); ia <= aerosol_tend.ub(2); ++ia)
        for (int kk = aerosol_tend.lb(1); kk <= aerosol_tend.ub(1); ++kk)
          aerosol_tend(kk, ia, ixy_inner) = mphys_parameters::ZERO_REAL_WP;
      if (l_process) throw std::runtime_error("shipway_microphysics: l_process not ported");
      // set cloud fraction fields
      for (int kk = 1; kk <= nz; ++kk) {
        k = k_start + kk - 1;
        cffields(kk, i_cfl, ixy_inner) = cfliq(k, i, j);
        cffields(kk, i_cfr, ixy_inner) = cfrain(k, i, j);
        cffields(kk, i_cfi, ixy_inner) = cfice(k, i, j);
        cffields(kk, i_cfs, ixy_inner) = cfsnow(k, i, j);
        cffields(kk, i_cfg, ixy_inner) = cfgr(k, i, j);
        // Set the qfields
        qfields(kk, i_qv, ixy_inner) = qv(k, i, j);
        qfields(kk, i_th, ixy_inner) = theta(k, i, j);
        if (nq_l > 0) qfields(kk, i_ql, ixy_inner) = q1(k, i, j);
        if (nq_r > 0) qfields(kk, i_qr, ixy_inner) = q2(k, i, j);
        if (nq_l > 1) qfields(kk, i_nl, ixy_inner) = q3(k, i, j);
        if (nq_r > 1) qfields(kk, i_nr, ixy_inner) = q4(k, i, j);
        if (nq_r > 2) qfields(kk, i_m3r, ixy_inner) = q5(k, i, j);
        if (nq_i > 0) qfields(kk, i_qi, ixy_inner) = q6(k, i, j);
        if (nq_s > 0) qfields(kk, i_qs, ixy_inner) = q7(k, i, j);
        if (nq_g > 0) qfields(kk, i_qg, ixy_inner) = q8(k, i, j);
        if (nq_i > 1) qfields(kk, i_ni, ixy_inner) = q9(k, i, j);
        if (nq_s > 1) qfields(kk, i_ns, ixy_inner) = q10(k, i, j);
        if (nq_g > 1) qfields(kk, i_ng, ixy_inner) = q11(k, i, j);
        if (nq_s > 2) qfields(kk, i_m3s, ixy_inner) = q12(k, i, j);
        if (nq_g > 2) qfields(kk, i_m3g, ixy_inner) = q13(k, i, j);
        dqfields(kk, i_qv, ixy_inner) = dqv(k, i, j);
        dqfields(kk, i_th, ixy_inner) = dth(k, i, j);
        if (nq_l > 0) dqfields(kk, i_ql, ixy_inner) = dq1(k, i, j);
        if (nq_r > 0) dqfields(kk, i_qr, ixy_inner) = dq2(k, i, j);
        if (nq_l > 1) dqfields(kk, i_nl, ixy_inner) = dq3(k, i, j);
        if (nq_r > 1) dqfields(kk, i_nr, ixy_inner) = dq4(k, i, j);
        if (nq_r > 2) dqfields(kk, i_m3r, ixy_inner) = dq5(k, i, j);
        if (nq_i > 0) dqfields(kk, i_qi, ixy_inner) = dq6(k, i, j);
        if (nq_s > 0) dqfields(kk, i_qs, ixy_inner) = dq7(k, i, j);
        if (nq_g > 0) dqfields(kk, i_qg, ixy_inner) = dq8(k, i, j);
        if (nq_i > 1) dqfields(kk, i_ni, ixy_inner) = dq9(k, i, j);
        if (nq_s > 1) dqfields(kk, i_ns, ixy_inner) = dq10(k, i, j);
        if (nq_g > 1) dqfields(kk, i_ng, ixy_inner) = dq11(k, i, j);
        if (nq_s > 2) dqfields(kk, i_m3s, ixy_inner) = dq12(k, i, j);
        if (nq_g > 2) dqfields(kk, i_m3g, ixy_inner) = dq13(k, i, j);
      }
      if (aerosol_option > 0) {
        using namespace mphys_switches;
        const std::pair<int, V3<double>*> af[] = {
            {i_am1, &a1}, {i_an1, &a2}, {i_am2, &a3}, {i_an2, &a4}, {i_am3, &a5}, {i_an3, &a6}, {i_am4, &a7},
            {i_am5, &a8}, {i_am6, &a9}, {i_an6, &a10}, {i_am7, &a11}, {i_am8, &a12}, {i_am9, &a13},
            {i_am10, &a14}, {i_an10, &a15}, {i_an11, &a16}, {i_an12, &a17}, {i_ak1, &a18}, {i_ak2, &a19},
            {i_ak3, &a20}};
        for (const auto& [ix, a] : af)
          if (ix > 0)
            for (int kk = 1; kk <= nz; ++kk) aerofields(kk, ix, ixy_inner) = (*a)(k_start + kk - 1, i, j);
        const std::pair<int, V3<double>*> daf[] = {
            {i_am1, &da1}, {i_an1, &da2}, {i_am2, &da3}, {i_an2, &da4}, {i_am3, &da5}, {i_an3, &da6},
            {i_am4, &da7}, {i_am5, &da8}, {i_am6, &da9}, {i_an6, &da10}, {i_am7, &da11}, {i_am8, &da12},
            {i_am9, &da13}, {i_am10, &da14}, {i_an10, &da15}, {i_an11, &da16}, {i_an12, &da17}};
        for (const auto& [ix, a] : daf)
          if (ix > 0)
            for (int kk = 1; kk <= nz; ++kk) daerofields(kk, ix, ixy_inner) = (*a)(k_start + kk - 1, i, j);
      }
    }  // ixy_inner

    // inner loop pushed into set_passive_fields
    // set fields which will not be modified
    set_passive_fields(nxy_inner_loop, ixy_outer, is_in, js_in, je_in, dt, as1(rho), as1(pressure), as1(exner),
                       as1(dz), as1(w), as1(tke), qfields.view());

    // Do the business...
    V2<double> precip_v = precip.view();
    precip_v.lo1 = 1;
    precip_v.lo2 = 1;
    microphysics_common(nxy_inner_loop, ixy_outer, is_in, js_in, je_in, dt, qfields.view(), cffields.view(),
                        dqfields.view(), tend.view(), procs.view(), precip_v, precip_l.view(), precip_r.view(),
                        precip_i.view(), precip_s.view(), precip_g.view(), precip_r1d.view(),
                        precip_s1d.view(), precip_so1d.view(), precip_g1d.view(), aerophys.view(),
                        aerochem.view(), aeroact.view(), dustphys.view(), dustchem.view(), dustact.view(),
                        aeroice.view(), dustliq.view(), aerofields.view(), daerofields.view(),
                        aerosol_tend.view(), aerosol_procs.view(), V1<double>{passive_fields::rhcrit_1d.v.data(), 1});

    // Relate back tendencies
    for (ixy_inner = 1; ixy_inner <= nxy_inner_loop; ++ixy_inner) {
      ixy = (ixy_outer - 1) * nxy_inner + ixy_inner;
      j = (((ixy - 1) % (je_in - js_in + 1)) + (je_in - js_in + 1)) % (je_in - js_in + 1) + js_in;
      i = (ixy - 1) / (je_in - js_in + 1) + is_in;

      for (int kk = 1; kk <= nz; ++kk) {
        k = k_start + kk - 1;
        dqv(k, i, j) = tend(kk, i_qv, ixy_inner);
        dth(k, i, j) = tend(kk, i_th, ixy_inner);
        dq1(k, i, j) = tend(kk, i_ql, ixy_inner);
        dq2(k, i, j) = tend(kk, i_qr, ixy_inner);
        if (cloud_params.l_2m) dq3(k, i, j) = tend(kk, i_nl, ixy_inner);
        if (rain_params.l_2m) dq4(k, i, j) = tend(kk, i_nr, ixy_inner);
        if (rain_params.l_3m) dq5(k, i, j) = tend(kk, i_m3r, ixy_inner);

        if (!l_warm) {
          if (ice_params.l_1m) dq6(k, i, j) = tend(kk, i_qi, ixy_inner);
          if (snow_params.l_1m) dq7(k, i, j) = tend(kk, i_qs, ixy_inner);
          if (graupel_params.l_1m) dq8(k, i, j) = tend(kk, i_qg, ixy_inner);
          if (ice_params.l_2m) dq9(k, i, j) = tend(kk, i_ni, ixy_inner);
          if (snow_params.l_2m) dq10(k, i, j) = tend(kk, i_ns, ixy_inner);
          if (graupel_params.l_2m) dq11(k, i, j) = tend(kk, i_ng, ixy_inner);
          if (snow_params.l_3m) dq12(k, i, j) = tend(kk, i_m3s, ixy_inner);
          if (graupel_params.l_3m) dq13(k, i, j) = tend(kk, i_m3g, ixy_inner);
        }
      }

      if (l_process) {
        throw std::runtime_error("shipway_microphysics: l_process not ported");
      } else {
        // (the Fortran sets da1..da7 and da9..da17 to zero but not da8)
        for (k = k_start; k <= k_end; ++k) {
          da1(k, i, j) = 0.0;
          da2(k, i, j) = 0.0;
          da3(k, i, j) = 0.0;
          da4(k, i, j) = 0.0;
          da5(k, i, j) = 0.0;
          da6(k, i, j) = 0.0;
          da7(k, i, j) = 0.0;
          da9(k, i, j) = 0.0;
          da10(k, i, j) = 0.0;
          da11(k, i, j) = 0.0;
          da12(k, i, j) = 0.0;
          da13(k, i, j) = 0.0;
          da14(k, i, j) = 0.0;
          da15(k, i, j) = 0.0;
          da16(k, i, j) = 0.0;
          da17(k, i, j) = 0.0;
        }
      }

      if (l_warm) {
        if (casdiags.l_surface_cloud) casdiags.surfacecloudr(i, j) = precip_l(ixy_inner);
        if (casdiags.l_surface_rain) casdiags.surfacerainr(i, j) = precip_r(ixy_inner);
        if (casdiags.l_surface_snow) casdiags.surfacesnowr(i, j) = 0.0;
        if (casdiags.l_surface_graup) casdiags.surfacegraupr(i, j) = 0.0;
        if (casdiags.l_rainfall_3d)
          for (k = k_start; k <= k_end; ++k) casdiags.rainfall_3d(i, j, k) = precip_r1d(k - k_start + 1, ixy_inner);
        if (casdiags.l_snowfall_3d)
          for (k = k_start; k <= k_end; ++k) casdiags.snowfall_3d(i, j, k) = 0.0;
        if (casdiags.l_snowonly_3d)
          for (k = k_start; k <= k_end; ++k) casdiags.snowonly_3d(i, j, k) = 0.0;
        if (casdiags.l_graupfall_3d)
          for (k = k_start; k <= k_end; ++k) casdiags.graupfall_3d(i, j, k) = 0.0;
      } else {  // l_warm
        if (casdiags.l_surface_rain) casdiags.surfacerainr(i, j) = precip_r(ixy_inner);
        if (casdiags.l_surface_snow) casdiags.surfacesnowr(i, j) = precip_s(ixy_inner);
        if (casdiags.l_surface_graup) casdiags.surfacegraupr(i, j) = precip_g(ixy_inner);
        if (casdiags.l_rainfall_3d)
          for (k = k_start; k <= k_end; ++k) casdiags.rainfall_3d(i, j, k) = precip_r1d(k - k_start + 1, ixy_inner);
        if (casdiags.l_snowfall_3d)
          for (k = k_start; k <= k_end; ++k) casdiags.snowfall_3d(i, j, k) = precip_s1d(k - k_start + 1, ixy_inner);
        if (casdiags.l_snowonly_3d)
          for (k = k_start; k <= k_end; ++k) casdiags.snowonly_3d(i, j, k) = precip_so1d(k - k_start + 1, ixy_inner);
        if (casdiags.l_graupfall_3d)
          for (k = k_start; k <= k_end; ++k) casdiags.graupfall_3d(i, j, k) = precip_g1d(k - k_start + 1, ixy_inner);
      }  // l_warm

      if (casdiags.l_radar) {
        const V2<double> q_column = slice3(qfields.view(), ixy_inner), cf_column = slice3(cffields.view(), ixy_inner);
        A1<double> rho_column(1, nz), dbz_tot_c(1, nz), dbz_g_c(1, nz), dbz_i_c(1, nz), dbz_s_c(1, nz), dbz_l_c(1, nz), dbz_r_c(1, nz);
        for (k = k_start; k <= k_end; ++k) rho_column(k - k_start + 1) = rho(k, i, j);
        tidy_qin(ixy_inner, q_column, nullptr);
        casim_reflec(ixy_inner, nz, mphys_parameters::nq, rho_column, q_column, cf_column, dbz_tot_c, dbz_g_c, dbz_i_c, dbz_s_c, dbz_l_c, dbz_r_c);
        for (k = k_start; k <= k_end; ++k) {
          kc = k - k_start + 1;
          casdiags.dbz_tot(i, j, k) = dbz_tot_c(kc);
          casdiags.dbz_g(i, j, k) = dbz_g_c(kc);
          casdiags.dbz_s(i, j, k) = dbz_s_c(kc);
          casdiags.dbz_i(i, j, k) = dbz_i_c(kc);
          casdiags.dbz_l(i, j, k) = dbz_l_c(kc);
          casdiags.dbz_r(i, j, k) = dbz_r_c(kc);
        }
      }

      if (casdiags.l_hail) throw std::runtime_error("shipway_microphysics: hail diagnostics not ported");

      if (casdiags.l_tendency_dg) {
        for (k = k_start; k <= k_end; ++k) {
          kc = k - k_start + 1;
          casdiags.dth_cond_evap(i, j, k) =
              procs(cloud_params.i_1m, i_cond.id, ixy_inner).column_data(kc) * Lv / cp * rexner(kc, ixy_inner);
          casdiags.dqv_cond_evap(i, j, k) = -(procs(cloud_params.i_1m, i_cond.id, ixy_inner).column_data(kc));
          casdiags.dth_total(i, j, k) = tend(kc, i_th, ixy_inner);
          casdiags.dqv_total(i, j, k) = tend(kc, i_qv, ixy_inner);
          casdiags.dqc(i, j, k) = tend(kc, i_ql, ixy_inner);
          casdiags.dqr(i, j, k) = tend(kc, i_qr, ixy_inner);

          if (!l_warm) {
            casdiags.dqi(i, j, k) = tend(kc, i_qi, ixy_inner);
            casdiags.dqs(i, j, k) = tend(kc, i_qs, ixy_inner);
            casdiags.dqg(i, j, k) = tend(kc, i_qg, ixy_inner);
          }
        }
      }

      if (casdiags.l_lwp) {
        waterpath = 0.0;
        for (k = k_start; k <= k_end; ++k) waterpath = waterpath + (rho(k, i, j) * dz(k, i, j) * qfields(k, i_ql, ixy_inner));
        casdiags.lwp(i, j) = waterpath;
      }
      if (casdiags.l_rwp) {
        waterpath = 0.0;
        for (k = k_start; k <= k_end; ++k) waterpath = waterpath + (rho(k, i, j) * dz(k, i, j) * qfields(k, i_qr, ixy_inner));
        casdiags.rwp(i, j) = waterpath;
      }
      if (casdiags.l_iwp) {
        waterpath = 0.0;
        for (k = k_start; k <= k_end; ++k) waterpath = waterpath + (rho(k, i, j) * dz(k, i, j) * qfields(k, i_qi, ixy_inner));
        casdiags.iwp(i, j) = waterpath;
      }
      if (casdiags.l_swp) {
        waterpath = 0.0;
        for (k = k_start; k <= k_end; ++k) waterpath = waterpath + (rho(k, i, j) * dz(k, i, j) * qfields(k, i_qs, ixy_inner));
        casdiags.swp(i, j) = waterpath;
      }
      if (casdiags.l_gwp) {
        waterpath = 0.0;
        for (k = k_start; k <= k_end; ++k) waterpath = waterpath + (rho(k, i, j) * dz(k, i, j) * qfields(k, i_qg, ixy_inner));
        casdiags.gwp(i, j) = waterpath;
      }
    }  // ixy_inner
  }  // ixy_outer
}

// update_q (micro_main.f90)
void update_q(V2<double> qfields_in, V2<double> qfields, V2<double> tend, const bool* l_aerosol,
              const bool* l_fixneg) {
  using mphys_switches::i_m3g;
  using mphys_switches::i_m3r;
  using mphys_switches::i_m3s;
  using mphys_switches::i_ng;
  using mphys_switches::i_ni;
  using mphys_switches::i_nl;
  using mphys_switches::i_nr;
  using mphys_switches::i_ns;
  using mphys_switches::i_ql;
  using mphys_switches::i_qg;
  using mphys_switches::i_qi;
  using mphys_switches::i_qr;
  using mphys_switches::i_qs;

  bool l_fix = false;
  if (l_fixneg != nullptr) l_fix = *l_fixneg;

  // ubound(tend,2): nq for the hydrometeor fields, ntotala for aerosol (tend is (nz, nq) / (nz, ntotala))
  const int lb1 = tend.lo1, ub1 = tend.lo1 + tend.n1 - 1;
  const int ub2 = (l_aerosol != nullptr) ? mphys_switches::ntotala : mphys_parameters::nq;

  for (int iqx = 1; iqx <= ub2; ++iqx) {
    for (int k = lb1; k <= ub1; ++k) {
      qfields(k, iqx) = qfields_in(k, iqx) + tend(k, iqx);
    }
  }

  if (!(l_aerosol != nullptr) && l_fix) {
    // quick lem fixes  - this code should never be used ?
    for (int iqx = 1; iqx <= ub2; ++iqx) {
      for (int k = lb1; k <= ub1; ++k) {
        if (iqx == i_ni && qfields(k, iqx) <= 0.0) {
          qfields(k, iqx) = 0.0;
          qfields(k, i_qi) = 0.0;
        }
        if (iqx == i_nr && qfields(k, iqx) <= 0.0) {
          qfields(k, iqx) = 0.0;
          qfields(k, i_qr) = 0.0;
          if (i_m3r != 0) qfields(k, i_m3r) = 0.0;
        }
        if (iqx == i_nl && qfields(k, iqx) <= 0.0) {
          qfields(k, iqx) = 0.0;
          qfields(k, i_ql) = 0.0;
        }
        if (iqx == i_ns && qfields(k, iqx) <= 0.0) {
          qfields(k, iqx) = 0.0;
          qfields(k, i_qs) = 0.0;
          if (i_m3s != 0) qfields(k, i_m3s) = 0.0;
        }
        if (iqx == i_ng && qfields(k, iqx) <= 0.0) {
          qfields(k, iqx) = 0.0;
          qfields(k, i_qg) = 0.0;
          if (i_m3g != 0) qfields(k, i_m3g) = 0.0;
        }
      }
    }
  }
}

// gather_process_diagnostics (micro_main.f90): only called for casdiags%l_process_rates diagnostics.
void gather_process_diagnostics(int ixy_inner, int i, int j, int k_start_, int k_end_, int ncall) {
  (void)ixy_inner; (void)i; (void)j; (void)k_start_; (void)k_end_; (void)ncall;
  throw std::runtime_error("gather_process_diagnostics: process-rate diagnostics not ported");
}

}  // namespace lfric::physics::casim
