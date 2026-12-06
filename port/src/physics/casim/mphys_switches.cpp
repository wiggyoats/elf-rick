// Port of casim/mphys_switches.f90 (routines of module mphys_switches).
#include "physics/casim/mphys_switches.hpp"

#include <cmath>

#include "physics/casim/casim_parent.hpp"
#include "physics/casim/mphys_parameters.hpp"
#include "physics/casim/process_routines.hpp"
#include "physics/casim/thresholds.hpp"

namespace lfric::physics::casim {

namespace {
// character(len=n) :: s = adjustr(trim(p)): the trimmed string, stored left-justified blank-padded to n
std::string fixed_len(const std::string& p, std::size_t n) {
  std::string t = p;
  while (!t.empty() && t.back() == ' ') t.pop_back();
  // adjustr of a string without trailing blanks changes nothing
  t.resize(n, ' ');
  return t;
}
}  // namespace

// set_mphys_switches (mphys_switches.f90)
void set_mphys_switches(int in_option, int in_aerosol_option) {
  using namespace mphys_switches;
  using casim_parent_mod::casim_parent;
  using casim_parent_mod::parent_um;
  using mphys_parameters::cloud_params;
  using mphys_parameters::graupel_params;
  using mphys_parameters::ice_params;
  using mphys_parameters::ice_params_kf;
  using mphys_parameters::ice_params_orig;
  using mphys_parameters::p1;
  using mphys_parameters::p2;
  using mphys_parameters::p3;
  using mphys_parameters::rain_params;
  using mphys_parameters::rain_params_kf;
  using mphys_parameters::rain_params_orig;
  using mphys_parameters::snow_params;
  using namespace process_routines;

  int iq = uninit_value<int>(), iproc = uninit_value<int>(), idgproc = uninit_value<int>();
  bool l_on = false;
  double k1 = uninit_value<double>(), k2 = uninit_value<double>(), k3 = uninit_value<double>();

  if (!mphys_is_set) {
    if (in_option == 11111) {
      l_kfsm = true;
    }

    if (casim_parent == parent_um && l_sed_eulexp) {
      // AH - forces a long sedimentation step, preventing sedimentation substepping
      max_step_length = 120.0;
      max_sed_length = 120.0;
    }

    derive_logicals();
    option = in_option;
    aerosol_option = in_aerosol_option;
    // Set level of aerosol processing
    switch (process_level) {
      case 1:
        l_process = true;
        l_passivenumbers = true;
        l_passivenumbers_ice = true;
        break;
      case 2:
        l_process = true;
        l_passivenumbers = false;
        l_passivenumbers_ice = false;
        break;
      case 3:
        l_process = true;
        l_passivenumbers = false;
        l_passivenumbers_ice = true;
        break;
      case 4:
        l_process = true;
        l_passivenumbers = true;
        l_passivenumbers_ice = false;
        break;
      default:  // 0
        l_process = false;
        l_passivenumbers = false;
        l_passivenumbers_ice = false;
        break;
    }

    if (l_warm) l_passivenumbers_ice = false;  // Override if there's no ice

    switch (option) {
      case 1: option = 23000; break;
      case 2: option = 12000; break;
      case 3: option = 11000; break;
      case 4: option = 13000; break;
      case 5: option = 22000; break;
      case 6: option = 22220; break;
      case 7: option = 22222; break;
      default: break;
    }
    nq_l = option / 10000;
    nq_r = (option - nq_l * 10000) / 1000;
    if (!l_warm) {
      nq_i = (option - nq_l * 10000 - nq_r * 1000) / 100;
      nq_s = (option - nq_l * 10000 - nq_r * 1000 - nq_i * 100) / 10;
      nq_g = (option - nq_l * 10000 - nq_r * 1000 - nq_i * 100 - nq_s * 10);
    }

    ntotalq = 2 + nq_l + nq_r + nq_i + nq_s + nq_g;

    // Logicals...
    if (nq_l > 1) l_2mc = true;
    if (nq_r > 1) l_2mr = true;
    if (nq_r > 2) l_3mr = true;
    if (nq_i > 1) l_2mi = true;
    if (nq_s > 1) l_2ms = true;
    if (nq_s > 2) l_3ms = true;
    if (nq_g > 1) l_2mg = true;
    if (nq_g > 2) l_3mg = true;

    // Names
    hydro_names.assign(std::size_t(ntotalq), std::string(10, ' '));

    //-----------------
    // Allocate indices
    //-----------------
    iq = 0;
    allocq(i_qv, iq, hydro_names, "qv");
    allocq(i_th, iq, hydro_names, "th");

    // first moments
    allocq(i_ql, iq, hydro_names, "ql");
    allocq(i_qr, iq, hydro_names, "qr");
    if (!l_warm) {
      if (nq_i > 0) allocq(i_qi, iq, hydro_names, "qi");
      if (nq_s > 0) allocq(i_qs, iq, hydro_names, "qs");
      if (nq_g > 0) allocq(i_qg, iq, hydro_names, "qg");
    }

    // second moments
    i_nstart = iq + 1;
    if (l_2mc) allocq(i_nl, iq, hydro_names, "nl");
    if (l_2mr) allocq(i_nr, iq, hydro_names, "nr");
    if (!l_warm) {
      if (l_2mi) allocq(i_ni, iq, hydro_names, "ni");
      if (l_2ms) allocq(i_ns, iq, hydro_names, "ns");
      if (l_2mg) allocq(i_ng, iq, hydro_names, "ng");
    }

    // third moments
    i_m3start = iq + 1;
    if (l_3mr) allocq(i_m3r, iq, hydro_names, "m3r");
    if (!l_warm) {
      if (l_3ms) allocq(i_m3s, iq, hydro_names, "m3s");
      if (l_3mg) allocq(i_m3g, iq, hydro_names, "m3g");
    }

    // Set params
    if (l_kfsm) {
      // Kalli's single moment in use, so use his new parameters
      rain_params = rain_params_kf;
      ice_params = ice_params_kf;
    } else {
      // Use the original parameters
      rain_params = rain_params_orig;
      ice_params = ice_params_orig;
    }

    cloud_params.i_1m = i_ql;
    cloud_params.i_2m = i_nl;

    rain_params.i_1m = i_qr;
    rain_params.i_2m = i_nr;
    rain_params.i_3m = i_m3r;

    ice_params.i_1m = i_qi;
    ice_params.i_2m = i_ni;

    snow_params.i_1m = i_qs;
    snow_params.i_2m = i_ns;
    snow_params.i_3m = i_m3s;

    graupel_params.i_1m = i_qg;
    graupel_params.i_2m = i_ng;
    graupel_params.i_3m = i_m3g;

    // Set complexity
    if (l_warm) {
      hydro_complexity.nspecies = 2;
    } else {
      hydro_complexity.nspecies = 5;
    }

    hydro_complexity.nmoments = A1<int>(1, hydro_complexity.nspecies);
    hydro_complexity.nmoments(1) = nq_l;
    hydro_complexity.nmoments(2) = nq_r;
    if (!l_warm) {
      hydro_complexity.nmoments(3) = nq_i;
      hydro_complexity.nmoments(4) = nq_s;
      hydro_complexity.nmoments(5) = nq_g;
    }

    //-----------------------------------------
    // Set logicals for 1/2/3 moments in params
    //-----------------------------------------
    if (i_ql > 0) cloud_params.l_1m = true;
    if (i_qr > 0) rain_params.l_1m = true;
    if (i_qi > 0) ice_params.l_1m = true;
    if (i_qs > 0) snow_params.l_1m = true;
    if (i_qg > 0) graupel_params.l_1m = true;

    if (i_nl > 0) cloud_params.l_2m = true;
    if (i_nr > 0) rain_params.l_2m = true;
    if (i_m3r > 0) rain_params.l_3m = true;

    if (i_ni > 0) ice_params.l_2m = true;
    if (i_ns > 0) snow_params.l_2m = true;
    if (i_m3s > 0) snow_params.l_3m = true;
    if (i_ng > 0) graupel_params.l_2m = true;
    if (i_m3g > 0) graupel_params.l_3m = true;

    //-------------------------------------
    // Set thresholds for various qfields
    //-------------------------------------
    {
      using namespace thresholds;
      thresh_small = A1<double>(0, ntotalq);  // Note that 0 index will be written to
      k3 = p2 - p1;
      k1 = (p3 - p2) / k3;
      k2 = (p1 - p3) / k3;
      // if a variable is not used
      thresh_small(i_qv) = qv_small;
      thresh_small(i_th) = th_small;
      thresh_small(i_ql) = ql_small;
      thresh_small(i_qr) = qr_small;
      thresh_small(i_nl) = nl_small;
      thresh_small(i_nr) = nr_small;
      thresh_small(i_m3r) = std::exp(-k1 * std::log(qr_small) - k2 * std::log(nr_small));
      thresh_small(i_qi) = qi_small;
      thresh_small(i_ni) = ni_small;
      thresh_small(i_qs) = qs_small;
      thresh_small(i_ns) = ns_small;
      thresh_small(i_m3s) = std::exp(-k1 * std::log(qs_small) - k2 * std::log(ns_small));
      thresh_small(i_qg) = qg_small;
      thresh_small(i_ng) = ng_small;
      thresh_small(i_m3g) = std::exp(-k1 * std::log(qg_small) - k2 * std::log(ng_small));

      thresh_tidy = A1<double>(0, ntotalq);  // Note that 0 index will be written to
      thresh_tidy(i_qv) = qv_tidy;
      thresh_tidy(i_th) = th_tidy;
      thresh_tidy(i_ql) = ql_tidy;
      thresh_tidy(i_qr) = qr_tidy;
      thresh_tidy(i_nl) = nl_tidy;
      thresh_tidy(i_nr) = nr_tidy;
      thresh_tidy(i_m3r) = std::exp(-2.0 * k1 * std::log(qr_tidy) - 2.0 * k2 * std::log(nr_tidy));
      thresh_tidy(i_qi) = qi_tidy;
      thresh_tidy(i_qs) = qs_tidy;
      thresh_tidy(i_ni) = ni_tidy;
      thresh_tidy(i_ns) = ns_tidy;
      thresh_tidy(i_m3s) = std::exp(-2.0 * k1 * std::log(qs_tidy) - 2.0 * k2 * std::log(ns_tidy));
      thresh_tidy(i_qg) = qg_tidy;
      thresh_tidy(i_ng) = ng_tidy;
      // (sic: the Fortran uses qs_tidy, ns_tidy for the graupel m3 threshold)
      thresh_tidy(i_m3g) = std::exp(-2.0 * k1 * std::log(qs_tidy) - 2.0 * k2 * std::log(ns_tidy));

      thresh_sig = A1<double>(0, ntotalq);  // Note that 0 index will be written to
      thresh_sig(i_ql) = ql_sig;
      thresh_sig(i_qr) = qr_sig;
      thresh_sig(i_qs) = qs_sig;
      thresh_sig(i_qi) = qi_sig;
      thresh_sig(i_qg) = qg_sig;

      thresh_large = A1<double>(0, ntotalq);  // Note that 0 index will be written to
      thresh_large(i_ql) = ql_large;
      thresh_large(i_qr) = qr_large;
      thresh_large(i_qs) = qs_large;
      thresh_large(i_qi) = qi_large;
      thresh_large(i_qg) = qg_large;
      thresh_large(i_nl) = nl_large;
      thresh_large(i_nr) = nr_large;
      thresh_large(i_ns) = ns_large;
      thresh_large(i_ni) = ni_large;
      thresh_large(i_ng) = ng_large;
      thresh_large(i_m3r) = std::exp(-k1 * std::log(qr_large) - k2 * std::log(nr_large));
      thresh_large(i_m3s) = std::exp(-k1 * std::log(qs_large) - k2 * std::log(ns_large));
      thresh_large(i_m3g) = std::exp(-k1 * std::log(qg_large) - k2 * std::log(ng_large));
    }

    switch (aerosol_option) {
      case 1:
        soluble_modes = {{0, 2, 2}};
        insoluble_modes = {{0, 0}};
        break;
      case 2:
        soluble_modes = {{2, 2, 2}};
        insoluble_modes = {{0, 0}};
        break;
      case 3:
        soluble_modes = {{2, 2, 2}};
        insoluble_modes = {{0, 2}};
        break;
      case 4:
        soluble_modes = {{2, 2, 2}};
        insoluble_modes = {{0, 2}};
        break;
      default:
        // Use defaults or assign directly through namelists
        break;
    }

    // NB active_X switches have been made obsolete by l_process, l_passivenumbers and l_separate_rain
    if (l_process) {
      if (l_warm) {
        active_cloud = {{1, 0}};
        active_ice = {{0, 0}};
      } else {
        active_cloud = {{1, 1}};
        active_ice = {{1, 1}};
      }
      if (l_separate_rain) active_rain = {{1}};
      if (l_passivenumbers) active_number(1) = 1;
      if (l_passivenumbers_ice) active_number(2) = 1;
    }

    // count(active_cloud(isol:isol)) + count(active_ice(isol:isol)) + count(active_rain) + count(active_number(isol:isol))
    nactivea = (active_cloud(isol) ? 1 : 0) + (active_ice(isol) ? 1 : 0) + (active_rain(1) ? 1 : 0) +
               (active_number(isol) ? 1 : 0);
    nactived = (active_cloud(iinsol) ? 1 : 0) + (active_ice(iinsol) ? 1 : 0) + (active_number(iinsol) ? 1 : 0);
    // Increase ntotala by sum(soluble_modes) in Jan 2019 to make space for hygroscopicity properties from UKCA
    {
      int sum_sol = 0, sum_insol = 0, c_cloud = 0, c_ice = 0, c_rain = 0, c_number = 0;
      for (int i = 1; i <= 3; ++i) sum_sol = sum_sol + soluble_modes(i);
      for (int i = 1; i <= 2; ++i) sum_insol = sum_insol + insoluble_modes(i);
      for (int i = 1; i <= 2; ++i) c_cloud += active_cloud(i) ? 1 : 0;
      for (int i = 1; i <= 2; ++i) c_ice += active_ice(i) ? 1 : 0;
      c_rain = active_rain(1) ? 1 : 0;
      for (int i = 1; i <= 2; ++i) c_number += active_number(i) ? 1 : 0;
      ntotala = 2 * sum_sol + sum_insol + c_cloud + c_ice + c_rain + c_number;
    }
    aero_names.assign(std::size_t(ntotala), std::string(20, ' '));

    //-----------------
    // Allocate indices
    //-----------------
    iq = 0;
    if (soluble_modes(1) > 1) alloca(i_am1, iq, aero_names, "AitkenSolMass", aero_index, &imass);
    if (soluble_modes(1) > 0) alloca(i_an1, iq, aero_names, "AitkenSolNumber", aero_index, &inumber);
    if (soluble_modes(2) > 1) alloca(i_am2, iq, aero_names, "AccumSolMass", aero_index, &imass);
    if (soluble_modes(2) > 0) alloca(i_an2, iq, aero_names, "AccumSolNumber", aero_index, &inumber);
    if (soluble_modes(3) > 1) alloca(i_am3, iq, aero_names, "CoarseSolMass", aero_index, &imass);
    if (soluble_modes(3) > 0) alloca(i_an3, iq, aero_names, "CoarseSolNumber", aero_index, &inumber);
    if (active_cloud(isol)) alloca(i_am4, iq, aero_names, "ActiveSolCloud", aero_index);
    if (active_rain(isol)) alloca(i_am5, iq, aero_names, "ActiveSolRain", aero_index);
    if (insoluble_modes(2) > 1) alloca(i_am6, iq, aero_names, "CoarseInsolMass", aero_index, nullptr, &imass);
    if (insoluble_modes(2) > 0) alloca(i_an6, iq, aero_names, "CoarseInsolNumber", aero_index, nullptr, &inumber);
    if (active_ice(iinsol)) alloca(i_am7, iq, aero_names, "ActiveInsolIce", aero_index);
    if (active_ice(isol)) alloca(i_am8, iq, aero_names, "ActiveSolIce", aero_index);
    if (active_cloud(iinsol)) alloca(i_am9, iq, aero_names, "ActiveInsolCloud", aero_index);
    if (insoluble_modes(1) > 1) alloca(i_am10, iq, aero_names, "AccumInsolMass", aero_index, nullptr, &imass);
    if (insoluble_modes(1) > 0) alloca(i_an10, iq, aero_names, "AccumInsolNumber", aero_index, nullptr, &inumber);
    if (active_number(isol)) alloca(i_an11, iq, aero_names, "ActiveSolNumber", aero_index);
    if (active_number(iinsol)) alloca(i_an12, iq, aero_names, "ActiveInsolNumber", aero_index);
    // The order of these matters, safest to add new ones at the end.
    if (soluble_modes(1) > 0) alloca(i_ak1, iq, aero_names, "AitkenSolBk", aero_index, &ihyg);
    if (soluble_modes(2) > 0) alloca(i_ak2, iq, aero_names, "AccumSolBk", aero_index, &ihyg);
    if (soluble_modes(3) > 0) alloca(i_ak3, iq, aero_names, "CoarseSolBk", aero_index, &ihyg);

    {
      int c_sol = 0, c_insol = 0, c_cloud = 0, c_ice = 0, c_rain = 0, c_number = 0;
      for (int i = 1; i <= 3; ++i) c_sol += soluble_modes(i) > 0 ? 1 : 0;
      for (int i = 1; i <= 2; ++i) c_insol += insoluble_modes(i) > 0 ? 1 : 0;
      for (int i = 1; i <= 2; ++i) c_cloud += active_cloud(i) ? 1 : 0;
      for (int i = 1; i <= 2; ++i) c_ice += active_ice(i) ? 1 : 0;
      c_rain = active_rain(1) ? 1 : 0;
      for (int i = 1; i <= 2; ++i) c_number += active_number(i) ? 1 : 0;
      aero_complexity.nspecies = c_sol + c_insol + c_cloud + c_ice + c_rain + c_number;
    }

    if (soluble_modes(1) > 0) aero_index.i_aitken = 1;
    if (soluble_modes(2) > 0) aero_index.i_accum = aero_index.i_aitken + 1;
    if (soluble_modes(3) > 0) aero_index.i_coarse = aero_index.i_accum + 1;
    if (insoluble_modes(1) > 0) aero_index.i_accum_dust = 1;
    if (insoluble_modes(2) > 0) aero_index.i_coarse_dust = aero_index.i_accum_dust + 1;

    if (l_process) {
      using namespace thresholds;
      thresh_atidy = A1<double>(0, ntotala);  // Note that 0 index will be written to
      thresh_atidy(i_am1) = aeromass_small;
      thresh_atidy(i_an1) = aeronumber_small;
      thresh_atidy(i_am2) = aeromass_small;
      thresh_atidy(i_an2) = aeronumber_small;
      thresh_atidy(i_am3) = aeromass_small;
      thresh_atidy(i_an3) = aeronumber_small;
      thresh_atidy(i_am4) = aeromass_small;
      thresh_atidy(i_am5) = aeromass_small;
      thresh_atidy(i_am6) = aeromass_small;
      thresh_atidy(i_an6) = aeronumber_small;
      thresh_atidy(i_am7) = aeromass_small;
      thresh_atidy(i_am8) = aeromass_small;
      thresh_atidy(i_am9) = aeromass_small;
      thresh_atidy(i_am10) = aeromass_small;
      thresh_atidy(i_an10) = aeronumber_small;
      thresh_atidy(i_an11) = aeronumber_small;
      thresh_atidy(i_an12) = aeronumber_small;
    }

    //--------------------------
    // Set the process choices
    //--------------------------
    iopt_accr = 1;
    iopt_auto = 1;

    // Automatically set cloud sedimentation ON with Paul's new cloud fraction scheme.
    if (l_prf_cfrac) {
      l_psedl = true;
      l_psedi = true;
    }

    //--------------------------
    // Allocate process indices
    //--------------------------
    iproc = 0;
    idgproc = 0;
    // AH - Allocate all warm processes even if procs are not used
    allocp(i_cond, iproc, idgproc, "pcond");
    allocp(i_praut, iproc, idgproc, "praut");
    allocp(i_pracw, iproc, idgproc, "pracw");
    allocp(i_pracr, iproc, idgproc, "pracr");
    allocp(i_prevp, iproc, idgproc, "prevp");
    allocp(i_psedl, iproc, idgproc, "psedl");
    allocp(i_psedr, iproc, idgproc, "psedr");
    allocp(i_tidy, iproc, idgproc, "ptidy");
    allocp(i_tidy2, iproc, idgproc, "ptidy2");
    if (!l_warm) {
      allocp(i_inuc, iproc, idgproc, "pinuc");
      allocp(i_idep, iproc, idgproc, "pidep");
      allocp(i_iacw, iproc, idgproc, "piacw");
      allocp(i_saut, iproc, idgproc, "psaut");
      allocp(i_sdep, iproc, idgproc, "psdep");
      allocp(i_sacw, iproc, idgproc, "psacw");
      allocp(i_gdep, iproc, idgproc, "pgdep");
      allocp(i_pseds, iproc, idgproc, "pseds");
      allocp(i_psedi, iproc, idgproc, "psedi");
      allocp(i_psedg, iproc, idgproc, "psedg");
      allocp(i_saci, iproc, idgproc, "psaci");
      allocp(i_raci, iproc, idgproc, "praci");
      allocp(i_sacr, iproc, idgproc, "psacr");
      allocp(i_gacr, iproc, idgproc, "pgacr");
      allocp(i_gacw, iproc, idgproc, "pgacw");
      allocp(i_gaci, iproc, idgproc, "pgaci");
      allocp(i_gacs, iproc, idgproc, "pgacs");
      allocp(i_iagg, iproc, idgproc, "piagg");
      allocp(i_sagg, iproc, idgproc, "psagg");
      allocp(i_gagg, iproc, idgproc, "pgagg");
      allocp(i_sbrk, iproc, idgproc, "psbrk");
      allocp(i_gshd, iproc, idgproc, "pgshd");
      allocp(i_ihal, iproc, idgproc, "pihal");
      allocp(i_smlt, iproc, idgproc, "psmlt");
      allocp(i_gmlt, iproc, idgproc, "pgmlt");
      allocp(i_homr, iproc, idgproc, "phomr");
      allocp(i_homc, iproc, idgproc, "phomc");
      allocp(i_ssub, iproc, idgproc, "pssub");
      allocp(i_gsub, iproc, idgproc, "pgsub");
      allocp(i_isub, iproc, idgproc, "pisub");
      allocp(i_imlt, iproc, idgproc, "pimlt");
      allocp(i_iics, iproc, idgproc, "piics");
      allocp(i_idps, iproc, idgproc, "pidps");
    }
    hydro_complexity.nprocesses = iproc;

    // allocate process indices for aerosols...
    iproc = 0;
    if (l_process) {
      if (l_aact) allocp(i_aact, iproc, idgproc, "aact");
      if (l_aaut) allocp(i_aaut, iproc, idgproc, "aaut");
      if (l_aacw) allocp(i_aacw, iproc, idgproc, "aacw");
      if (l_aevp) allocp(i_aevp, iproc, idgproc, "aevp");
      if (l_asedr) allocp(i_asedr, iproc, idgproc, "asedr");
      if (l_arevp) allocp(i_arevp, iproc, idgproc, "arevp");
      if (l_asedl) allocp(i_asedl, iproc, idgproc, "asedl");
      //... additional tidying processes
      if (l_atidy) allocp(i_atidy, iproc, idgproc, "atidy");
      if (l_atidy2) allocp(i_atidy2, iproc, idgproc, "atidy2");
      //... ice related processes
      l_on = !l_warm;
      if (l_dnuc) allocp(i_dnuc, iproc, idgproc, "dnuc", &l_on);
      if (l_dsub) allocp(i_dsub, iproc, idgproc, "dsub", &l_on);
      if (l_dsedi) allocp(i_dsedi, iproc, idgproc, "dsedi", &l_on);
      if (l_dseds) allocp(i_dseds, iproc, idgproc, "dseds", &l_on);
      if (l_dsedg) allocp(i_dsedg, iproc, idgproc, "dsedg", &l_on);
      if (l_dssub) allocp(i_dssub, iproc, idgproc, "dssub", &l_on);
      if (l_dgsub) allocp(i_dgsub, iproc, idgproc, "dgsub", &l_on);
      if (l_dhomc) allocp(i_dhomc, iproc, idgproc, "dhomc", &l_on);
      if (l_dhomr) allocp(i_dhomr, iproc, idgproc, "dhomr", &l_on);
      if (l_dimlt) allocp(i_dimlt, iproc, idgproc, "dimlt", &l_on);
      if (l_dsmlt) allocp(i_dsmlt, iproc, idgproc, "dsmlt", &l_on);
      if (l_dgmlt) allocp(i_dgmlt, iproc, idgproc, "dgmlt", &l_on);
      if (l_diacw) allocp(i_diacw, iproc, idgproc, "diacw", &l_on);
      if (l_dsacw) allocp(i_dsacw, iproc, idgproc, "dsacw", &l_on);
      if (l_dgacw) allocp(i_dgacw, iproc, idgproc, "dgacw", &l_on);
      if (l_dsacr) allocp(i_dsacr, iproc, idgproc, "dsacr", &l_on);
      if (l_dgacr) allocp(i_dgacr, iproc, idgproc, "dgacr", &l_on);
      if (l_draci) allocp(i_draci, iproc, idgproc, "draci", &l_on);
    }
    aero_complexity.nprocesses = iproc;

    // Set switches for having ice breakup and droplet shattering
    if (l_sip_icebreakup) {
      l_pgaci = true;
      l_pgacs = true;
      l_piics = true;
      l_no_pgacs_in_sumprocs = true;
    }

    if (l_sip_dropletshatter) {
      l_phomr = true;
      l_pidps = true;
    }

    // Ensure we only do this at the start of the run
    mphys_is_set = true;
  }
}

// Allocate an index to a q variable (allocq, mphys_switches.f90)
void allocq(int& i, int& iq, std::vector<std::string>& names, const std::string& p_name) {
  i = iq + 1;
  iq = i;
  names[std::size_t(iq - 1)] = fixed_len(p_name, 10);
}

// allocp (mphys_switches.f90)
void allocp(process_name& proc, int& iproc, int& idgproc, const std::string& p_name, const bool* l_onoff) {
  iproc = iproc + 1;
  idgproc = idgproc + 1;
  proc.id = iproc;
  const std::string s = fixed_len(p_name, 20);
  for (std::size_t c = 0; c < 20; ++c) proc.p_name[c] = s[c];
  proc.p_name[20] = '\0';
  if (l_onoff != nullptr) {
    proc.on = *l_onoff;
  } else {
    proc.on = true;
  }
}

// Allocate an index to an aerosol variable (alloca, mphys_switches.f90)
void alloca(int& i, int& iq, std::vector<std::string>& names, const std::string& p_name,
            mphys_switches::aerosol_index& aero_index, const int* i_ccn, const int* i_in) {
  using mphys_switches::ihyg;
  using mphys_switches::imass;
  using mphys_switches::inumber;
  int is_ccn = 0, is_in = 0, nin = uninit_value<int>(), nccn = uninit_value<int>();
  if (i_ccn != nullptr) is_ccn = *i_ccn;
  if (i_in != nullptr) is_in = *i_in;

  i = iq + 1;
  iq = i;
  names[std::size_t(iq - 1)] = fixed_len(p_name, 20);
  if (is_ccn == imass) {
    // represents mass of aerosol which can act as ccn
    nccn = 0;
    for (int m = 1; m <= mphys_switches::maxmodes; ++m) nccn += aero_index.ccn_m(m) > 0 ? 1 : 0;
    nccn = nccn + 1;
    aero_index.ccn_m(nccn) = iq;
    aero_index.nccn = nccn;
  } else if (is_ccn == inumber) {
    // represents number of aerosol which can act as ccn
    nccn = 0;
    for (int m = 1; m <= mphys_switches::maxmodes; ++m) nccn += aero_index.ccn_n(m) > 0 ? 1 : 0;
    nccn = nccn + 1;
    aero_index.ccn_n(nccn) = iq;
    aero_index.nccn = nccn;
  } else if (is_ccn == ihyg) {
    nccn = 0;
    for (int m = 1; m <= mphys_switches::maxmodes; ++m) nccn += aero_index.ccn_k(m) > 0 ? 1 : 0;
    nccn = nccn + 1;
    aero_index.ccn_k(nccn) = iq;
    aero_index.nccn = nccn;
  }
  if (is_in == imass) {
    // represents mass of aerosol which can act as in
    nin = 0;
    for (int m = 1; m <= mphys_switches::maxmodes; ++m) nin += aero_index.in_m(m) > 0 ? 1 : 0;
    nin = nin + 1;
    aero_index.in_m(nin) = iq;
    aero_index.nin = nin;
  } else if (is_in == inumber) {
    // represents number of aerosol which can act as in
    nin = 0;
    for (int m = 1; m <= mphys_switches::maxmodes; ++m) nin += aero_index.in_n(m) > 0 ? 1 : 0;
    nin = nin + 1;
    aero_index.in_n(nin) = iq;
    aero_index.nin = nin;
  }
}

// Sets logical switches which depend on or are overridden by other switches; transfers the
// namelist logicals to the derived types (derive_logicals, mphys_switches.f90)
void derive_logicals() {
  using namespace mphys_switches;

  if (l_kfsm) {
    // Kalli's single moment scheme in use, so switch off all of the process rates which are not required.
    l_psaut = false;
    l_psdep = false;
    l_psacw = false;
    l_pseds = false;
    l_psaci = false;
    l_psacr = false;
    l_pgacs = false;
    l_psagg = false;
    l_psbrk = false;
    l_pihal = false;
    l_piics = false;
    l_pidps = false;
    l_psmlt = false;
    l_pssub = false;

    // But we need to turn on ice and snow sedimentation as these are on in his runs.
    l_psedl = true;
    l_psedi = true;
  }  // l_kfsm

  pswitch.l_pcond = &l_pcond;
  pswitch.l_praut = &l_praut;
  pswitch.l_pracw = &l_pracw;
  pswitch.l_pracr = &l_pracr;
  pswitch.l_prevp = &l_prevp;
  pswitch.l_psedl = &l_psedl;
  pswitch.l_psedr = &l_psedr;
  pswitch.l_pinuc = &l_pinuc;
  pswitch.l_pidep = &l_pidep;
  pswitch.l_piacw = &l_piacw;
  pswitch.l_psaut = &l_psaut;
  pswitch.l_psdep = &l_psdep;
  pswitch.l_psacw = &l_psacw;
  pswitch.l_pgdep = &l_pgdep;
  pswitch.l_pseds = &l_pseds;
  pswitch.l_psedi = &l_psedi;
  pswitch.l_psedg = &l_psedg;
  pswitch.l_psaci = &l_psaci;
  pswitch.l_praci = &l_praci;
  pswitch.l_psacr = &l_psacr;
  pswitch.l_pgacr = &l_pgacr;
  pswitch.l_pgacw = &l_pgacw;
  pswitch.l_pgaci = &l_pgaci;
  pswitch.l_pgacs = &l_pgacs;
  pswitch.l_piagg = &l_piagg;
  pswitch.l_psagg = &l_psagg;
  pswitch.l_pgagg = &l_pgagg;
  pswitch.l_psbrk = &l_psbrk;
  pswitch.l_pgshd = &l_pgshd;
  pswitch.l_pihal = &l_pihal;
  pswitch.l_piics = &l_piics;
  pswitch.l_pidps = &l_pidps;
  pswitch.l_psmlt = &l_psmlt;
  pswitch.l_pgmlt = &l_pgmlt;
  pswitch.l_phomr = &l_phomr;
  pswitch.l_phomc = &l_phomc;
  pswitch.l_pssub = &l_pssub;
  pswitch.l_pgsub = &l_pgsub;
  pswitch.l_pisub = &l_pisub;
  pswitch.l_pimlt = &l_pimlt;
  pswitch.l_tidy = &l_ptidy;
  pswitch.l_tidy2 = &l_ptidy2;

  aswitch.l_aacc = &l_aacc;
  aswitch.l_ased = &l_ased;
  aswitch.l_dsaut = &l_dsaut;
  aswitch.l_aact = &l_aact;
  aswitch.l_aaut = &l_aaut;
  aswitch.l_aacw = &l_aacw;
  aswitch.l_aevp = &l_aevp;
  aswitch.l_asedr = &l_asedr;
  aswitch.l_arevp = &l_arevp;
  aswitch.l_asedl = &l_asedl;
  aswitch.l_atidy = &l_atidy;
  aswitch.l_atidy2 = &l_atidy2;
  aswitch.l_dnuc = &l_dnuc;
  aswitch.l_dsub = &l_dsub;
  aswitch.l_dsedi = &l_dsedi;
  aswitch.l_dseds = &l_dseds;
  aswitch.l_dsedg = &l_dsedg;
  aswitch.l_dssub = &l_dssub;
  aswitch.l_dgsub = &l_dgsub;
  aswitch.l_dhomc = &l_dhomc;
  aswitch.l_dhomr = &l_dhomr;
  aswitch.l_dimlt = &l_dimlt;
  aswitch.l_dsmlt = &l_dsmlt;
  aswitch.l_dgmlt = &l_dgmlt;
  aswitch.l_diacw = &l_diacw;
  aswitch.l_dsacw = &l_dsacw;
  aswitch.l_dgacw = &l_dgacw;
  aswitch.l_dsacr = &l_dsacr;
  aswitch.l_dgacr = &l_dgacr;
  aswitch.l_draci = &l_draci;

  if (!l_rain) {
    *pswitch.l_praut = false;
    *pswitch.l_pracw = false;
    *pswitch.l_pracr = false;
    *pswitch.l_prevp = false;
  }

  if (l_onlycollect) {
    *pswitch.l_praut = false;
    *pswitch.l_prevp = false;
    *pswitch.l_psaut = false;
    *pswitch.l_pihal = false;
    *pswitch.l_phomr = false;
    *pswitch.l_pinuc = false;
    *pswitch.l_pidep = false;
    *pswitch.l_psdep = false;
    *pswitch.l_pgdep = false;
    *pswitch.l_psmlt = false;
    *pswitch.l_pgmlt = false;
    *pswitch.l_pimlt = false;
    *pswitch.l_pcond = false;
  }

  if (!l_sg) {
    *pswitch.l_psaut = false;
    *pswitch.l_psacw = false;
    *pswitch.l_psaci = false;
    *pswitch.l_praci = false;
    *pswitch.l_psacr = false;
    *pswitch.l_pgacw = false;
    *pswitch.l_pgacr = false;
    *pswitch.l_psagg = false;
    *pswitch.l_psdep = false;
    *pswitch.l_psmlt = false;
    *pswitch.l_pseds = false;
    *pswitch.l_pihal = false;
    *pswitch.l_piics = false;
    *pswitch.l_pidps = false;
    l_g = false;
  }

  if (!l_g) {
    *pswitch.l_pgacw = false;
    *pswitch.l_pgacr = false;
    *pswitch.l_pgdep = false;
    *pswitch.l_pgmlt = false;
    *pswitch.l_psedg = false;
    *pswitch.l_pgacs = false;
    *pswitch.l_pgaci = false;
    *pswitch.l_pgshd = false;
    // this should not be switched off
    *pswitch.l_phomr = false;
    *pswitch.l_piics = false;
    *pswitch.l_pidps = false;
  }

  if (!l_halletmossop) *pswitch.l_pihal = false;
  if (!l_sip_icebreakup) {
    *pswitch.l_pgacs = false;
    *pswitch.l_piics = false;
  }
  if (!l_sip_dropletshatter) *pswitch.l_pidps = false;

  if (!(*pswitch.l_pidep || *pswitch.l_psdep || *pswitch.l_pgdep)) l_idep = false;
  if (!(*pswitch.l_pisub || *pswitch.l_pssub || *pswitch.l_pgsub)) l_isub = false;
  if (!(*pswitch.l_praut || *pswitch.l_pracw || *pswitch.l_piacw || *pswitch.l_psacw || *pswitch.l_pgacw ||
        *pswitch.l_phomc))
    l_pos1 = false;
  if (!(*pswitch.l_praci || *pswitch.l_psaci || *pswitch.l_pgaci || *pswitch.l_psaut || *pswitch.l_pisub ||
        *pswitch.l_pimlt))
    l_pos2 = false;
  if (!(*pswitch.l_prevp || *pswitch.l_psacr || *pswitch.l_pgacr || *pswitch.l_phomr)) l_pos3 = false;
  if (!(*pswitch.l_pgacs || *pswitch.l_psmlt || *pswitch.l_psacr || *pswitch.l_pssub)) l_pos4 = false;
  if (!(*pswitch.l_praut || *pswitch.l_pracw)) l_pos5 = false;
  if (!(*pswitch.l_prevp)) l_pos6 = false;
}

}  // namespace lfric::physics::casim
