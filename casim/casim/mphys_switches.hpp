// Port of casim/mphys_switches.f90 (module mphys_switches).
// Conventions of this port of the module:
//  - Fortran fixed-size arrays (soluble_modes(3), active_cloud(2), aero_index%ccn_m(maxmodes) ...) are
//    F1<T,N> (below): 1-based element access with operator(), e.g. soluble_modes(1), aero_index.ccn_m(2).
//    LOGICAL array elements are lg.
//  - hydro_names / aero_names are std::vector<std::string>: element iq of the Fortran is names[iq-1]
//    (strings padded on the right to the Fortran lengths 10 / 20).
//  - complexity%nmoments is an A1<int> (1-based, size nspecies).
//  - pswitch / aswitch components are bool* (read as *pswitch.l_praut), set in derive_logicals().
//  - Optional arguments (allocp's l_onoff, alloca's i_ccn/i_in) are pointers (nullptr = absent).
//  - Entities the Fortran module only re-exports (cloud_params, p1, thresh_small, i_cond, ...) are referenced
//    through their owning modules (mphys_parameters, thresholds, process_routines).
#pragma once

#include <string>
#include <vector>

#include "physics/casim/casim_common.hpp"

// glibc's <alloca.h> defines alloca as a macro; the Fortran routine of that name (CASIM alloca) needs it gone.
#ifdef alloca
#undef alloca
#endif

namespace lfric::physics::casim {

namespace mphys_switches {

// Fixed-size Fortran array a(1:N)
template <class T, int N>
struct F1 {
  T v[N];
  T& operator()(int i) { return v[i - 1]; }
  const T& operator()(int i) const { return v[i - 1]; }
};

inline bool mphys_is_set = false;

// Microphysics option: 5 digit integer, digits = number of moments of cloud, rain, ice, snow, graupel
inline int option = 22222;

// Aerosol modes (replaces old aerosol_option)
inline F1<int, 3> soluble_modes = {{0, 0, 0}};
inline F1<int, 2> insoluble_modes = {{0, 0}};
inline F1<lg, 2> active_cloud = {{0, 0}};
inline F1<lg, 2> active_ice = {{0, 0}};
inline F1<lg, 1> active_rain = {{0}};
inline F1<lg, 2> active_number = {{0, 0}};
inline bool l_warm = false;  // Only use warm rain microphysics

inline bool l_cfrac_casim_diag_scheme = false;
inline bool l_prf_cfrac = true;
inline bool l_adjust_D0 = true;
inline bool l_kk00 = true;
inline bool l_aeroproc_midway = false;
inline bool l_aeroproc_no_coarse = false;
inline bool l_bypass_which_mode = false;
inline int iopt_which_mode = 1;
inline bool l_ukca_casim = false;

inline std::vector<std::string> hydro_names;  // character(10), allocatable
inline std::vector<std::string> aero_names;   // character(20), allocatable

inline int inumber = 1;
inline int imass = 2;
inline int ihyg = 3;
inline int isol = 1;
inline int iinsol = 2;
inline int activate_in_cloud = 1;

// standard hydrometeor indices
inline int i_qv = 0, i_ql = 0, i_nl = 0, i_qr = 0, i_nr = 0, i_m3r = 0, i_qi = 0, i_ni = 0;
inline int i_qs = 0, i_ns = 0, i_m3s = 0, i_qg = 0, i_ng = 0, i_m3g = 0, i_qh = 0, i_nh = 0;
inline int i_m3h = 0, i_th = 0;

// cloud fraction indices (fixed)
inline int i_cfl = 1, i_cfr = 2, i_cfi = 3, i_cfs = 4, i_cfg = 5;

// location indices of different moments
inline int i_qstart = 1;
inline int i_nstart = 0;   // uninitialised in the Fortran (set in set_mphys_switches)
inline int i_m3start = 0;  // uninitialised in the Fortran
inline int i_hstart = 3;

inline int ntotalq = 0;   // uninitialised in the Fortran
inline int ntotala = 0;   // uninitialised in the Fortran
inline int nactivea = 0;  // uninitialised in the Fortran
inline int nactived = 0;  // uninitialised in the Fortran

inline int nq_l = 0, nq_r = 0, nq_i = 0, nq_s = 0, nq_g = 0;

inline bool l_2mc = false, l_2mr = false, l_3mr = false;
inline bool l_2mi = false, l_2ms = false, l_3ms = false, l_2mg = false, l_3mg = false;

// aerosol indices
inline int i_am1 = 0, i_an1 = 0, i_am2 = 0, i_an2 = 0, i_am3 = 0, i_an3 = 0, i_am4 = 0, i_am5 = 0;
inline int i_am6 = 0, i_an6 = 0, i_am7 = 0;
inline int i_am8 = 0, i_am9 = 0;
inline int i_am10 = 0, i_an10 = 0;
inline int i_an11 = 0, i_an12 = 0;
inline int i_ak1 = 0, i_ak2 = 0, i_ak3 = 0;

struct complexity {
  int nspecies = 0;
  A1<int> nmoments;  // pointer array, allocated in set_mphys_switches (1-based)
  int nprocesses = 0;
};

constexpr int maxmodes = 3;  // maximum ccn/in modes

struct aerosol_index {
  int nccn = 0;
  int nin = 0;
  F1<int, maxmodes> ccn_m = {{0, 0, 0}};
  F1<int, maxmodes> ccn_n = {{0, 0, 0}};
  F1<int, maxmodes> ccn_k = {{0, 0, 0}};
  F1<int, maxmodes> in_m = {{0, 0, 0}};
  F1<int, maxmodes> in_n = {{0, 0, 0}};
  int i_aitken = 0;
  int i_accum = 0;
  int i_coarse = 0;
  int i_accum_dust = 0;
  int i_coarse_dust = 0;
};

inline complexity hydro_complexity;
inline complexity aero_complexity;
inline aerosol_index aero_index;

// substepping
inline double max_step_length = 10.0;
inline double max_sed_length = 2.0;

inline bool l_gamma_online = false;
inline bool l_subseds_maxv = false;
inline bool l_sed_eulexp = true;
inline double cfl_vt_max = 1.0;
inline double mpof = 0.5;
inline bool l_srg = false;
inline bool l_reisner_graupel_embryo = false;

// process switches
inline bool l_abelshipway = true;
inline bool l_sed_3mdiff = false;
inline bool l_sed_icecloud_as_1m = false;
inline bool l_sed_rain_1m = false;
inline bool l_sed_snow_1m = false;
inline bool l_sed_graupel_1m = false;
inline bool l_cons = false;
inline bool l_inuc = true;

inline bool l_sg = true;
inline bool l_g = true;
inline bool l_halletmossop = true;
inline bool l_sip_icebreakup = false;
inline bool l_sip_dropletshatter = false;
inline bool l_no_pgacs_in_sumprocs = false;

inline bool l_harrington = false;

inline bool l_condensation = true;
inline bool l_evaporation = true;
inline bool l_rain = true;
inline bool l_sed = true;
inline bool l_boussinesq = false;
inline int diag_mu_option = -999;

inline bool l_iaut = true;
inline bool l_imelt = true;
inline bool l_iacw = true;
inline bool l_idep = true;
inline bool l_isub = true;

inline bool l_pos1 = true, l_pos2 = true, l_pos3 = true, l_pos4 = true, l_pos5 = true, l_pos6 = true;

// (Fortran "target" logicals: pswitch points at them)
inline bool l_pcond = true, l_praut = true, l_pracw = true, l_pracr = true, l_prevp = true;
inline bool l_psedl = true, l_psedr = true, l_ptidy = true, l_ptidy2 = true, l_pinuc = true;
inline bool l_pidep = true, l_piacw = true, l_psaut = true, l_psdep = true, l_psacw = true;
inline bool l_pgdep = true, l_pseds = true, l_psedi = true, l_psedg = true, l_psaci = true;
inline bool l_praci = true, l_psacr = true;
inline bool l_pgacr = false;
inline bool l_pgacw = true;
inline bool l_pgaci = false, l_pgacs = false, l_piagg = false;
inline bool l_psagg = true;
inline bool l_pgagg = false;
inline bool l_psbrk = true, l_pgshd = true, l_pihal = true;
inline bool l_piics = false, l_pidps = false;
inline bool l_psmlt = true, l_pgmlt = true, l_phomr = true, l_phomc = true;
inline bool l_pssub = true, l_pgsub = true, l_pisub = true, l_pimlt = true;

inline bool l_tidy_conserve_E = true;
inline bool l_tidy_conserve_q = true;
inline bool l_tidy_negonly = true;

inline bool l_preventsmall = false;

struct process_switch {
  bool* l_pcond = nullptr;
  bool* l_praut = nullptr;
  bool* l_pracw = nullptr;
  bool* l_pracr = nullptr;
  bool* l_prevp = nullptr;
  bool* l_psedl = nullptr;
  bool* l_psedr = nullptr;
  bool* l_pinuc = nullptr;
  bool* l_pidep = nullptr;
  bool* l_piacw = nullptr;
  bool* l_psaut = nullptr;
  bool* l_psdep = nullptr;
  bool* l_psacw = nullptr;
  bool* l_pgdep = nullptr;
  bool* l_pseds = nullptr;
  bool* l_psedi = nullptr;
  bool* l_psedg = nullptr;
  bool* l_psaci = nullptr;
  bool* l_praci = nullptr;
  bool* l_psacr = nullptr;
  bool* l_pgacr = nullptr;
  bool* l_pgacw = nullptr;
  bool* l_pgaci = nullptr;
  bool* l_pgacs = nullptr;
  bool* l_piagg = nullptr;
  bool* l_psagg = nullptr;
  bool* l_pgagg = nullptr;
  bool* l_psbrk = nullptr;
  bool* l_pgshd = nullptr;
  bool* l_pihal = nullptr;
  bool* l_piics = nullptr;
  bool* l_pidps = nullptr;
  bool* l_psmlt = nullptr;
  bool* l_pgmlt = nullptr;
  bool* l_phomr = nullptr;
  bool* l_phomc = nullptr;
  bool* l_pssub = nullptr;
  bool* l_pgsub = nullptr;
  bool* l_pisub = nullptr;
  bool* l_pimlt = nullptr;
  bool* l_tidy = nullptr;
  bool* l_tidy2 = nullptr;
};

inline process_switch pswitch;

inline double contact_efficiency = 0.0001;
inline double immersion_efficiency = 1.0;

inline double max_mu = 35.0;
inline double max_mu_frac = 0.75;
inline double fix_mu = 2.5;

inline bool l_inhom_revp = true;

// Aerosol-cloud switches
inline int aerosol_option = 0;

inline bool l_separate_rain = false;
inline bool l_process = false;
inline bool l_passivenumbers = false;
inline bool l_passivenumbers_ice = false;
inline int process_level = 0;

// aerosol process switches ("target" logicals)
inline bool l_aacc = true, l_ased = true, l_dsaut = true, l_aact = true, l_aaut = true, l_aacw = true;
inline bool l_aevp = true, l_asedr = true, l_arevp = true, l_asedl = true, l_atidy = true, l_atidy2 = true;
inline bool l_dnuc = true, l_dsub = true, l_dsedi = true, l_dseds = true, l_dsedg = true, l_dssub = true;
inline bool l_dgsub = true, l_dhomc = true, l_dhomr = true, l_dimlt = true, l_dsmlt = true, l_dgmlt = true;
inline bool l_diacw = true, l_dsacw = true, l_dgacw = true, l_dsacr = true, l_dgacr = true, l_draci = true;

struct aerosol_switch {
  bool* l_aacc = nullptr;
  bool* l_ased = nullptr;
  bool* l_dsaut = nullptr;
  bool* l_aact = nullptr;
  bool* l_aaut = nullptr;
  bool* l_aacw = nullptr;
  bool* l_aevp = nullptr;
  bool* l_asedr = nullptr;
  bool* l_arevp = nullptr;
  bool* l_asedl = nullptr;
  bool* l_atidy = nullptr;
  bool* l_atidy2 = nullptr;
  bool* l_dnuc = nullptr;
  bool* l_dsub = nullptr;
  bool* l_dsedi = nullptr;
  bool* l_dseds = nullptr;
  bool* l_dsedg = nullptr;
  bool* l_dssub = nullptr;
  bool* l_dgsub = nullptr;
  bool* l_dhomc = nullptr;
  bool* l_dhomr = nullptr;
  bool* l_dimlt = nullptr;
  bool* l_dsmlt = nullptr;
  bool* l_dgmlt = nullptr;
  bool* l_diacw = nullptr;
  bool* l_dsacw = nullptr;
  bool* l_dgacw = nullptr;
  bool* l_dsacr = nullptr;
  bool* l_dgacr = nullptr;
  bool* l_draci = nullptr;
};

inline aerosol_switch aswitch;

inline bool l_raci_g = true;
inline bool l_onlycollect = false;
inline int i_aerosed_method = 1;

inline int iopt_act = 0;
constexpr int iopt_shipway_act = 5;
inline bool l_active_inarg2000 = false;
inline int iopt_rcrit = 0;
inline int iopt_auto = 1;
inline int iopt_accr = 1;
inline int iopt_inuc = 1;
inline bool l_itotsg = false;
inline bool l_passive = false;
inline bool l_passive3m = false;
inline bool l_limit_psd = true;
inline bool l_nudge_to_cooper = true;
inline bool l_override_checks = false;
inline bool l_SM_fix_n0 = true;
inline bool l_kfsm = false;

}  // namespace mphys_switches

void set_mphys_switches(int in_option, int in_aerosol_option);
// allocq(i, iq, names, p_name): names is the 1-based Fortran array (element iq = names[iq-1])
void allocq(int& i, int& iq, std::vector<std::string>& names, const std::string& p_name);
// l_onoff optional: pointer, nullptr when absent
void allocp(process_name& proc, int& iproc, int& idgproc, const std::string& p_name, const bool* l_onoff = nullptr);
// i_ccn, i_in optional: pointers, nullptr when absent
void alloca(int& i, int& iq, std::vector<std::string>& names, const std::string& p_name,
            mphys_switches::aerosol_index& aero_index, const int* i_ccn = nullptr, const int* i_in = nullptr);
void derive_logicals();

}  // namespace lfric::physics::casim
