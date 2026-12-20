// Port of large_scale_precipitation/CASIM/casim_switches.f90 (module casim_switches).
// imdi = -32768 (UM missing_data_mod).
#pragma once

namespace lfric::physics::casim {

namespace casim_switches {

constexpr int imdi = -32768;

inline bool l_mp_cloudnumber = false;
inline bool l_mp_rainnumber = false;
inline bool l_mp_rain3mom = false;
inline bool l_mp_icenumber = false;
inline bool l_mp_snownumber = false;
inline bool l_mp_snow3mom = false;
inline bool l_mp_graupnumber = false;
inline bool l_mp_graup3mom = false;

inline bool l_mp_activesolliquid = false;
inline bool l_mp_activesolrain = false;
inline bool l_mp_activeinsolice = false;
inline bool l_mp_activesolice = false;
inline bool l_mp_activeinsolliquid = false;
inline bool l_mp_activesolnumber = false;
inline bool l_mp_activeinsolnumber = false;

inline bool l_fix_aerosol = false;
inline bool l_tracer_aerosol = false;
inline bool l_ukca_aerosol = false;
inline bool l_ukca_feeding_in = false;
inline bool l_ukca_feeding_out = false;

inline bool l_asci_progs = false;

inline bool l_casim_warm_only = false;

inline bool l_kfsm = false;

inline int n_casim_progs = imdi;

inline int casim_moments_option = imdi;

inline bool l_cfrac_casim_precip_frac = false;
inline bool l_mphys_CF_1 = false;
inline bool l_rad_CF_1 = false;
inline bool l_div_cfrac_tidy_only = false;
inline bool l_cfrac_casim_precip_frac_seeding = false;
inline bool l_cfrac_casim_div_CF = true;

inline bool l_min_cdnc = true;

inline bool l_rm_bit_compare = false;

inline bool l_cfrac_casim_diag_scheme = false;

inline bool l_casimmphys_diags = false;

inline bool l_set_casim_lbc_number = false;

// uninitialised in the Fortran (static storage: zero)
inline int cloud_mom = 0;
inline int rain_mom = 0;
inline int ice_mom = 0;
inline int snow_mom = 0;
inline int graup_mom = 0;

constexpr int no_moments = 0;
constexpr int single_moment = 1;
constexpr int double_moment = 2;
constexpr int triple_moment = 3;

constexpr int no_aerosol_modes = 0;
constexpr int soluble_accumulation_coarse = 1;
constexpr int soluble_all_modes = 2;
constexpr int soluble_insoluble_modes = 3;

// uninitialised in the Fortran (set in um_physics_init_mod)
inline int its = 0, ite = 0, jts = 0, jte = 0, kts = 0, kte = 0;
inline int ils = 0, ile = 0, jls = 0, jle = 0, kls = 0, kle = 0;
inline int irs = 0, ire = 0, jrs = 0, jre = 0, krs = 0, kre = 0;

constexpr int i_AitkenSolMass = 1;
constexpr int i_AitkenSolNumber = 2;
constexpr int i_AccumSolMass = 3;
constexpr int i_AccumSolNumber = 4;
constexpr int i_CoarseSolMass = 5;
constexpr int i_CoarseSolNumber = 6;

constexpr int i_CoarseDustMass = 7;
constexpr int i_CoarseDustNumber = 8;
constexpr int i_AccumDustMass = 9;
constexpr int i_AccumDustNumber = 10;

constexpr int n_casim_tracers = 10;

constexpr int no_processing = 0;
constexpr int passive_processing = 1;
constexpr int full_processing = 2;
constexpr int passive_ice_only = 3;
constexpr int passive_liquid_only = 4;

}  // namespace casim_switches

}  // namespace lfric::physics::casim
