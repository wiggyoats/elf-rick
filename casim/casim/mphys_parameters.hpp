// module mphys_parameters (mphys_parameters.f90): hydro_params, the species parameter sets and the
// scalar module variables. Module variables without an initialiser are static in Fortran, so zero.
// Variables whose Fortran declaration has capitals are also available under a lowercase alias.
#pragma once

#include "physics/casim/casim_common.hpp"
#include "physics/casim/special.hpp"

namespace lfric::physics::casim::mphys_parameters {

using special::pi;

inline double shipway_time = 0.0, micro_time = 0.0;

inline int nxy_inner = 1;  // default inner loop size

inline int nz = 0;  // number of levels
inline int nq = 0;  // number of q fields

constexpr int nspecies = 5;  // Number of different hyrdrometeors

// Components in declaration order (the structure constructors below rely on it).
struct hydro_params {
  int id;                          // identifier unique to species
  double p1, p2, p3;               // moments used
  double sp1, sp2, sp3;            // sedimentation moments
  double c_x, d_x, e_x;            // mass-diameter relation
  double a_x, b_x, f_x, g_x;       // fallspeed
  double a2_x, b2_x, f2_x;         // fallspeed Abel-Shipway
  double density;                  // density
  int i_1m, i_2m, i_3m;            // moment indices (set elsewhere)
  bool l_1m, l_2m, l_3m;           // moment logicals (set elsewhere)
  double dmin, dmax;               // size limits (Dmin, Dmax)
  double fix_mu, fix_n0;           // fixed parameter values (fix_mu, fix_N0)
  double maxv;                     // Maximum realistic bulk fall speed (m/s)
  double gam_1_mu_p1, gam_1_mu_p2;
  double gam_1_mu_sp1, gam_1_mu_sp2;
  double gam_1_mu_sp1_bx, gam_1_mu_sp2_bx;
  double gam_1_mu_sp1_b2x, gam_1_mu_sp2_b2x;
  double gam_0p5bx_mu_2p5;
  double gam_1_mu;
  double inv_p1_p2;
  double inv_p1;
  double exp_1_mu_sp1, exp_1_mu_sp2;
  double exp_1_mu_sp1_bx, exp_1_mu_sp2_bx;
  double exp_1_mu_sp1_b2x, exp_1_mu_sp2_b2x;
  double gam_3_bx_mu;
  double gam_3_bx_mu_dx;
  double gam_2_mu, gam_3_mu;
  double gam_2_mu_dx, gam_3_mu_dx;
  double gam_1_mu_dx_bx, gam_1_mu_dx;
};

// all gamma-function components start at 0
#define HYDRO_GAMMA_ZEROS 0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0

inline hydro_params cloud_params = {
    1,                       // id
    3.0, 0.0, -999.0,  // p1, p2, p3
    3.0, 0.0, -999.0,  // sp1, sp2, sp3
    pi * 997.0 / 6.0, 3.0, 0.0,  // c_x, d_x, e_x
    3.0e7, 2.0, 0.0, .5,  // a_x, b_x, f_x, g_x
    0.0, 0.0, 0.0,  // a2_x, b2_x, f2_x
    997.0,  // density
    -999, -999, -999,            // i_1m, i_2m, i_3m
    false, false, false,         // l_1m, l_2m, l_3m
    .01e-6, 200.0e-6,  // Dmin, Dmax
    2.5, 50.0e6,  // fix_mu, fix_N0
    .2,  // maxv
    HYDRO_GAMMA_ZEROS};

inline hydro_params rain_params_orig = {
    2,                       // id
    3.0, 0.0, 6.0,  // p1, p2, p3
    3.0, 0.0, 6.0,  // sp1, sp2, sp3
    pi * 997.0 / 6.0, 3.0, 0.0,  // c_x, d_x, e_x
    3000.0, 1.0, 0.0, .5,  // a_x, b_x, f_x, g_x
    -446.009, 0.782127, 4085.35,  // a2_x, b2_x, f2_x
    997.0,  // density
    -999, -999, -999,            // i_1m, i_2m, i_3m
    false, false, false,         // l_1m, l_2m, l_3m
    0.1e-6, 0.003,  // Dmin, Dmax
    2.5, 5.0e6,  // fix_mu, fix_N0
    20.0,  // maxv
    HYDRO_GAMMA_ZEROS};

inline hydro_params rain_params_kf = {
    2,                       // id
    3.0, 0.0, 6.0,  // p1, p2, p3
    3.0, 0.0, 6.0,  // sp1, sp2, sp3
    pi * 997.0 / 6.0, 3.0, 0.0,  // c_x, d_x, e_x
    130.0, .5, 0.0, .5,  // a_x, b_x, f_x, g_x
    -446.009, 0.782127, 4085.35,  // a2_x, b2_x, f2_x
    997.0,  // density
    -999, -999, -999,            // i_1m, i_2m, i_3m
    false, false, false,         // l_1m, l_2m, l_3m
    0.1e-6, 0.002,  // Dmin, Dmax
    0.0, 5.0e6,  // fix_mu, fix_N0
    10.0,  // maxv
    HYDRO_GAMMA_ZEROS};

inline hydro_params ice_params_orig = {
    3,                       // id
    3.0, 0.0, 6.0,  // p1, p2, p3
    3.0, 0.0, 6.0,  // sp1, sp2, sp3
    pi / 6.0 * 200.0, 3.0, 0.0,  // c_x, d_x, e_x
    6e6, 2.0, 0.0, .5,  // a_x, b_x, f_x, g_x
    0.0, 0.0, 0.0,  // a2_x, b2_x, f2_x
    200.0,  // density
    -999, -999, -999,            // i_1m, i_2m, i_3m
    false, false, false,         // l_1m, l_2m, l_3m
    0.1e-6, 200.0e-6,  // Dmin, Dmax
    2.5, 0.05e6,  // fix_mu, fix_N0
    5.0,  // maxv
    HYDRO_GAMMA_ZEROS};

inline hydro_params ice_params_kf = {
    3,                       // id
    2.0, 0.0, 6.0,  // p1, p2, p3
    3.0, 0.0, 6.0,  // sp1, sp2, sp3
    0.023, 2.0, 0.0,  // c_x, d_x, e_x
    14.83, .4164, 0.0, .5,  // a_x, b_x, f_x, g_x
    0.0, 0.0, 0.0,  // a2_x, b2_x, f2_x
    200.0,  // density
    -999, -999, -999,            // i_1m, i_2m, i_3m
    false, false, false,         // l_1m, l_2m, l_3m
    0.1e-6, 200.0e-6,  // Dmin, Dmax
    0.0, 10e8,  // fix_mu, fix_N0
    1.0,  // maxv
    HYDRO_GAMMA_ZEROS};

inline hydro_params snow_params = {
    4,                       // id
    2.0, 0.0, 4.0,  // p1, p2, p3
    2.0, 0.0, 4.0,  // sp1, sp2, sp3
    0.026, 2.0, 0.0,  // c_x, d_x, e_x
    12.0, 0.5, 0.0, .5,  // a_x, b_x, f_x, g_x
    0.0, 0.0, 0.0,  // a2_x, b2_x, f2_x
    100.0,  // density
    -999, -999, -999,            // i_1m, i_2m, i_3m
    false, false, false,         // l_1m, l_2m, l_3m
    100e-6, 0.006,  // Dmin, Dmax
    2.0, 0.1e6,  // fix_mu, fix_N0
    10.0,  // maxv
    HYDRO_GAMMA_ZEROS};

inline hydro_params graupel_params = {
    5,                       // id
    3.0, 0.0, 6.0,  // p1, p2, p3
    3.0, 0.0, 6.0,  // sp1, sp2, sp3
    pi * 500.0 / 6.0, 3.0, 0.0,  // c_x, d_x, e_x
    253.0, .734, 0.0, .422,  // a_x, b_x, f_x, g_x
    0.0, 0.0, 0.0,  // a2_x, b2_x, f2_x
    500.0,  // density
    -999, -999, -999,            // i_1m, i_2m, i_3m
    false, false, false,         // l_1m, l_2m, l_3m
    0.1e-6, .005,  // Dmin, Dmax
    2.5, 0.02e6,  // fix_mu, fix_N0
    20.0,  // maxv
    HYDRO_GAMMA_ZEROS};

#undef HYDRO_GAMMA_ZEROS

// uninitialised in Fortran (static, so zero)
inline hydro_params rain_params{};
inline hydro_params ice_params{};

// second set of fallspeed parameters
inline double a_i = 1024.18;
inline double b_i = 1.0;
inline A1<double> a_s;
inline A1<double> b_s;

// mass-diameter
inline double c_r = pi * 997.0 / 6.0;
inline double d_r = 3.0;

// fall-speed
inline double a_r = 130.0;
inline double b_r = .5;
inline double f_r = .0;

// Abel Shipway (2nd term) coefficients
inline double a2_r = -446.009;
inline double b2_r = 0.782127;
inline double f2_r = 4085.35;

// moments
inline double p1 = 3.0;   // number
inline double p2 = 0.0;   // mass
inline double p3 = 6.0;   // radar reflectivity
inline double sp1 = 3.0;
inline double sp2 = 1.5;
inline double sp3 = 0.0;

inline double mu_aut = 2.0;   // initial mu for autoconversion cloud to rain
inline double mu_saut = 2.0;  // initial mu for autoconversion ice to snow

// ventilation coefficients
inline double vent_1 = 0.65;
inline double vent_2 = 0.44;

// cloud droplet activation: Twomey law C1s^K1
inline double C1 = 100.0;
inline double K1 = 0.4;

// ice-phase
inline double nucleated_ice_radius = 0.0;
inline double nucleated_ice_mass = 0.0;

inline double DImax = 0.00005;  // maximum ice diameter before autoconversion (m)
inline double DI2S = 0.00005;   // mean size of ice particles autoconverting to snow (m)
inline double tau_saut = 60.0;  // Timescale for autoconversion of snow (s)

inline double DSbrk = 0.004;    // Threshold diameter for snow breakup (m)
inline double tau_sbrk = 60.0;  // Timescale for breakup of snow (s)

inline double dN_hallet_mossop = 350.0e6;  // Number of ice splinters formed per kg of rimed liquid (/kg)
inline double M0_hallet_mossop = 1.0E-18;  // Mass of newly formed ice splinter (kg)

inline double coef_ice_breakup = 280.0;  // Leading coefficient in ice-ice breakup

inline double dN_droplet_shatter = 5.0;  // Number of ejected fragment number formed per droplet shattering
inline double P_droplet_shatter = 0.20;  // Maximum probability of droplet shattering

inline double DR_melt = 0.001;  // Mean diameter of rain from melt (m)

inline double T_hom_freeze = -38.0;  // Temperature threshold for homogeneous freezing (C)

// aerosol options
inline double sigma_arc = 1.5;   // width of distribution of aerosol activated in cloud+rain
inline double sigma_disg = 1.5;  // width of distribution of dust activated in ice, snow + graupel

// concentration factors for diagnostic aerosol partitioning
inline double alpha_s_si = 0.1;
inline double alpha_s_gi = 0.01;
inline double alpha_i_si = 0.1;
inline double alpha_i_gi = 0.01;
inline double alpha_s_ri = 1.0;
inline double alpha_i_ri = 1.0;

// Some fixed values used for checking for exact equality.
constexpr double ZERO_REAL_WP = 0.0;

// lowercase aliases of the capitalised Fortran names
inline double& c1 = C1;
inline double& k1 = K1;
inline double& dimax = DImax;
inline double& di2s = DI2S;
inline double& dsbrk = DSbrk;
inline double& dn_hallet_mossop = dN_hallet_mossop;
inline double& m0_hallet_mossop = M0_hallet_mossop;
inline double& dn_droplet_shatter = dN_droplet_shatter;
inline double& p_droplet_shatter = P_droplet_shatter;
inline double& dr_melt = DR_melt;
inline double& t_hom_freeze = T_hom_freeze;
constexpr double zero_real_wp = ZERO_REAL_WP;

}  // namespace lfric::physics::casim::mphys_parameters

// `use mphys_parameters, only: hydro_params` is also available at casim level.
namespace lfric::physics::casim {
using mphys_parameters::hydro_params;
}
