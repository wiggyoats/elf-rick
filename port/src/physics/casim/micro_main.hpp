// Port of CASIM micro_main.f90 (module micro_main): initialise/finalise, shipway_microphysics (the entry
// point called by the CASIM kernel), microphysics_common and update_q. The source is split in two files:
// micro_main.cpp (init/finalise, shipway_microphysics, update_q, gather_process_diagnostics) and
// micro_main_b.cpp (microphysics_common).
// Module variables of micro_main live in namespace micro_main (all persistent state, set in initialise_micromain).
// Notes on this port:
//  - aerosol_option > 0, l_process, shipway activation, casim_reflec, hail, process-rate diagnostics and
//    l_rp2_casim are not ported (they throw).
//  - the aerosol arrays (aerofields, daerofields, aerosol_tend, aerosol_procs) have the Fortran's dummy shape
//    (1,1,nxy_inner) because aerosol_option = 0.
#pragma once

#include "physics/casim/casim_common.hpp"
#include "physics/casim/type_aerosol.hpp"

namespace lfric::physics::casim {

namespace micro_main {

inline bool l_tendency_loc = false;
inline bool l_warm_loc = false;

inline int i_start = 0, i_end = 0;  // upper and lower i levels which are to be used
inline int j_start = 0, j_end = 0;
inline int k_start = 0, k_end = 0;

inline A2<double> precip;  // diagnostic for surface precip rate (il:iu, jl:ju)

inline A3<double> dqfields, qfields, tend;
inline A3<double> daerofields, aerofields, aerosol_tend;
inline A3<double> cffields;  // cloud fraction fields

inline A3<process_rate> procs;
inline A3<process_rate> aerosol_procs;

inline A1<aerosol_active> aeroact;
inline A1<aerosol_phys> aerophys;
inline A1<aerosol_chem> aerochem;

inline A1<aerosol_active> dustact;
inline A1<aerosol_phys> dustphys;
inline A1<aerosol_chem> dustchem;

inline A1<aerosol_active> aeroice;  // soluble aerosol in ice
inline A1<aerosol_active> dustliq;  // insoluble aerosol in liquid

inline A3<double> qfields_in;
inline A3<double> qfields_mod;
inline A3<double> aerofields_in;
inline A3<double> aerofields_mod;

inline A2<lg> l_Tcold;    // temperature below freezing
inline A2<lg> l_sigevap;  // significant evaporation

inline A1<int> columns;  // columns the inner loop has to do

inline double DTPUD = uninit_value<double>();  // time step for puddle diagnostic (default real)

}  // namespace micro_main

void initialise_micromain(int il, int iu, int jl, int ju, int kl, int ku, int is_in, int ie_in, int js_in,
                          int je_in, int ks_in, int ke_in, bool l_tendency);

void finalise_micromain();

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
                          int ie_in, int js_in, int je_in);

// microphysics_common (module-private in the Fortran). aerosol_procs is always present (optional in the Fortran).
void microphysics_common(int nxy_inner_loop, int ixy_outer, int is_in, int js_in, int je_in, double dt,
                         V3<double> qfields, V3<double> cffields, V3<double> dqfields, V3<double> tend,
                         V3<process_rate> procs, V2<double> precip, V1<double> precip_l, V1<double> precip_r,
                         V1<double> precip_i, V1<double> precip_s, V1<double> precip_g, V2<double> precip_r1d,
                         V2<double> precip_s1d, V2<double> precip_so1d, V2<double> precip_g1d,
                         V1<aerosol_phys> aerophys, V1<aerosol_chem> aerochem, V1<aerosol_active> aeroact,
                         V1<aerosol_phys> dustphys, V1<aerosol_chem> dustchem, V1<aerosol_active> dustact,
                         V1<aerosol_active> aeroice, V1<aerosol_active> dustliq, V3<double> aerofields,
                         V3<double> daerofields, V3<double> aerosol_tend, V3<process_rate> aerosol_procs,
                         V1<double> rhcrit_1d);

// update_q: l_aerosol / l_fixneg are the optional logical arguments (nullptr = absent).
// ubound(tend,2) is nq (hydrometeor fields) or ntotala (when l_aerosol is present).
void update_q(V2<double> qfields_in, V2<double> qfields, V2<double> tend, const bool* l_aerosol,
              const bool* l_fixneg);

// gather_process_diagnostics: process-rate diagnostics are not ported (throws).
void gather_process_diagnostics(int ixy_inner, int i, int j, int k_start, int k_end, int ncall);

}  // namespace lfric::physics::casim
