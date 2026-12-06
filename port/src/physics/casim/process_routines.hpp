// module process_routines (process_routines.f90). process_name instances i_cond.. live in namespace
// process_routines. procs arrays: V3<process_rate>(iq, iproc, ixy), V2<process_rate>(iq, iproc).
// A V2 view carries no upper bound for dimension 2, so zero_procs takes it explicitly (see below).
#pragma once

#include "physics/casim/casim_common.hpp"
#include "physics/casim/mphys_parameters.hpp"

namespace lfric::physics::casim::process_routines {

// NB These ids are overwritten in mphys_switches to only allocate those that are needed
inline process_name i_cond{0, 1, "pcond", false};
inline process_name i_praut{0, 2, "praut", false};
inline process_name i_pracw{0, 3, "pracw", false};
inline process_name i_pracr{0, 4, "pracr", false};
inline process_name i_prevp{0, 5, "prevp", false};
inline process_name i_psedl{0, 6, "psedl", false};
inline process_name i_psedr{0, 7, "psedr", false};
inline process_name i_tidy{0, 8, "ptidy", false};
inline process_name i_tidy2{0, 9, "ptidy2", false};
inline process_name i_inuc{0, 10, "pinuc", false};
inline process_name i_idep{0, 11, "pidep", false};
inline process_name i_iacw{0, 12, "piacw", false};
inline process_name i_saut{0, 13, "psaut", false};
inline process_name i_sdep{0, 14, "psdep", false};
inline process_name i_sacw{0, 15, "psacw", false};
inline process_name i_gdep{0, 16, "pgdep", false};
inline process_name i_pseds{0, 17, "pseds", false};
inline process_name i_psedi{0, 18, "psedi", false};
inline process_name i_psedg{0, 19, "psedg", false};
inline process_name i_saci{0, 20, "psaci", false};
inline process_name i_raci{0, 21, "praci", false};
inline process_name i_sacr{0, 22, "psacr", false};
inline process_name i_gacr{0, 23, "pgacr", false};
inline process_name i_gacw{0, 24, "pgacw", false};
inline process_name i_gaci{0, 25, "pgaci", false};
inline process_name i_gacs{0, 26, "pgacs", false};
inline process_name i_iagg{0, 27, "piagg", false};
inline process_name i_sagg{0, 28, "psagg", false};
inline process_name i_gagg{0, 29, "pgagg", false};
inline process_name i_sbrk{0, 30, "psbrk", false};
inline process_name i_gshd{0, 31, "pgshd", false};
inline process_name i_ihal{0, 32, "pihal", false};
inline process_name i_smlt{0, 33, "psmlt", false};
inline process_name i_gmlt{0, 34, "pgmlt", false};
inline process_name i_homr{0, 35, "phomr", false};
inline process_name i_homc{0, 36, "phomc", false};
inline process_name i_ssub{0, 37, "pssub", false};
inline process_name i_gsub{0, 38, "pgsub", false};
inline process_name i_isub{0, 39, "pisub", false};
inline process_name i_imlt{0, 40, "pimlt", false};
inline process_name i_iics{0, 41, "piics", false};
inline process_name i_idps{0, 42, "pidps", false};
inline process_name i_aact{0, 101, "aact", false};
inline process_name i_aaut{0, 102, "aaut", false};
inline process_name i_aacw{0, 103, "aacw", false};
inline process_name i_aevp{0, 104, "aevp", false};
inline process_name i_asedr{0, 105, "asedr", false};
inline process_name i_arevp{0, 106, "arevp", false};
inline process_name i_asedl{0, 107, "asedl", false};
inline process_name i_atidy{0, 108, "atidy", false};
inline process_name i_atidy2{0, 109, "atidy2", false};
inline process_name i_dnuc{0, 110, "dnuc", false};
inline process_name i_dsub{0, 111, "dsub", false};
inline process_name i_dsedi{0, 112, "dsedi", false};
inline process_name i_dseds{0, 113, "dseds", false};
inline process_name i_dsedg{0, 114, "dsedg", false};
inline process_name i_dssub{0, 115, "dssub", false};
inline process_name i_dgsub{0, 116, "dgsub", false};
inline process_name i_dhomc{0, 117, "dhomc", false};
inline process_name i_dhomr{0, 118, "dhomr", false};
inline process_name i_dimlt{0, 119, "dimlt", false};
inline process_name i_dsmlt{0, 120, "dsmlt", false};
inline process_name i_dgmlt{0, 121, "dgmlt", false};
inline process_name i_diacw{0, 122, "diacw", false};
inline process_name i_dsacw{0, 123, "dsacw", false};
inline process_name i_dgacw{0, 124, "dgacw", false};
inline process_name i_dsacr{0, 125, "dsacr", false};
inline process_name i_dgacr{0, 126, "dgacr", false};
inline process_name i_draci{0, 127, "draci", false};

}  // namespace lfric::physics::casim::process_routines

namespace lfric::physics::casim {

void allocate_procs(int nxy_inner, V3<process_rate> procs, int nz, int nprocs, int ntotalq);

// zero_procs(procs(:,:)[, iprocs]) with procs a rank-2 actual argument.
// A V2/V1 view carries no extent, so the extents the Fortran reads with ubound/size are explicit:
//   ub2 = ubound(procs,2);  niprocs = size(iprocs).
// iprocs (the Fortran array constructor (/i_psedl/)): a V1 of process_name; nullptr when absent
// (then every process lb2..ub2 is zeroed), else the niprocs processes iprocs(1..niprocs).
void zero_procs(V2<process_rate> procs, int ub2, const V1<process_name>* iprocs = nullptr, int niprocs = 0);

// zero_procs(procs(:,:,ixy)[, iprocs]): the usual call from micro_main, with the rank-3 array.
void zero_procs(V3<process_rate> procs, int ixy, const V1<process_name>* iprocs = nullptr, int niprocs = 0);

// zero_procs(procs(:,:,ixy), (/ i_x /)): single-process constructor
void zero_procs(V3<process_rate> procs, int ixy, const process_name& iproc);

void deallocate_procs(int nxy_inner, V3<process_rate> procs);

}  // namespace lfric::physics::casim
