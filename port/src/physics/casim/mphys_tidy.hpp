// Port of casim/mphys_tidy.f90 (module mphys_tidy). Conventions: see casim_common.hpp.
// Optional Fortran dummies are pointers (nullptr = absent).
#pragma once
#include "physics/casim/casim_common.hpp"
#include "physics/casim/mphys_parameters.hpp"  // hydro_params
#include "physics/casim/type_aerosol.hpp"      // aerosol_active

namespace lfric::physics::casim {

namespace mphys_tidy {
constexpr bool l_rescale_on_number = false;
// allocatable module arrays (lower bound 0, set in initialise_mphystidy); athresh only exists with l_process
inline A1<double> thresh, athresh, qin_thresh;
inline bool current_l_negonly = false, current_qin_l_negonly = false;
}  // namespace mphys_tidy

void initialise_mphystidy();
void recompute_qin_constants(bool l_negonly);
void recompute_constants(bool l_negonly);
void finalise_mphystidy();

void qtidy(int ixy_inner, double dt, int nz, V2<double> qfields, V2<process_rate> procs, V2<double> aerofields,
           V1<aerosol_active> aeroact, V1<aerosol_active> dustact, V1<aerosol_active> aeroice,
           V1<aerosol_active> dustliq, V2<process_rate> aeroprocs, const process_name& i_proc,
           const process_name& i_aproc, const bool* l_negonly);

void tidy_qin(int ixy_inner, V2<double> qfields, const bool* l_negonly);
void tidy_ain(V2<double> qfields, V2<double> aerofields);  // aerosol: throws

void ensure_positive(int nz, double dt, V2<double> qfields, V2<process_rate> procs, const hydro_params& params,
                     V1<process_name> iprocs_scalable, const V1<process_name>* iprocs_nonscalable,
                     const V2<process_rate>* aeroprocs, const V1<process_name>* iprocs_dependent,
                     const V1<process_name>* iprocs_dependent_ns);
void ensure_positive_aerosol(int nz, double dt, V2<double> aerofields, V2<process_rate> aerosol_procs,
                             V1<process_name> iprocs);
void ensure_saturated(int ixy_inner, int nz, V1<lg> l_Tcold, double dt, V2<double> qfields, V2<process_rate> procs,
                      V1<process_name> iprocs_scalable);

}  // namespace lfric::physics::casim
