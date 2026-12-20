// Port of casim/sum_procs.f90 (module sum_process). Optional Fortran dummies are pointers.
#pragma once
#include "physics/casim/casim_common.hpp"

namespace lfric::physics::casim {

namespace sum_process {
// allocated in micro_main (initialise_micromain): (nz, ntotalq) and (nz, ntotala)
inline A2<double> tend_temp;
inline A2<double> aerosol_tend_temp;
}  // namespace sum_process

void sum_aprocs(double dst, int nz, V2<process_rate> procs, V2<double> tend, V1<process_name> iprocs);

void sum_procs(int ixy_inner, double dst, int nz, V2<process_rate> procs, V2<double> tend,
               V1<process_name> iprocs, const bool* l_thermalexchange, const int* i_thirdmoment,
               const V2<double>* qfields, const bool* l_passive);

}  // namespace lfric::physics::casim
