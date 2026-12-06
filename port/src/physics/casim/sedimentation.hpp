// Port of CASIM sedimentation.f90 (module sedimentation).
#pragma once

#include "physics/casim/casim_common.hpp"
#include "physics/casim/mphys_parameters.hpp"
#include "physics/casim/type_aerosol.hpp"
#include "physics/casim/type_process.hpp"

namespace lfric::physics::casim {

namespace sedimentation {
// module variables (allocated in initialise_sedr, size nz)
inline A1<double> flux_n1;
inline A1<double> flux_n2;
inline A1<double> flux_n3;
inline A1<double> Grho;
}  // namespace sedimentation

void initialise_sedr();
void finalise_sedr();

// l_doaerosol: optional (nullptr when absent). precip1d is the explicit-shape precip1d(nz) dummy.
void sedr(int ixy_inner, V2<double> qfields, V1<aerosol_active> aeroact, V1<aerosol_active> dustact,
          const hydro_params& params, V2<process_rate> procs, V2<process_rate> aerosol_procs,
          V1<double> precip1d, const bool* l_doaerosol);

void sedr_1m_2m(int ixy_inner, double step_length, V2<double> qfields, V1<aerosol_active> aeroact,
                V1<aerosol_active> dustact, const hydro_params& params, V2<process_rate> procs,
                V2<process_rate> aerosol_procs, V1<double> precip1d, const bool* l_doaerosol);

void terminal_velocity_cfl(double dt, double vt, int& nsubseds_hydro, double& sed_length_hydro, int nsubseds_max,
                           double sed_length_max, double mindz);

}  // namespace lfric::physics::casim
