// asad_chem_flux_diags (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void asad_tropospheric_mask(int& ierr);
void asad_tendency_ste(int row_length, int rows, int model_levels, int n_chem_tracers, double* all_tracers_p, double* total_number_density_p, double* volume_p, double timestep, std::string which_diagnostic, lg l_store_value, int& ierr);
void asad_mass_diagnostic(int row_length, int rows, int model_levels, double* mass_p, int& ierr);
void asad_output_tracer(int row_length, int rows, int model_levels, int n_chem_tracers, double* all_tracers_p, int& ierr);
void asad_chemical_diagnostics(int row_length, int rows, int model_levels, int chunk_size, double* dpd_full_p, double* dpw_full_p, double* prk_full_p, double* y_full_p, int ix, int jy, int klevel, double* volume_p, int& ierr);
void asad_psc_diagnostic(int row_length, int rows, int model_levels, int chunk_size, double* fpsc1_full_p, double* fpsc2_full_p, int ix, int jy, int klevel, int& ierr);
void asad_lightning_diagnostics(int row_length, int rows, std::string which_diagnostic, double* diagnostic_field_p, int& ierr);

}  // namespace lfric::physics::uk
