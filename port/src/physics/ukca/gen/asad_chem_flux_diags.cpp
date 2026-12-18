// asad_chem_flux_diags (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/asad_chem_flux_diags.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"

namespace lfric::physics::uk {

// asad_tropospheric_mask (asad_chem_flux_diags.f90 lines 1957-1992)
void asad_tropospheric_mask(int& ierr) {
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ASAD_TROPOSPHERIC_MASK";
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  throw std::runtime_error("asad_tropospheric_mask: lines 1972-1991 not ported (not run in the BOMEX reference)");
}

// asad_tendency_ste (asad_chem_flux_diags.f90 lines 1995-2103)
void asad_tendency_ste(int row_length, int rows, int model_levels, int n_chem_tracers, double* all_tracers_p, double* total_number_density_p, double* volume_p, double timestep, std::string which_diagnostic, lg l_store_value, int& ierr) {
  V4<double> all_tracers{all_tracers_p, 1, (row_length), 1, (rows), 1, (model_levels), 1, (n_chem_tracers)};
  V3<double> total_number_density{total_number_density_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> volume{volume_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ASAD_TENDENCY_STE";
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int m = uninit_value<int>();
  static lg firstcall_tendency = true;
  static lg firstcall_ste = true;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  throw std::runtime_error("asad_tendency_ste: lines 2036-2102 not ported (not run in the BOMEX reference)");
}

// asad_mass_diagnostic (asad_chem_flux_diags.f90 lines 2106-2144)
void asad_mass_diagnostic(int row_length, int rows, int model_levels, double* mass_p, int& ierr) {
  V3<double> mass{mass_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ASAD_MASS_DIAGNOSTIC";
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  throw std::runtime_error("asad_mass_diagnostic: lines 2125-2143 not ported (not run in the BOMEX reference)");
}

// asad_output_tracer (asad_chem_flux_diags.f90 lines 2283-2351)
void asad_output_tracer(int row_length, int rows, int model_levels, int n_chem_tracers, double* all_tracers_p, int& ierr) {
  V4<double> all_tracers{all_tracers_p, 1, (row_length), 1, (rows), 1, (model_levels), 1, (n_chem_tracers)};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ASAD_OUTPUT_TRACER";
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int m = uninit_value<int>();
  static lg firstcall = true;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  throw std::runtime_error("asad_output_tracer: lines 2310-2350 not ported (not run in the BOMEX reference)");
}

// asad_chemical_diagnostics (asad_chem_flux_diags.f90 lines 1475-1708)
void asad_chemical_diagnostics(int row_length, int rows, int model_levels, int chunk_size, double* dpd_full_p, double* dpw_full_p, double* prk_full_p, double* y_full_p, int ix, int jy, int klevel, double* volume_p, int& ierr) {
  using asad_mod::jpspec;
  using asad_mod::jpnr;
  V2<double> dpd_full{dpd_full_p, 1, (chunk_size), 1, (jpspec)};
  V2<double> dpw_full{dpw_full_p, 1, (chunk_size), 1, (jpspec)};
  V2<double> prk_full{prk_full_p, 1, (chunk_size), 1, (jpnr)};
  V2<double> y_full{y_full_p, 1, (chunk_size), 1, (jpspec)};
  V3<double> volume{volume_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ASAD_CHEMICAL_DIAGNOSTICS";
  static lg firstcall = true;
  static lg first_pass = true;
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] double convfac = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  std::string cmessage;
  [[maybe_unused]] int errcode = uninit_value<int>();
  throw std::runtime_error("asad_chemical_diagnostics: lines 1515-1706 not ported (not run in the BOMEX reference)");
}

// asad_psc_diagnostic (asad_chem_flux_diags.f90 lines 2146-2280)
void asad_psc_diagnostic(int row_length, int rows, int model_levels, int chunk_size, double* fpsc1_full_p, double* fpsc2_full_p, int ix, int jy, int klevel, int& ierr) {
  V1<double> fpsc1_full{fpsc1_full_p, 1};
  V1<double> fpsc2_full{fpsc2_full_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ASAD_PSC_DIAGNOSTIC";
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  std::string cmessage;
  [[maybe_unused]] int errcode = uninit_value<int>();
  throw std::runtime_error("asad_psc_diagnostic: lines 2175-2279 not ported (not run in the BOMEX reference)");
}

// asad_lightning_diagnostics (asad_chem_flux_diags.f90 lines 2354-2400)
void asad_lightning_diagnostics(int row_length, int rows, std::string which_diagnostic, double* diagnostic_field_p, int& ierr) {
  V2<double> diagnostic_field{diagnostic_field_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ASAD_LIGHTNING_DIAGNOSTICS";
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  throw std::runtime_error("asad_lightning_diagnostics: lines 2374-2399 not ported (not run in the BOMEX reference)");
}

}  // namespace lfric::physics::uk
