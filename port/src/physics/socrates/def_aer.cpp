// def_aer (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/def_aer.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_dimen.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

// deallocate_aer_prsc (def_aer.f90 lines 188-201)
void deallocate_aer_prsc(straer& aer) {
  if (aer.phase_fnc_prsc.allocated()) aer.phase_fnc_prsc.deallocate();
  if (aer.scattering_prsc.allocated()) aer.scattering_prsc.deallocate();
  if (aer.absorption_prsc.allocated()) aer.absorption_prsc.deallocate();
  if (aer.pressure_prsc.allocated()) aer.pressure_prsc.deallocate();
  if (aer.n_opt_level_prsc.allocated()) aer.n_opt_level_prsc.deallocate();
  if (aer.n_opt_level_prsc.allocated()) aer.n_opt_level_prsc.deallocate();
}

// deallocate_aer (def_aer.f90 lines 171-186)
void deallocate_aer(straer& aer) {
  if (aer.mode_asymmetry.allocated()) aer.mode_asymmetry.deallocate();
  if (aer.mode_scattering.allocated()) aer.mode_scattering.deallocate();
  if (aer.mode_absorption.allocated()) aer.mode_absorption.deallocate();
  if (aer.mode_mix_ratio.allocated()) aer.mode_mix_ratio.deallocate();
  if (aer.mean_rel_humidity.allocated()) aer.mean_rel_humidity.deallocate();
  if (aer.mix_ratio.allocated()) aer.mix_ratio.deallocate();
  if (aer.mr_source.allocated()) aer.mr_source.deallocate();
  if (aer.mr_type_index.allocated()) aer.mr_type_index.deallocate();
}

// allocate_aer (def_aer.f90 lines 77-126)
void allocate_aer(straer& aer, strdim& dimen, strspecdata& sp) {
  if ((!aer.mr_type_index.allocated())) aer.mr_type_index.allocate(1, sp.dim.nd_aerosol_mr);
  if ((!aer.mr_source.allocated())) aer.mr_source.allocate(1, sp.dim.nd_aerosol_mr);
  if ((!aer.mix_ratio.allocated())) aer.mix_ratio.allocate(1, dimen.nd_profile, 1, dimen.nd_layer, 1, sp.dim.nd_aerosol_mr);
  if ((!aer.mean_rel_humidity.allocated())) aer.mean_rel_humidity.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
  if ((!aer.mode_mix_ratio.allocated())) aer.mode_mix_ratio.allocate(1, dimen.nd_profile, 1, dimen.nd_layer, 1, dimen.nd_aerosol_mode);
  if ((!aer.mode_absorption.allocated())) aer.mode_absorption.allocate(1, dimen.nd_profile, 1, dimen.nd_layer, 1, dimen.nd_aerosol_mode, 1, sp.dim.nd_band);
  if ((!aer.mode_scattering.allocated())) aer.mode_scattering.allocate(1, dimen.nd_profile, 1, dimen.nd_layer, 1, dimen.nd_aerosol_mode, 1, sp.dim.nd_band);
  if ((!aer.mode_asymmetry.allocated())) aer.mode_asymmetry.allocate(1, dimen.nd_profile, 1, dimen.nd_layer, 1, dimen.nd_aerosol_mode, 1, sp.dim.nd_band);
}

// allocate_aer_prsc (def_aer.f90 lines 128-169)
void allocate_aer_prsc(straer& aer, strdim& dimen, strspecdata& sp) {
  if ((!aer.n_opt_level_prsc.allocated())) aer.n_opt_level_prsc.allocate(1, sp.dim.nd_aerosol_species);
  if ((!aer.n_phase_term_prsc.allocated())) aer.n_phase_term_prsc.allocate(1, sp.dim.nd_aerosol_species);
  if ((!aer.pressure_prsc.allocated())) aer.pressure_prsc.allocate(1, dimen.nd_profile_aerosol_prsc, 1, dimen.nd_opt_level_cloud_prsc, 1, sp.dim.nd_aerosol_species);
  if ((!aer.absorption_prsc.allocated())) aer.absorption_prsc.allocate(1, dimen.nd_profile_aerosol_prsc, 1, dimen.nd_opt_level_aerosol_prsc, 1, sp.dim.nd_aerosol_species, 1, sp.dim.nd_band);
  if ((!aer.scattering_prsc.allocated())) aer.scattering_prsc.allocate(1, dimen.nd_profile_aerosol_prsc, 1, dimen.nd_opt_level_aerosol_prsc, 1, sp.dim.nd_aerosol_species, 1, sp.dim.nd_band);
  if ((!aer.phase_fnc_prsc.allocated())) aer.phase_fnc_prsc.allocate(1, dimen.nd_profile_aerosol_prsc, 1, dimen.nd_opt_level_aerosol_prsc, 1, dimen.nd_phf_term_aerosol_prsc, 1, sp.dim.nd_aerosol_species, 1, sp.dim.nd_band);
}

}  // namespace lfric::physics
