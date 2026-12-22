// The energy correction (encorr_usage 'diag' or 'apply'): ports of sum_fluxes_alg, compute_total_mass_alg and
// compute_total_energy_alg (integral_method 'fd'), update_energy_correction_alg, and the pieces of gungho_step_mod,
// gungho_init_fields_mod and slow_physics_alg that call them (energy_correction.cpp).
//
// The model's column energy is summed each step (compute_total_energy_alg), and every reset_hours hours it is compared
// with the previous total plus the net energy the surface, the radiation at the top and bottom of the atmosphere and the
// precipitation put into the model since then (the fluxes summed each step into accumulated_fluxes by sum_fluxes_alg).
// The difference, spread over the dry air's heat capacity and the reset period, is the temperature_correction_rate:
// 'apply' has slow_physics heat the model by dt times it each step (dtheta = dt rate / exner) until the next update.
#pragma once

#include "applications/gungho_model/gungho_model.hpp"

namespace gungho_model {

struct EnergyCorrection {
  lfric::r_def total_dry_mass = 0.0, total_energy = 0.0, total_energy_previous = 0.0;
  lfric::r_def temperature_correction_rate = 0.0;  // K/s (temp_corr_io_value)
  lfric::Field accumulated_fluxes;                 // the energy flux summed over the steps since the last update (W/m2 s), 2D
};

// get_da_msl_proj: the area of the top face of each column, projected to mean sea level (2D). Needs the physics' face areas.
lfric::Field get_da_msl_proj(Model& model);

// gungho_init_fields: the total mass and the energy at the start (total_energy_previous), the fluxes cleared, no correction.
void energy_correction_initialise(Model& model);
// gungho_step, after the time step: sum_fluxes_alg, and every reset_hours hours the update.
void energy_correction_step(Model& model);

}  // namespace gungho_model
