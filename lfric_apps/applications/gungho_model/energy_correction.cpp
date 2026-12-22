// The energy correction: see energy_correction.hpp.
#include "applications/gungho_model/energy_correction.hpp"

#include <Kokkos_Core.hpp>
#include <cmath>
#include <stdexcept>
#include <string>

#include "applications/gungho_model/atm_physics.hpp"
#include "applications/gungho_model/energy_correction_kernels.hpp"
#include "applications/gungho_model/physics.hpp"
#include "applications/gungho_model/smagorinsky_kernels.hpp"
#include "support/fortran_format.hpp"
#include "infrastructure/invoke.hpp"
#include "infrastructure/log.hpp"
#include "components/science/builtins.hpp"

namespace gungho_model {

using namespace lfric;

namespace {

// driver_water_constants_mod
constexpr r_def latent_heat_h2o_condensation = 2.501e6, latent_heat_h2o_fusion = 0.334e6;
constexpr r_def pi = 3.14159265358979323846264338327950288;

std::shared_ptr<const FunctionSpace> twod_w3(Model& model) {
  return model.spaces.get_fs(model.meshes.twod, model.k_h, model.k_v, FsKind::W3);
}

}  // namespace

// get_da_msl_proj: the area of the top face of each column, projected to mean sea level.
Field get_da_msl_proj(Model& model) {
  Field da(twod_w3(model), "dA_msl_proj");
  builtins::setval_c(da, 0.0);
  psy::invoke(encorr::calc_da_msl_proj_kernel{}, model.physics->da_at_w2, da, model.settings.planet_radius,
              model.config.extrusion.domain_height, model.meshes.prime->is_spherical());
  return da;
}

namespace {

// sum_X
r_def sum_x(const Field& f) {
  const Field ones(f.fs_ptr(), "ones");
  builtins::setval_c(ones, 1.0);
  return builtins::X_innerproduct_Y(f, ones);
}

// compute_total_mass_alg, integral_method 'fd': the column integrals of the dry density times each column's area.
r_def compute_total_mass(Model& model) {
  const Field da = get_da_msl_proj(model);
  const Field tot_col_mass(twod_w3(model), "tot_col_mass");
  builtins::setval_c(tot_col_mass, 0.0);
  psy::invoke(encorr::compute_column_integral_kernel{}, model.rho, model.height_w3, model.height_wth, tot_col_mass,
              model.settings.planet_radius);
  builtins::inc_X_times_Y(tot_col_mass, da);
  return sum_x(tot_col_mass);
}

// compute_total_energy_alg, integral_method 'fd': kinetic (from the winds at cell centres), geopotential and internal
// energy, less the latent heat of the liquid and ice water, times the density, integrated over the atmosphere.
r_def compute_total_energy(Model& model) {
  const Settings& s = model.settings;
  const PhysicsFields& f = *model.physics;
  const r_def cv = s.cp - s.rd;
  const r_def Lc = latent_heat_h2o_condensation, Lcf = latent_heat_h2o_condensation + latent_heat_h2o_fusion;
  const auto w3 = model.fs(FsKind::W3), wt = model.fs(FsKind::Wtheta);
  const Field& geopotential = get_geopotential(model);
  // theta_in_w3 (map_physics_scalars of the theta of the end of the step)
  const Field theta_in_w3(w3, "theta_in_w3");
  psy::invoke(smag::sample_wtheta_to_w3_kernel{}, theta_in_w3, model.theta);
  const Field energy_field(w3, "energy_field"), energy_term(w3, "energy_term"), mr_w3(w3, "mr_w3");
  const Field mr_sum(wt, "mr_sum");
  const Field da = get_da_msl_proj(model);
  const Field tot_col_energy(twod_w3(model), "tot_col_energy");

  builtins::setval_c(energy_field, 0.0);
  builtins::setval_X(energy_term, f.u_in_w3);
  builtins::inc_X_powint_n(energy_term, 2);
  builtins::inc_X_plus_bY(energy_field, 0.5, energy_term);
  builtins::setval_X(energy_term, f.v_in_w3);
  builtins::inc_X_powint_n(energy_term, 2);
  builtins::inc_X_plus_bY(energy_field, 0.5, energy_term);
  builtins::setval_X(energy_term, f.w_in_w3);
  builtins::inc_X_powint_n(energy_term, 2);
  builtins::inc_X_plus_bY(energy_field, 0.5, energy_term);  // kinetic
  builtins::inc_X_plus_Y(energy_field, geopotential);       // geopotential
  builtins::X_times_Y(energy_term, theta_in_w3, model.exner);
  builtins::inc_X_plus_bY(energy_field, cv, energy_term);   // dry internal
  builtins::setval_X(mr_sum, model.mr[imr_cl]);
  builtins::inc_X_plus_Y(mr_sum, model.mr[imr_r]);          // liquid m.r.

  psy::invoke(smag::sample_wtheta_to_w3_kernel{}, mr_w3, mr_sum);

  builtins::inc_X_minus_bY(energy_field, Lc, mr_w3);        // liquid water energy
  builtins::setval_X(mr_sum, model.mr[imr_ci]);
  builtins::inc_X_plus_Y(mr_sum, model.mr[imr_s]);          // ice mixing ratio

  psy::invoke(smag::sample_wtheta_to_w3_kernel{}, mr_w3, mr_sum);

  // Ice water energy, density factor, global integral
  builtins::inc_X_minus_bY(energy_field, Lcf, mr_w3);
  builtins::inc_X_times_Y(energy_field, model.rho);
  builtins::setval_c(tot_col_energy, 0.0);
  psy::invoke(encorr::compute_column_integral_kernel{}, energy_field, model.height_w3, model.height_wth, tot_col_energy,
              s.planet_radius);
  builtins::inc_X_times_Y(tot_col_energy, da);
  return sum_x(tot_col_energy);
}

// update_energy_correction_alg
void update_energy_correction(Model& model, const r_def dt) {
  EnergyCorrection& e = *model.encorr;
  const Settings& s = model.settings;
  const r_def cv = s.cp - s.rd;
  const r_def area = 4.0 * pi * (s.planet_radius * s.planet_radius);
  const r_def correction_period = s.physics.encorr_reset_hours * 3600.0;
  const Field da = get_da_msl_proj(model);
  builtins::inc_aX_times_Y(dt, e.accumulated_fluxes, da);
  const r_def net_energy_source = sum_x(e.accumulated_fluxes);
  r_def energy_corr_previous;
  if (s.physics.encorr_usage == "diag")
    energy_corr_previous = 0.0;
  else
    energy_corr_previous = cv * e.total_dry_mass * e.temperature_correction_rate * correction_period;
  const r_def energy_change = e.total_energy - e.total_energy_previous;
  const r_def energy_discrepancy = energy_change - (net_energy_source + energy_corr_previous);
  const r_def surf_heat = energy_discrepancy / (correction_period * area);
  e.temperature_correction_rate = -energy_discrepancy / (cv * e.total_dry_mass * correction_period);
  log_event("total_dry_mass = " + fortran_e(e.total_dry_mass, 30, 22), LogLevel::Debug);
  log_event("energy_discrepancy = " + fortran_e(energy_discrepancy, 30, 22), LogLevel::Debug);
  log_event("total_energy = " + fortran_e(e.total_energy, 30, 22), LogLevel::Debug);
  log_event("net_energy_source = " + fortran_e(net_energy_source, 30, 22), LogLevel::Debug);
  log_event("surf_heat = " + fortran_e(surf_heat, 30, 22));
  builtins::setval_c(e.accumulated_fluxes, 0.0);
  e.total_energy_previous = e.total_energy;
}

}  // namespace

void energy_correction_initialise(Model& model) {
  const Settings& s = model.settings;
  if (s.moisture_formulation == "dry") throw std::runtime_error("gungho_model port: the energy correction is ported for moist models only");
  if (!model.meshes.prime->is_spherical())
    throw std::runtime_error("gungho_model port: Energy correction valid for spherical geometry only.");
  model.encorr = std::make_shared<EnergyCorrection>();
  EnergyCorrection& e = *model.encorr;
  e.accumulated_fluxes = Field(twod_w3(model), "accumulated_fluxes");
  e.total_dry_mass = compute_total_mass(model);
  e.total_energy_previous = compute_total_energy(model);
  builtins::setval_c(e.accumulated_fluxes, 0.0);
  e.temperature_correction_rate = 0.0;
}

void energy_correction_step(Model& model) {
  EnergyCorrection& e = *model.encorr;
  const Settings& s = model.settings;
  const r_def dt = s.dt;
  model.atm->sum_fluxes(e.accumulated_fluxes);
  if (std::lround(dt * model.timestep) % (3600L * s.physics.encorr_reset_hours) == 0) {
    e.total_dry_mass = compute_total_mass(model);
    e.total_energy = compute_total_energy(model);
    update_energy_correction(model, dt);
  }
}

}  // namespace gungho_model
