// The vorticity and potential vorticity of the diagnostics driver (diagnostics_calc_mod: write_vorticity_diagnostic, write_pv_diagnostic).
#pragma once

#include <array>

#include "applications/gungho_model/gungho_model.hpp"

namespace gungho_model {

// vorticity_diagnostic_alg and project_output: the eastward, northward and upward components, at the centre of the cells, of the curl of the wind
// (x, y and z on a plane), in W3. The lowest order only.
std::array<lfric::Field, 3> projected_vorticity(Model& model, const lfric::Field& u);

// compute_pv_alg: Ertel's potential vorticity in W3
lfric::Field potential_vorticity(Model& model, const lfric::Field& u, const lfric::Field& theta, const lfric::Field& rho);

}  // namespace gungho_model
