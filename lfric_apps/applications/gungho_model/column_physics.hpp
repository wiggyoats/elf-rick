// Physics pieces of the Met Office single-column tests (column_physics.cpp).
#pragma once

#include "applications/gungho_model/gungho_model.hpp"

namespace gungho_model {

// galerkin_projection_algorithm (lowest order, planar): a W3 or Wtheta field
// from a scalar field in another space, and the three Cartesian components
// in W3 of a W2 field.
void galerkin_project_scalar(Model& model, const lfric::Field& out, const lfric::Field& in);
void galerkin_project_wind(Model& model, const lfric::Field& u1, const lfric::Field& u2, const lfric::Field& u3,
                           const lfric::Field& wind);
// set_wind (sample_physics_winds = .false.): u in W2 from its components.
void set_wind(Model& model, const lfric::Field& u, const lfric::Field& u_lon, const lfric::Field& u_lat,
              const lfric::Field& u_up);

// The profile forcings of external_forcing_alg; time_now = step * dt.
void temp_tend_profile(Model& model, const lfric::Field& dtheta, const lfric::Field& exner_in_wth, lfric::r_def time_now);
void vapour_forcing_profile(Model& model, const lfric::Field& dmv_forcing, lfric::r_def time_now);
void wind_forcing_profile(Model& model, const lfric::Field& du, lfric::r_def time_now);
void geostrophic_forcing(Model& model, const lfric::Field& du, lfric::r_def time_now);
// The relaxation schemes (theta_relax_alg, vapour_relax_alg, wind_relax_alg).
void theta_relax(Model& model, const lfric::Field& dtheta_forcing, const lfric::Field& theta, lfric::r_def time_now);
void vapour_relax(Model& model, const lfric::Field& dmv_forcing, const lfric::Field& mr_v, lfric::r_def time_now);
void wind_relax(Model& model, const lfric::Field& du_forcing, const lfric::Field& u, lfric::r_def time_now);
// sample_init_u_alg: the 'pw_linear' initial wind.
// vertadvect_forcing_alg: the increments of the large-scale vertical advection of the horizontal means of theta, the
// vapour and the liquid (added to dtheta_forcing, dmv_forcing and dmcl_forcing) and of the winds (added to du_forcing).
void vertadvect_forcing(Model& model, const lfric::Field& dtheta_forcing, const lfric::Field& dmv_forcing,
                        const lfric::Field& dmcl_forcing, const lfric::Field& du_forcing, const lfric::Field& theta,
                        const lfric::Field& mr_v, const lfric::Field& mr_cl, const lfric::Field& u_in_w3,
                        const lfric::Field& v_in_w3, lfric::r_def time_now);
void sample_init_u(Model& model);

}  // namespace gungho_model
