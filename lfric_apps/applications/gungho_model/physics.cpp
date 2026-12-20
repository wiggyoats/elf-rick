// Ports of LFRic's generic physics path in gungho_model (see physics.hpp).
#include "applications/gungho_model/lam.hpp"
#include "applications/gungho_model/checkpoint.hpp"
#include "applications/gungho_model/physics.hpp"
#include "applications/gungho_model/atm_physics.hpp"
#include "applications/gungho_model/column_physics.hpp"
#include "applications/gungho_model/smagorinsky.hpp"

#include <Kokkos_Core.hpp>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>

#include "applications/gungho_model/ffsl.hpp"
#include "applications/gungho_model/physics_kernels.hpp"
#include "applications/gungho_model/sample_w3_to_wtheta_kernel.hpp"
#include "applications/gungho_model/semi_implicit.hpp"
#include "infrastructure/constants.hpp"
#include "support/fortran_format.hpp"
#include "infrastructure/invoke.hpp"
#include "infrastructure/log.hpp"
#include "components/science/builtins.hpp"
#include "components/science/coordinates.hpp"
#include "science/gungho/idealised.hpp"
#include "components/science/kernels.hpp"
#include "components/science/mass_matrix_solver.hpp"
#include "components/science/operators.hpp"

namespace gungho_model {

using namespace lfric;

namespace {


PhysicsFields& fields(Model& model) {
  if (!model.physics) throw std::runtime_error("gungho_model port: physics fields are not initialised");
  return *model.physics;
}

// enforce_lower_bound_kernel: field = max(field, bound).
void enforce_lower_bound(const Field& f, const r_def lower_bound) {
  psy::invoke(phys::enforce_lower_bound_kernel{}, f, lower_bound);
}

}  // namespace

// sample_w3_to_wtheta_code (64-bit): linear interpolation in height, and
// in log space at the top when both values are positive.
void sample_w3_to_wtheta(Model& model, const Field& field_wt, const Field& field_w3) {
  psy::invoke(sci_k::sample_w3_to_wtheta_kernel<>{}, field_wt, field_w3, model.height_wth, model.height_w3);
}

namespace {

// map_physics_winds with sample_physics_winds (native coordinates, lowest
// order, on the sphere): the zonal, meridional and radial wind at cell centres.
void map_physics_winds(Model& model, const Field& u1, const Field& u2, const Field& u3, const Field& wind) {
  const Coordinates& c = model.coordinates;
  const bool planar = !wind.fs().mesh().is_spherical();
  if ((c.transform.xyz && !planar) || c.transform.to_stretch)
    throw std::runtime_error("gungho_model port: map_physics_winds is ported for native coordinates only");
  const std::array<Field, 3> wind_map = {Field(u1.fs_ptr(), "wind_map"), Field(u1.fs_ptr(), "wind_map"),
                                         Field(u1.fs_ptr(), "wind_map")};
  for (const Field& f : wind_map) builtins::setval_c(f, 0.0);
  dg_convert_hdiv_native(model, wind_map, wind);
  if (planar) {  // the Cartesian components are the physics winds
    builtins::setval_X(u1, wind_map[0]);
    builtins::setval_X(u2, wind_map[1]);
    builtins::setval_X(u3, wind_map[2]);
    return;
  }

  // nodal_xyz_coordinates at the W3 node (cells to the last edge cell).
  const std::array<Field, 3> xyz = {Field(u1.fs_ptr(), "physical_chi"), Field(u1.fs_ptr(), "physical_chi"),
                                    Field(u1.fs_ptr(), "physical_chi")};
  psy::invoke(phys::nodal_xyz_coordinates_kernel{c.transform}, xyz, c.chi, c.panel_id);
  psy::invoke(phys::convert_cart2sphere_vector_kernel{}, wind_map, xyz);
  builtins::setval_X(u1, wind_map[0]);
  builtins::setval_X(u2, wind_map[1]);
  builtins::setval_X(u3, wind_map[2]);
}


// get_rmultiplicity_fv for W2: one over the number of cells sharing each face.
Field compute_w2_rmultiplicity(Model& model) {
  const auto fs = model.fs(FsKind::W2);
  const Field mult(fs, "multiplicity"), ones(fs, "ones"), r(fs, "rmultiplicity");
  builtins::setval_c(mult, 0.0);
  builtins::setval_c(ones, 1.0);
  psy::invoke(kernels::multiplicity_kernel{}, mult);
  builtins::X_divideby_Y(r, ones, mult);
  return r;
}

enum class ThetaForcing { HeldSuarez, EarthLike, TidallyLockedEarth, ShallowHotJupiter, DeepHotJupiter };

// Ports of held_suarez_fv_code, earth_like_code, tidally_locked_earth_code and
// shallow_hot_jupiter_code (cells to the last edge cell): Newtonian relaxation
// of theta towards an equilibrium profile, evaluated at the longitude and
// latitude of the column's centre.
void theta_forcing(Model& model, const Field& dtheta, const r_def dt, const ThetaForcing kind) {
  const Settings& s = model.settings;
  const Coordinates& c = model.coordinates;
  if (c.transform.xyz || c.transform.to_stretch)
    throw std::runtime_error("gungho_model port: theta forcing is ported for native coordinates only");
  const Field& exner = fields(model).exner_in_wth;
  const r_def kappa = s.kappa, scaling = s.gw.scaling_factor;
  switch (kind) {
    case ThetaForcing::HeldSuarez:
      psy::invoke(phys::held_suarez_fv_kernel{c.transform, scaling}, dtheta, model.theta, exner, c.chi, c.panel_id,
                  kappa, dt);
      break;
    case ThetaForcing::TidallyLockedEarth:
      psy::invoke(phys::tidally_locked_earth_kernel{c.transform, scaling}, dtheta, model.theta, exner, c.chi,
                  c.panel_id, kappa, dt);
      break;
    case ThetaForcing::EarthLike:
      psy::invoke(phys::earth_like_kernel{c.transform}, dtheta, model.theta, exner, model.height_wth, c.chi,
                  c.panel_id, kappa, dt);
      break;
    case ThetaForcing::ShallowHotJupiter:
      psy::invoke(phys::shallow_hot_jupiter_kernel{c.transform, s.omega}, dtheta, model.theta, exner,
                  model.height_wth, c.chi, c.panel_id, kappa, dt);
      break;
    case ThetaForcing::DeepHotJupiter:
      psy::invoke(phys::deep_hot_jupiter_kernel{c.transform, kappa, s.p_zero}, dtheta, model.theta, exner,
                  model.height_wth, c.chi, c.panel_id, dt);
      break;
  }
}

// Port of held_suarez_fv_wind_code (cells to the first halo row) followed by
// du = du * dA: Rayleigh friction on the horizontal wind below sigma_b.
void held_suarez_wind(Model& model, const Field& du, const r_def dt) {
  const Settings& s = model.settings;
  PhysicsFields& f = fields(model);
  builtins::setval_c(du, 0.0);
  psy::invoke(phys::held_suarez_fv_wind_kernel{s.gw.scaling_factor}, du, f.u_physics, f.w2_rmultiplicity, model.exner,
              f.exner_in_wth, s.kappa, dt);
  builtins::inc_X_times_Y(du, f.da_at_w2);
}

// Port of moisture_conservation_alg: the dry mass (compute_total_mass_alg, finite-element method: the sum of M3 rho)
// and the mass of each water species and of all of them, rho_d m_X on the shifted mesh (the density mapped there by
// obtain_shifted_rho, the mixing ratios viewed on the shifted W3 as they share its dof numbering). A dry model has
// no water: exactly zero.
}  // namespace

void moisture_conservation(Model& model, const Field& rho, const std::array<Field, nummr>& mr, const std::string& stage) {
  const Field mass(rho.fs_ptr(), "mass"), ones(rho.fs_ptr(), "ones");
  ops::dg_matrix_vector(mass, rho, model.constants->mass_matrix(FsKind::W3));
  builtins::setval_c(ones, 1.0);
  const r_def total_dry = builtins::X_innerproduct_Y(mass, ones);  // sum_X
  const bool moist = model.settings.moisture_formulation != "dry";
  r_def water[nummr] = {}, total_water_sum = 0.0;
  if (moist) {
    const auto sh_w3 = mesh_fs(model, 1, FsKind::W3);
    const Operator& mm_sh = model.shifted->constants->mass_matrix(FsKind::W3);
    const Field sh_mass(sh_w3, "mass_shifted"), sh_ones(sh_w3, "ones_shifted");
    builtins::setval_c(sh_ones, 1.0);
    const auto total_mass = [&](const Field& f) {
      ops::dg_matrix_vector(sh_mass, f, mm_sh);
      return builtins::X_innerproduct_Y(sh_mass, sh_ones);
    };
    const Field total_water(mr[0].fs_ptr(), "total_water");
    builtins::setval_c(total_water, 0.0);
    const Field rho_d_shifted = obtain_shifted_rho(model, rho);
    const Field rho_x_shifted(sh_w3, "rho_X_shifted");
    for (int i = 0; i < nummr; ++i) {
      builtins::inc_X_plus_Y(total_water, mr[i]);
      builtins::X_times_Y(rho_x_shifted, mr[i].viewed_on(sh_w3), rho_d_shifted);
      water[i] = total_mass(rho_x_shifted);
    }
    builtins::X_times_Y(rho_x_shifted, total_water.viewed_on(sh_w3), rho_d_shifted);
    total_water_sum = total_mass(rho_x_shifted);
  }
  log_event("Conservation: dry mass, " + stage + fortran_e(total_dry, 32, 12));
  for (int i = 1; i <= nummr; ++i) {
    char idx[8];
    std::snprintf(idx, sizeof idx, "%3d", i);
    log_event("Conservation: mass of water species" + std::string(idx) + ", " + stage + fortran_e(water[i - 1], 32, 12));
  }
  log_event("Conservation: total water, " + stage + fortran_e(total_water_sum, 32, 12));
}

namespace {

void require(const bool ok, const std::string& what) {
  if (!ok) throw std::runtime_error("gungho_model port: physics option not ported: " + what);
}

}  // namespace

// get_rmultiplicity_fv for W2 (physics.hpp).
Field w2_rmultiplicity_fv(Model& model) { return compute_w2_rmultiplicity(model); }

// get_dA_at_w2 (calc_dA_at_w2_kernel): the area of each face, dj times the
// length of the face normal in reference coordinates. The kernel increments
// the face's dof in every cell to the first halo row, so a shared face keeps
// the value of the later cell (in reference order, as in the Fortran).
Field compute_da_at_w2(Model& model) { return compute_da_at_w2(model.coordinates, model.fs(FsKind::W2)); }
Field compute_da_at_w2(const Coordinates& c, const std::shared_ptr<const FunctionSpace>& w2) {
  const Field da(w2, "dA_at_w2");
  builtins::setval_c(da, 0.0);
  psy::invoke(kernels::calc_dA_at_w2_kernel{c.transform}, da, c.chi, c.panel_id);
  return da;
}

void initialise_physics(Model& model) {
  const Settings& s = model.settings;
  const Settings::Physics& p = s.physics;
  require(p.unported.empty(), p.unported);
  require(p.cloud == "none" || p.cloud == "evap_condense" || (p.cloud == "um" && p.um_physics), "cloud='" + p.cloud + "'");
  require(p.cloud != "evap_condense" || p.evap_condense_placement == "fast",
          "evap_condense_placement='" + p.evap_condense_placement + "'");
  require(p.cloud != "evap_condense" || s.moisture_formulation != "dry", "evap_condense with dry dynamics");
  require(p.sample_physics_scalars || !s.smagorinsky.on, "sample_physics_scalars=.false. with Smagorinsky mixing");

  model.physics = std::make_shared<PhysicsFields>();
  PhysicsFields& f = *model.physics;
  f.exner_in_wth = Field(model.fs(FsKind::Wtheta), "exner_in_wth");
  f.theta_star = Field(model.fs(FsKind::Wtheta), "theta_star");
  f.u_star = Field(model.fs(FsKind::W2), "u_star");
  f.u_in_w3 = Field(model.fs(FsKind::W3), "u_in_w3");
  f.v_in_w3 = Field(model.fs(FsKind::W3), "v_in_w3");
  f.w_in_w3 = Field(model.fs(FsKind::W3), "w_in_w3");
  f.u_in_w2h = Field(model.fs(FsKind::W2H), "u_in_w2h");
  f.v_in_w2h = Field(model.fs(FsKind::W2H), "v_in_w2h");
  f.w_in_wth = Field(model.fs(FsKind::Wtheta), "w_in_wth");
  f.u_physics = Field(model.fs(FsKind::W2), "u_physics");
  builtins::setval_c(f.u_physics, 0.0);
  f.da_at_w2 = compute_da_at_w2(model);
  f.w2_rmultiplicity = compute_w2_rmultiplicity(model);
  if (s.smagorinsky.on) {
    f.rho_in_wth = Field(model.fs(FsKind::Wtheta), "rho_in_wth");
    f.shear = Field(model.fs(FsKind::Wtheta), "shear");
    f.visc_h = Field(model.fs(FsKind::Wtheta), "visc_h");
    f.visc_m = Field(model.fs(FsKind::Wtheta), "visc_m");
    for (const Field* g : {&f.rho_in_wth, &f.shear, &f.visc_h, &f.visc_m}) builtins::setval_c(*g, 0.0);
  }
  for (const Field* g : {&f.exner_in_wth, &f.theta_star, &f.u_star, &f.u_in_w3, &f.v_in_w3, &f.w_in_w3,
                         &f.u_in_w2h, &f.v_in_w2h, &f.w_in_wth})
    builtins::setval_c(*g, 0.0);

  if (p.zero_w2v_wind && !model.config.io.checkpoint_read) {  // (a restart keeps the checkpoint wind)
    // set_any_dof_alg(u, T, 0): the top face of every cell (cells to the
    // first halo row).
    psy::invoke(phys::set_any_dof_kernel{}, model.u, 6, 0.0);
  }
  if (p.um_physics) {
    model.atm = std::make_shared<AtmPhysics>(model, model.config_path);
    model.atm->initialise();
    // gungho_init_fields' checkpoint branch: the physics fields from the checkpoint, over the defaults
    if (model.config.io.checkpoint_read) {
      read_checkpoint_physics(model);
      model.atm->restart_ancillaries();
    }
  }
  map_physics_fields(model);
}

void map_physics_fields(Model& model) {
  PhysicsFields& f = fields(model);
  // theta_in_w3, rho_in_wth and the wet densities are not used by any
  // ported scheme, so only exner_in_wth is mapped.
  const Settings::Physics& p = model.settings.physics;
  if (p.sample_physics_scalars) {
    if (model.settings.smagorinsky.on) sample_w3_to_wtheta(model, f.rho_in_wth, model.rho);
    sample_w3_to_wtheta(model, f.exner_in_wth, model.exner);
  } else {
    galerkin_project_scalar(model, f.exner_in_wth, model.exner);
  }
  if (p.sample_physics_winds)
    map_physics_winds(model, f.u_in_w3, f.v_in_w3, f.w_in_w3, model.u);
  else
    galerkin_project_wind(model, f.u_in_w3, f.v_in_w3, f.w_in_w3, model.u);
  split_wind(model, f.u_in_w2h, f.v_in_w2h, f.w_in_wth, model.u);
  builtins::X_divideby_Y(f.u_physics, model.u, f.da_at_w2);
  print_field_stats(model, f.u_in_w3, "u_in_w3", LogLevel::Info, -150.0, 150.0);
  print_field_stats(model, f.v_in_w3, "v_in_w3", LogLevel::Info, -100.0, 100.0);
  print_field_stats(model, f.w_in_wth, "w_in_wth", LogLevel::Info, -10.0, 10.0);
  if (model.settings.smagorinsky.on) {
    log_event("Calculate 3D shear", LogLevel::Debug);
    smagorinsky_shear(model, f.shear, f.u_physics);
  }
  if (model.atm) model.atm->map_physics_fields();
}

namespace {
// The outer iteration fast_physics is on: the stepper calls it once per outer iteration, after one slow_physics a step.
int fast_physics_outer = 0;
}  // namespace

void slow_physics(Model& model, const Field& du, const Field& dtheta, const std::array<Field, nummr>& mr) {
  const Settings::Physics& p = model.settings.physics;
  fast_physics_outer = 0;
  if (p.write_conservation_diag) moisture_conservation(model, model.rho, mr, "Before slow");
  builtins::setval_c(dtheta, 0.0);
  builtins::setval_c(du, 0.0);
  if (p.um_physics) {
    model.atm->slow_physics(du, dtheta, mr);
  } else if (p.external_forcing) {
    const r_def time_now = static_cast<r_def>(model.timestep) * model.settings.dt;
    // Relaxation (and the profile forcings) collect their increments in
    // dtheta_forcing and dmv_forcing, which start at zero.
    const Field dtheta_relax_forcing(dtheta.fs_ptr(), "dtheta_forcing");
    if (p.theta_relaxation) builtins::setval_c(dtheta_relax_forcing, 0.0);
    if (p.theta_forcing == "temp_tend") {
      const Field dtheta_forcing(dtheta.fs_ptr(), "dtheta_forcing");
      builtins::setval_c(dtheta_forcing, 0.0);
      temp_tend_profile(model, dtheta_forcing, fields(model).exner_in_wth, time_now);
      builtins::inc_X_plus_Y(dtheta, dtheta_forcing);
    } else if (p.theta_forcing != "none") {
      ThetaForcing kind = ThetaForcing::HeldSuarez;
      if (p.theta_forcing == "held_suarez") {
        log_event("slow_physics: Running Held-Suarez theta forcing");
      } else if (p.theta_forcing == "earth_like") {
        log_event("slow_physics: Running Earth-Like theta forcing");
        kind = ThetaForcing::EarthLike;
      } else if (p.theta_forcing == "tidally_locked_earth") {
        log_event("slow_physics: Running TLE theta forcing");
        kind = ThetaForcing::TidallyLockedEarth;
      } else if (p.theta_forcing == "shallow_hot_jupiter") {
        log_event("slow_physics: Running shallow hot Jupiter theta forcing");
        kind = ThetaForcing::ShallowHotJupiter;
      } else {
        log_event("slow_physics: Running deep hot Jupiter theta forcing");
        kind = ThetaForcing::DeepHotJupiter;
      }
      const Field dtheta_forcing(dtheta.fs_ptr(), "dtheta_forcing");
      builtins::setval_c(dtheta_forcing, 0.0);
      theta_forcing(model, dtheta_forcing, model.settings.dt, kind);
      builtins::inc_X_plus_Y(dtheta, dtheta_forcing);
    }
    if (p.theta_relaxation) {
      if (p.theta_forcing != "none")
        throw std::runtime_error("gungho_model port: theta relaxation with a theta forcing is not ported");
      theta_relax(model, dtheta_relax_forcing, model.theta, time_now);
      builtins::inc_X_plus_Y(dtheta, dtheta_relax_forcing);
    }
    // The wind increments of external_forcing_alg: each scheme that runs
    // writes du_forcing (the geostrophic forcing overwrites it, as in LFRic).
    const Field du_forcing(du.fs_ptr(), "du_forcing");
    bool wind_forcing_done = false;
    if (p.wind_forcing == "held_suarez") {
      log_event("slow_physics: Running Held-Suarez wind forcing");
      held_suarez_wind(model, du_forcing, model.settings.dt);
      wind_forcing_done = true;
    } else if (p.wind_forcing == "profile") {
      wind_forcing_profile(model, du_forcing, time_now);
      wind_forcing_done = true;
    }
    if (p.wind_relaxation) {
      if (!wind_forcing_done) builtins::setval_c(du_forcing, 0.0);
      wind_relax(model, du_forcing, model.u, time_now);
      wind_forcing_done = true;
    }
    if (p.geostrophic_forcing) {
      if (!wind_forcing_done) builtins::setval_c(du_forcing, 0.0);
      geostrophic_forcing(model, du_forcing, time_now);
      wind_forcing_done = true;
    }
    if (wind_forcing_done) builtins::inc_X_plus_Y(du, du_forcing);
    if (p.vapour_forcing_kind == "profile" || p.vapour_relaxation) {
      const Field dmv_forcing(mr[imr_v].fs_ptr(), "dmv_forcing");
      builtins::setval_c(dmv_forcing, 0.0);
      if (p.vapour_forcing_kind == "profile") vapour_forcing_profile(model, dmv_forcing, time_now);
      if (p.vapour_relaxation) vapour_relax(model, dmv_forcing, model.mr[imr_v], time_now);
      builtins::inc_X_plus_Y(mr[imr_v], dmv_forcing);
    }
  }
  print_field_stats(model, dtheta, "dtheta slow", LogLevel::Info, -20.0, 20.0);
  if (model.settings.moisture_formulation != "dry") {
    for (const Field& m : mr) enforce_lower_bound(m, 0.0);
    if (p.write_conservation_diag) moisture_conservation(model, model.rho, mr, "After slow");
  }
}

void calc_phys_predictors_no_dynamics(Model& model, const Bundle& state_after_slow) {
  PhysicsFields& f = fields(model);
  builtins::setval_X(f.theta_star, state_after_slow[igh_t]);
  builtins::setval_X(f.u_star, state_after_slow[igh_u]);
}

void calc_phys_predictors(Model& model, const Bundle& rhs_np1, const Bundle& rhs_adv, const Bundle& rhs_n,
                          const Bundle& state) {
  PhysicsFields& f = fields(model);
  FemConstants& c = *model.constants;
  // theta_star = M^-1 (rhs_adv + rhs_n), with the lowest-order Wtheta mass
  // matrix solved directly (operator_tri_solve_kernel).
  const Field dtheta(rhs_adv[igh_t].fs_ptr(), "dtheta");
  builtins::X_plus_Y(dtheta, rhs_adv[igh_t], rhs_n[igh_t]);
  operator_tri_solve(f.theta_star, dtheta, c.mass_matrix(FsKind::Wtheta));
  // u_star = u + M^-1 (rhs_n - rhs_np1 + rhs_adv).
  const Field du(rhs_adv[igh_u].fs_ptr(), "du"), rhsu_np1(rhs_adv[igh_u].fs_ptr(), "rhsu_np1");
  builtins::setval_c(du, 0.0);
  builtins::aX_plus_Y(rhsu_np1, -1.0, rhs_np1[igh_u], rhs_n[igh_u]);
  builtins::X_plus_Y(rhsu_np1, rhsu_np1, rhs_adv[igh_u]);
  if (model.settings.horizontal_physics_predictor) hori_mass_matrix_solver_alg(model, du, rhsu_np1, nullptr);
  else mass_matrix_solver_alg(c, model.settings.solver, du, rhsu_np1);
  builtins::X_plus_Y(f.u_star, du, state[igh_u]);
  // On a limited area (non-periodic) the rim takes the boundary data, to the transport's depth.
  const auto& l = model.settings.lam;
  if (l.on && l.onion) {
    overwrite_blending_zone(model, f.u_star, model.lam->lbc_u, l.transport_boundary_depth);
    overwrite_blending_zone(model, f.theta_star, model.lam->lbc_theta, l.transport_boundary_depth);
  }
}

void smagorinsky_outer(Model& model, const Field& du, const Field& dtheta, const Field& theta, const Field& u,
                       const Field& rho) {
  if (model.settings.smagorinsky.outer_um) model.atm->smagorinsky_outer(theta, u, rho, dtheta, du);
}

void fast_physics(Model& model, const Field& du, const Field& dtheta, const Field* u_n) {
  const Settings& s = model.settings;
  PhysicsFields& f = fields(model);
  const bool moist = s.moisture_formulation != "dry";
  // fast_physics_alg: the water budget in the last outer iteration (rho is the start-of-step density)
  const bool diag = s.physics.write_conservation_diag && moist && fast_physics_outer + 1 == s.outer_iterations;
  if (diag) moisture_conservation(model, model.rho, model.mr, "Before fast");
  if (s.physics.um_physics) {
    model.atm->fast_physics(du, dtheta, f.theta_star, f.u_star, ++fast_physics_outer, u_n);
    print_field_stats(model, dtheta, "dtheta fast", LogLevel::Info, -20.0, 20.0);
    for (const Field& m : model.mr) enforce_lower_bound(m, 0.0);
    if (diag) moisture_conservation(model, model.rho, model.mr, "After fast");
    return;
  }
  ++fast_physics_outer;
  const Field theta_latest(f.theta_star.fs_ptr(), "theta_latest"), u_latest(f.u_star.fs_ptr(), "u_latest");
  builtins::setval_X(theta_latest, f.theta_star);
  builtins::setval_X(u_latest, f.u_star);
  if (s.physics.cloud == "evap_condense") {
    const Field dtheta_cld(dtheta.fs_ptr(), "dtheta_cld"), dmr_v(model.mr[imr_v].fs_ptr(), "dmr_v"),
        dmr_cl(model.mr[imr_cl].fs_ptr(), "dmr_cl");
    const r_def Rd = s.rd, cp = s.cp, p_zero = s.p_zero;
    const r_def Rv = s.theta_moist_source ? gas_constant_h2o : 0.0;
    const r_def cpv = s.theta_moist_source ? 1850.0 : 0.0;  // heat_capacity_h2o_vapour
    const r_def cl = s.theta_moist_source ? 4180.0 : 0.0;   // heat_capacity_h2o
    psy::invoke(phys::evap_condense_kernel{}, dtheta_cld, theta_latest, dmr_v, dmr_cl, model.mr[imr_v],
                model.mr[imr_cl], f.exner_in_wth, Rd, Rv, cp, cpv, cl, p_zero);
    builtins::inc_X_plus_Y(theta_latest, dtheta_cld);
    builtins::inc_X_plus_Y(model.mr[imr_v], dmr_v);
    builtins::inc_X_plus_Y(model.mr[imr_cl], dmr_cl);
  }
  builtins::X_minus_Y(dtheta, theta_latest, f.theta_star);
  builtins::X_minus_Y(du, u_latest, f.u_star);
  print_field_stats(model, dtheta, "dtheta fast", LogLevel::Info, -20.0, 20.0);
  if (moist) {
    for (const Field& m : model.mr) enforce_lower_bound(m, 0.0);
    if (diag) moisture_conservation(model, model.rho, model.mr, "After fast");
  }
}

// map_physics_winds (the sampled winds at cell centres) for the algorithms of the UM physics.
void map_physics_winds_of(Model& model, const Field& u1, const Field& u2, const Field& u3, const Field& wind) {
  map_physics_winds(model, u1, u2, u3, wind);
}

}  // namespace gungho_model
