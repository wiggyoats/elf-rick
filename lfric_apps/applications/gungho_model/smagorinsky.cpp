// Ports of LFRic's horizontal Smagorinsky mixing (smagorinsky_alg with
// conservative_diffusion, no UM boundary layer, smagorinsky_placement 'end')
// and the shear it reads (smagorinsky_shear_kernel in map_physics_fields_alg).
// See smagorinsky.hpp.
#include "applications/gungho_model/smagorinsky.hpp"

#include <stdexcept>

#include "applications/gungho_model/ffsl.hpp"
#include "applications/gungho_model/physics.hpp"
#include "applications/gungho_model/smagorinsky_kernels.hpp"
#include "infrastructure/invoke.hpp"
#include "infrastructure/log.hpp"
#include "components/science/builtins.hpp"
#include "components/science/operators.hpp"

namespace gungho_model {

using namespace lfric;
using namespace smag;

// The geometry Smagorinsky mixing reads, built on first use.
struct SmagGeometry {
  Field delta_at_wtheta, max_diff;
  Field dx_at_w2[2], da_at_w2[2], detj_at_w2[2];
};

namespace {

SmagGeometry& geometry(Model& model) {
  std::shared_ptr<SmagGeometry>& g = model.physics->smag_geometry;
  if (!g) g = std::make_shared<SmagGeometry>();
  return *g;
}

const Coordinates& mesh_coordinates(Model& model, const int m) {
  return m == 0 ? model.coordinates : model.shifted->coordinates;
}

// get_detj_at_w2_fv, get_dA_at_w2 and get_dx_at_w2 (det J over dA) on either mesh.
const Field& detj_at_w2(Model& model, const int m) {
  Field& f = geometry(model).detj_at_w2[m];
  if (!f.is_initialised())
    f = m == 0 ? get_detj_at_w2(model) : compute_detj_at_w2(mesh_coordinates(model, m), mesh_fs(model, m, FsKind::W2));
  return f;
}
const Field& da_at_w2(Model& model, const int m) {
  Field& f = geometry(model).da_at_w2[m];
  if (!f.is_initialised()) f = compute_da_at_w2(mesh_coordinates(model, m), mesh_fs(model, m, FsKind::W2));
  return f;
}
const Field& dx_at_w2(Model& model, const int m) {
  Field& f = geometry(model).dx_at_w2[m];
  if (!f.is_initialised()) {
    f = Field(mesh_fs(model, m, FsKind::W2), "dx_at_w2");
    builtins::X_divideby_Y(f, detj_at_w2(model, m), da_at_w2(model, m));
  }
  return f;
}

// get_delta_at_wtheta (calc_delta_at_wtheta_kernel): the smallest of a
// cell's horizontal widths, at each Wtheta level (the bottom level the
// smaller of the two cells it touches; the surface LARGE).
const Field& delta_at_wtheta(Model& model) {
  Field& f = geometry(model).delta_at_wtheta;
  if (!f.is_initialised()) {
    f = Field(model.fs(FsKind::Wtheta), "delta_at_wtheta");
    psy::invoke(calc_delta_at_wtheta_kernel{}, f, dx_at_w2(model, 0));
  }
  return f;
}

// get_max_diff (create_mixing_geometries): delta^2 / (8 dt) times max_diff_factor.
const Field& max_diff(Model& model, const r_def dt) {
  Field& f = geometry(model).max_diff;
  if (!f.is_initialised()) {
    const r_def diffusion_const = 0.125 * model.settings.smagorinsky.max_diff_factor / dt;
    f = Field(model.fs(FsKind::Wtheta), "max_diff_wtheta");
    builtins::setval_X(f, delta_at_wtheta(model));
    builtins::inc_X_powint_n(f, 2);
    builtins::inc_a_times_X(diffusion_const, f);
  }
  return f;
}

// x = (a y)^2 z, as a_times_X, inc_X_powint_n(2) and inc_X_times_Y.
void scaled_square_times(const Field& x, const r_def a, const Field& y, const Field& z) {
  builtins::a_times_X(x, a, y);
  builtins::inc_X_powint_n(x, 2);
  builtins::inc_X_times_Y(x, z);
}

// smagorinsky_tracer_alg with conservative_diffusion: the flux of the tracer
// across the shifted mesh's vertical faces (diffusion_flux_kernel), its 2D
// divergence (fv_divergence_2d_kernel), over the density at Wtheta, times dt.
void smagorinsky_tracer(Model& model, const Field& increment, const Field& tracer, const Field& visc_h,
                        const Field& rho_in_w2h, const Field& rho_in_wth, const r_def dt) {
  const auto w3_sh = mesh_fs(model, 1, FsKind::W3), w2h_sh = mesh_fs(model, 1, FsKind::W2H);
  const Field& da = da_at_w2(model, 1);
  const Field& volume = mesh_detj(model, 1);
  const Field& rmult = rmultiplicity_w2h(model, 1);
  const Field& dx = dx_at_w2(model, 1);
  const Field tracer_shifted(w3_sh, "tracer_shifted"), increment_shifted(w3_sh, "increment_shifted");
  const Field flux(w2h_sh, "flux");
  // The two spaces number their dofs alike, so the copy is dof for dof. (The Fortran passes the Wtheta field as it is;
  // here the built-in's one ANY_SPACE(1) is checked, so the field is seen as W3 on the shifted mesh.)
  builtins::setval_X(tracer_shifted, tracer.viewed_on(w3_sh));
  builtins::setval_c(flux, 0.0);
  psy::invoke(diffusion_flux_kernel{}, flux, tracer_shifted, visc_h, rho_in_w2h, dx, da, rmult);
  psy::invoke(fv_divergence_2d_kernel{}, increment_shifted, flux, volume);
  builtins::X_divideby_Y(increment, increment_shifted.viewed_on(increment.fs_ptr()), rho_in_wth);
  builtins::inc_a_times_X(dt, increment);
}

// smagorinsky_momentum_alg with conservative_diffusion: momentum fluxes at
// cell centres (W3), vertical edges (W1) and the shifted mesh's vertical
// faces (diffusion_momentum_flux_kernel), and their divergence at the faces
// (divergence_momentum_flux_kernel), times the face areas.
void smagorinsky_momentum(Model& model, const Field& du, const Field& u, const Field& visc_m,
                          const Field& visc_m_sh_w2h, const Field& rho_in_wth, const Field& rho_in_w3,
                          const Field& rho_in_sh_w2h) {
  const bool fullstress = model.settings.smagorinsky.fullstress;
  const Field& dx = dx_at_w2(model, 0);
  const Field& da = da_at_w2(model, 0);
  const Field& detj = detj_at_w2(model, 0);
  const Field& rmult = rmultiplicity_w2h(model, 0);
  const Field& dx_sh = dx_at_w2(model, 1);
  const Field& da_sh = da_at_w2(model, 1);
  const Field& panel_id = model.coordinates.panel_id;
  const auto w1 = model.fs(FsKind::W1), w3 = model.fs(FsKind::W3), w2h = model.fs(FsKind::W2H);
  const FfslMeshConstants& c = get_ffsl_mesh_constants(model);

  const Field u_physics(u.fs_ptr(), "u_physics");
  const Field visc_m_w3(w3, "visc_m_w3"), uflux_w1(w1, "uflux_w1"), vflux_w1(w1, "vflux_w1");
  const Field wflux_sh_w2h(visc_m_sh_w2h.fs_ptr(), "wflux_sh_w2h");
  const Field visc_m_w2h(w2h, "visc_m_w2h"), rho_in_w2h(w2h, "rho_in_w2h");
  const Field uflux_w3(w3, "uflux_w3"), vflux_w3(w3, "vflux_w3");

  builtins::setval_c(visc_m_w2h, 0.0);
  builtins::setval_c(rho_in_w2h, 0.0);
  psy::invoke(sample_wtheta_to_w3_kernel{}, visc_m_w3, visc_m);
  w3_to_w2_average(visc_m_w2h, visc_m_w3, rmult);
  w3_to_w2_average(rho_in_w2h, rho_in_w3, rmult);

  builtins::X_divideby_Y(u_physics, u, da);
  builtins::setval_c(uflux_w3, 0.0);
  builtins::setval_c(vflux_w3, 0.0);
  builtins::setval_c(uflux_w1, 0.0);
  builtins::setval_c(vflux_w1, 0.0);
  builtins::setval_c(wflux_sh_w2h, 0.0);
  builtins::setval_c(du, 0.0);

  const int depth = 1;  // smag_stencil_depth
  const auto face_selector_ew = psy::read_only(c.face_selector_ew, *c.w3_2d);
  const auto face_selector_ns = psy::read_only(c.face_selector_ns, *c.w3_2d);
  psy::invoke(diffusion_momentum_flux_kernel{}, uflux_w3, vflux_w3, uflux_w1, vflux_w1, wflux_sh_w2h,
              psy::stencil(u_physics, depth), psy::stencil(dx, depth), psy::stencil(da, depth), dx_sh, da_sh,
              psy::stencil(visc_m_w2h, depth), visc_m_sh_w2h, visc_m_w3, rho_in_w3, rho_in_sh_w2h,
              psy::stencil(rho_in_w2h, depth), psy::stencil(panel_id, depth), face_selector_ew, face_selector_ns,
              fullstress);
  psy::invoke(divergence_momentum_flux_kernel{}, du, psy::stencil(uflux_w3, depth), psy::stencil(vflux_w3, depth),
              uflux_w1, vflux_w1, wflux_sh_w2h, detj, rho_in_wth, rho_in_w2h, psy::stencil(panel_id, depth),
              face_selector_ew, face_selector_ns, fullstress);
  builtins::inc_X_times_Y(du, da);
}

}  // namespace

const Field& get_dx_at_w2(Model& model) { return dx_at_w2(model, 0); }

void smagorinsky_shear(Model& model, const Field& shear, const Field& u_physics) {
  const int depth = 1;  // smag_stencil_depth
  psy::invoke(smagorinsky_shear_kernel{}, shear, psy::stencil(u_physics, depth), dx_at_w2(model, 0), model.height_wth,
              model.height_w3, psy::stencil(model.coordinates.panel_id, depth));
}

void smagorinsky_mixing(Model& model, const Field& theta, const Field& u, const Field& rho, const r_def dt) {
  const Settings::Smagorinsky& sm = model.settings.smagorinsky;
  if (!model.shifted) throw std::runtime_error("gungho_model port: Smagorinsky mixing needs the shifted mesh");
  log_event("Applying Smagorinsky mixing", LogLevel::Debug);
  log_event("Using pure Smagorinsky coefficient", LogLevel::Debug);
  PhysicsFields& pf = *model.physics;
  const bool use_moisture = model.settings.moisture_formulation != "dry";
  const Field dtheta_io(theta.fs_ptr(), "dtheta"), du_io(u.fs_ptr(), "du");
  builtins::setval_c(dtheta_io, 0.0);
  builtins::setval_c(du_io, 0.0);

  const Field du(u.fs_ptr(), "du_smag"), dtheta(theta.fs_ptr(), "dtheta_smag");
  const Field* delta = &delta_at_wtheta(model);
  Field delta_geo;
  if (sm.use_geo) throw std::runtime_error("gungho_model port: smag_l_calc = 'use_geo' is not ported");
  scaled_square_times(pf.visc_h, sm.mix_factor, *delta, pf.shear);
  scaled_square_times(pf.visc_m, sm.mix_factor, *delta, pf.shear);
  const Field& cap = max_diff(model, dt);
  psy::invoke(cap_diffusion_coeff_kernel{}, pf.visc_h, cap);
  psy::invoke(cap_diffusion_coeff_kernel{}, pf.visc_m, cap);

  const auto w2h_sh = mesh_fs(model, 1, FsKind::W2H);
  const Field& rmult_sh = rmultiplicity_w2h(model, 1);
  const Field visc_h_sh_w2h(w2h_sh, "visc_h_sh_w2h"), visc_m_sh_w2h(w2h_sh, "visc_m_sh_w2h"),
      rho_in_sh_w2h(w2h_sh, "rho_in_sh_w2h");
  Field rho_in_wth, rho_in_w3;
  if (sm.density_weighted) {
    rho_in_wth = pf.rho_in_wth;
    rho_in_w3 = rho;
    builtins::setval_c(rho_in_sh_w2h, 0.0);
    // rho_in_wth on the shifted mesh's W3 (same dof numbering)
    w3_to_w2_average(rho_in_sh_w2h, rho_in_wth.viewed_on(mesh_fs(model, 1, FsKind::W3)), rmult_sh);
  } else {
    throw std::runtime_error("gungho_model port: Smagorinsky mixing without density weighting is not ported");
  }
  builtins::setval_c(visc_h_sh_w2h, 0.0);
  builtins::setval_c(visc_m_sh_w2h, 0.0);
  {
    const auto w3_sh = mesh_fs(model, 1, FsKind::W3);
    w3_to_w2_average(visc_h_sh_w2h, pf.visc_h.viewed_on(w3_sh), rmult_sh);
    w3_to_w2_average(visc_m_sh_w2h, pf.visc_m.viewed_on(w3_sh), rmult_sh);
  }

  smagorinsky_tracer(model, dtheta, theta, visc_h_sh_w2h, rho_in_sh_w2h, rho_in_wth, dt);
  Field dmr_v, dmr_cl;
  if (use_moisture) {
    dmr_v = Field(theta.fs_ptr(), "dmr_v");
    dmr_cl = Field(theta.fs_ptr(), "dmr_cl");
    smagorinsky_tracer(model, dmr_v, model.mr[imr_v], visc_h_sh_w2h, rho_in_sh_w2h, rho_in_wth, dt);
    smagorinsky_tracer(model, dmr_cl, model.mr[imr_cl], visc_h_sh_w2h, rho_in_sh_w2h, rho_in_wth, dt);
  }
  smagorinsky_momentum(model, du, u, pf.visc_m, visc_m_sh_w2h, rho_in_wth, rho_in_w3, rho_in_sh_w2h);
  if (use_moisture) {
    builtins::inc_X_plus_Y(model.mr[imr_v], dmr_v);
    builtins::inc_X_plus_Y(model.mr[imr_cl], dmr_cl);
  }
  builtins::inc_X_plus_Y(dtheta_io, dtheta);
  builtins::inc_X_plus_Y(du_io, du);
  if (model.settings.physics.write_conservation_diag && use_moisture) moisture_conservation(model, rho, model.mr, "After mixing");
  // mixing_alg
  builtins::inc_X_plus_Y(theta, dtheta_io);
  builtins::inc_X_plus_Y(u, du_io);
}

// smagorinsky_alg at the end of the fast physics, with the UM boundary layer: visc_h and visc_m are the BL's coefficients
// (capped here, as the algorithm does); the increments of theta, the vapour, the cloud liquid and the wind are returned.
void smagorinsky_fast(Model& model, const Field& theta, const Field& u, const Field& rho, const Field& mr_v, const Field& mr_cl,
                      const Field& visc_h, const Field& visc_m, const Field& rho_in_wth, const r_def dt, const Field& dtheta,
                      const Field& dmv, const Field& dmcl, const Field& du) {
  const Settings::Smagorinsky& sm = model.settings.smagorinsky;
  if (!model.shifted) throw std::runtime_error("gungho_model port: Smagorinsky mixing needs the shifted mesh");
  if (!sm.conservative_diffusion || !sm.density_weighted) throw std::runtime_error("gungho_model port: Smagorinsky fast mixing needs conservative, density weighted diffusion");
  log_event("Applying Smagorinsky mixing", LogLevel::Debug);
  log_event("Using stability-dependent Smagorinsky coefficient", LogLevel::Debug);
  const Field& cap = max_diff(model, dt);
  psy::invoke(cap_diffusion_coeff_kernel{}, visc_h, cap);
  psy::invoke(cap_diffusion_coeff_kernel{}, visc_m, cap);
  const auto w2h_sh = mesh_fs(model, 1, FsKind::W2H);
  const Field& rmult_sh = rmultiplicity_w2h(model, 1);
  const Field visc_h_sh_w2h(w2h_sh, "visc_h_sh_w2h"), visc_m_sh_w2h(w2h_sh, "visc_m_sh_w2h"), rho_in_sh_w2h(w2h_sh, "rho_in_sh_w2h");
  builtins::setval_c(rho_in_sh_w2h, 0.0);
  w3_to_w2_average(rho_in_sh_w2h, rho_in_wth.viewed_on(mesh_fs(model, 1, FsKind::W3)), rmult_sh);
  builtins::setval_c(visc_h_sh_w2h, 0.0);
  builtins::setval_c(visc_m_sh_w2h, 0.0);
  {
    const auto w3_sh = mesh_fs(model, 1, FsKind::W3);
    w3_to_w2_average(visc_h_sh_w2h, visc_h.viewed_on(w3_sh), rmult_sh);
    w3_to_w2_average(visc_m_sh_w2h, visc_m.viewed_on(w3_sh), rmult_sh);
  }
  smagorinsky_tracer(model, dtheta, theta, visc_h_sh_w2h, rho_in_sh_w2h, rho_in_wth, dt);
  smagorinsky_tracer(model, dmv, mr_v, visc_h_sh_w2h, rho_in_sh_w2h, rho_in_wth, dt);
  smagorinsky_tracer(model, dmcl, mr_cl, visc_h_sh_w2h, rho_in_sh_w2h, rho_in_wth, dt);
  smagorinsky_momentum(model, du, u, visc_m, visc_m_sh_w2h, rho_in_wth, rho, rho_in_sh_w2h);
}

}  // namespace gungho_model
