// Limited-area models: see lam.hpp.
#include "apps/gungho_model/lam.hpp"

#include <array>

#include <cmath>
#include <functional>
#include <stdexcept>
#include <string>
#include <vector>

#include "apps/gungho_model/lam_kernels.hpp"
#include "infrastructure/invoke.hpp"
#include "infrastructure/log.hpp"
#include "science/builtins.hpp"
#include "science/intergrid.hpp"
#include "science/kernels.hpp"
#include "science/operators.hpp"

namespace gungho_model {

using namespace lfric;

namespace {

using lam_masks::Box;
using lam_masks::mask_kernel;

// The boundary coordinates (calculate_boundary_coordinates, planar):
// south, north, east, west, from boundaries counted in cells in from the
// domain's edges.
Box boundary_coordinates(const LocalMesh& lm, const Settings::Lam& l, const int bs, const int bn, const int be,
                         const int bw) {
  const r_def dy = (lm.domain_max_y - lm.domain_min_y) / static_cast<r_def>(l.edge_cells_ns);
  const r_def dx = (lm.domain_max_x - lm.domain_min_x) / static_cast<r_def>(l.edge_cells_ew);
  Box b;
  b.s = 1.0 * (lm.domain_min_y + dy * bs);
  b.n = 1.0 * (lm.domain_max_y - dy * bn);
  b.e = 1.0 * (lm.domain_max_x - dx * be);
  b.w = 1.0 * (lm.domain_min_x + dx * bw);
  return b;
}

// The coordinates the mask kernels read: chi itself when it is on Wchi, else
// chi evaluated at the nodes of Wchi of coord_order (nodal_coordinates_kernel),
// as each create_*_mask routine does before its kernel.
std::array<Field, 3> chi_on_wchi(Model& model) {
  const Coordinates& c = model.coordinates;
  if (c.chi[0].fs().kind() == FsKind::Wchi) return c.chi;
  const int order = model.config.finite_element.coord_order;
  const auto wchi = model.spaces.get_fs(model.meshes.prime, order, order, FsKind::Wchi);
  const std::array<Field, 3> chi_trgt{Field(wchi, "chi_trgt_1"), Field(wchi, "chi_trgt_2"), Field(wchi, "chi_trgt_3")};
  psy::invoke(lam_masks::nodal_coordinates_kernel{}, chi_trgt, c.chi);
  return chi_trgt;
}

// A mask field on fs written by the mask kernel with the given rule.
template <class Rule>
Field make_mask(const std::shared_ptr<const FunctionSpace>& fs, const char* name, const std::array<Field, 3>& chi,
                const Rule& rule) {
  const Field mask(fs, name);
  psy::invoke(mask_kernel<Rule>{rule}, mask, chi);
  return mask;
}

LamFields& lam(Model& model) {
  if (!model.lam) throw std::runtime_error("limited-area fields used before lam_initialise");
  return *model.lam;
}

}  // namespace

void lam_initialise(Model& model) {
  const Settings::Lam& l = model.settings.lam;
  log_event("GungHo: Creating lbc fields...");
  model.lam = std::make_shared<LamFields>();
  LamFields& f = *model.lam;
  const LocalMesh& lm = model.meshes.prime->local_mesh();
  const auto w2 = model.fs(FsKind::W2), w3 = model.fs(FsKind::W3), wt = model.fs(FsKind::Wtheta);
  const Box bound = boundary_coordinates(lm, l, l.boundary_s, l.boundary_n, l.boundary_e, l.boundary_w);
  const bool ns_on = l.rim_width_ns >= 0, ew_on = l.rim_width_ew >= 0;
  if (model.meshes.prime->is_spherical())
    throw std::runtime_error("gungho_model port: limited-area masks are ported for planar meshes only");

  const std::array<Field, 3> chi = chi_on_wchi(model);
  // create_limited_area_mask
  f.mask_w2.push_back(make_mask(w2, "w2_mask", chi, lam_masks::create_w2mask{bound, ns_on, ew_on}));
  f.mask_w3.push_back(make_mask(w3, "w3_mask", chi, lam_masks::create_w3mask{bound}));
  f.mask_wtheta = make_mask(wt, "wtheta_mask", chi, lam_masks::create_wthetamask{{bound}});
  // create_boundary_mask
  f.boundary_w2 = make_mask(w2, "w2boundary_mask", chi, lam_masks::create_w2bmask{bound, ns_on, ew_on});
  // The outer, rim and blending boundaries (create_lbc_mask, create_blend_mask).
  int outer_n = l.boundary_n, outer_s = l.boundary_s, rim_n = l.boundary_n, rim_s = l.boundary_s;
  int blend_n = l.boundary_n, blend_s = l.boundary_s;
  if (l.rim_width_ns > 0) {
    outer_n = l.boundary_n - l.outer_width_ns;
    outer_s = l.boundary_s - l.outer_width_ns;
    rim_n = outer_n + l.rim_width_ns;
    rim_s = outer_s + l.rim_width_ns;
    blend_n = l.boundary_n + l.inner_width_ns;
    blend_s = l.boundary_s + l.inner_width_ns;
  }
  int outer_e = l.boundary_e, outer_w = l.boundary_w, rim_e = l.boundary_e, rim_w = l.boundary_w;
  int blend_e = l.boundary_e, blend_w = l.boundary_w;
  if (l.rim_width_ew > 0) {
    outer_w = l.boundary_w - l.outer_width_ew;
    outer_e = l.boundary_e - l.outer_width_ew;
    rim_w = outer_w + l.rim_width_ew;
    rim_e = outer_e + l.rim_width_ew;
    blend_w = l.boundary_w + l.inner_width_ew;
    blend_e = l.boundary_e + l.inner_width_ew;
  }
  const Box outer = boundary_coordinates(lm, l, outer_s, outer_n, outer_e, outer_w);
  const Box rim = boundary_coordinates(lm, l, rim_s, rim_n, rim_e, rim_w);
  const Box blend = boundary_coordinates(lm, l, blend_s, blend_n, blend_e, blend_w);
  // create_lbc_mask
  f.lbc_w3 = make_mask(w3, "w3lbc_mask", chi, lam_masks::create_w3mask_lbc{outer, rim});
  f.lbc_wtheta = make_mask(wt, "wthetalbc_mask", chi, lam_masks::create_wthetamask_lbc{{outer, rim}});
  f.lbc_w2 = make_mask(w2, "w2lbc_mask", chi, lam_masks::create_w2mask_lbc{outer, rim, ns_on, ew_on});
  // create_blend_mask
  f.blend_w3 = make_mask(w3, "w3blend_mask", chi, lam_masks::create_w3mask_blend{outer, rim, blend});
  f.blend_wtheta = make_mask(wt, "wthetablend_mask", chi, lam_masks::create_wthetamask_blend{{outer, rim, blend}});
  f.blend_w2 = make_mask(w2, "w2blend_mask", chi, lam_masks::create_w2mask_blend{outer, rim, blend, ns_on, ew_on});
  // create_multigrid_masks: each coarser level's W3 and W2 masks restricted
  // from the finer level's, the mask itself as the weight.
  for (std::size_t i = 0; i < model.coarse_levels.size(); ++i) {
    const MeshLevel& coarse = *model.coarse_levels[i];
    const auto cw3 = model.spaces.get_fs(coarse.meshes.prime, 0, 0, FsKind::W3);
    const auto cw2 = model.spaces.get_fs(coarse.meshes.prime, 0, 0, FsKind::W2);
    const Field m3(cw3, "w3_mask"), m2(cw2, "w2_mask");
    ops::restrict_scalar_masked(m3, f.mask_w3[i], f.mask_w3[i], coarse.map_to_finer);
    builtins::setval_c(m2, 0.0);
    psy::invoke(kernels::restrict_masked_w2_kernel{}, m2, f.mask_w2[i], f.mask_w2[i], coarse.map_to_finer);
    f.mask_w3.push_back(m3);
    f.mask_w2.push_back(m2);
  }
  for (std::size_t i = 0; i < f.mask_w2.size(); ++i) {
    f.mask_w2_rs.emplace_back(f.mask_w2[i].fs_ptr(), "w2_mask_r_solver");
    f.mask_w3_rs.emplace_back(f.mask_w3[i].fs_ptr(), "w3_mask_r_solver");
    builtins::real_to_real_X(f.mask_w2_rs.back(), f.mask_w2[i]);
    builtins::real_to_real_X(f.mask_w3_rs.back(), f.mask_w3[i]);
  }

  // init_lbcs_analytic_alg: the driving fields are the initial state on the
  // LBC region.
  f.lbc_u = Field(w2, "lbc_u");
  f.lbc_rho = Field(w3, "lbc_rho");
  f.lbc_exner = Field(w3, "lbc_exner");
  f.lbc_theta = Field(wt, "lbc_theta");
  f.boundary_u_driving = Field(w2, "boundary_u_driving");
  f.boundary_u_diff = Field(w2, "boundary_u_diff");
  builtins::setval_c(f.boundary_u_diff, 0.0);
  builtins::X_times_Y(f.lbc_u, model.u, f.lbc_w2);
  builtins::X_times_Y(f.lbc_rho, model.rho, f.lbc_w3);
  builtins::X_times_Y(f.lbc_exner, model.exner, f.lbc_w3);
  builtins::X_times_Y(f.lbc_theta, model.theta, f.lbc_wtheta);
  builtins::X_times_Y(f.boundary_u_driving, model.u, f.boundary_w2);
  if (model.settings.moisture_formulation != "dry")
    for (int i = 0; i < nummr; ++i) {
      f.lbc_mr[i] = Field(wt, "lbc_mr");
      builtins::X_times_Y(f.lbc_mr[i], model.mr[i], f.lbc_wtheta);
    }
}

void lam_solver_lbc(Model& model, const Field& u) {
  LamFields& f = lam(model);
  const Field boundary_u_lam(f.boundary_u_driving.fs_ptr(), "boundary_u_lam");
  builtins::X_times_Y(boundary_u_lam, u, f.boundary_w2);
  builtins::X_minus_Y(f.boundary_u_diff, boundary_u_lam, f.boundary_u_driving);
}

void calc_rhs_lbc(Model& model, const Bundle& rhs, const Operator& mm_vel, const Field& rho_at_u) {
  LamFields& f = lam(model);
  const Settings& s = model.settings;
  const r_def tau_r_dt = s.lam.tau_r * s.dt;
  const Field u_tmp(rhs[igh_u].fs_ptr(), "u_tmp"), f_star(rhs[igh_u].fs_ptr(), "f_star");
  builtins::setval_c(u_tmp, 0.0);
  builtins::setval_c(rhs[igh_t], 0.0);
  builtins::setval_c(rhs[igh_u], 0.0);
  builtins::setval_c(rhs[igh_p], 0.0);
  ops::matrix_vector(u_tmp, f.boundary_u_diff, mm_vel);
  builtins::inc_aX_plus_Y(-1.0, rhs[igh_u], u_tmp);
  ops::enforce_bc(rhs[igh_u]);
  builtins::X_times_Y(f_star, rho_at_u, f.boundary_u_diff);
  ops::dg_matrix_vector(rhs[igh_d], f_star, model.constants->im3_div());
  builtins::inc_a_times_X(tau_r_dt, rhs[igh_d]);
  builtins::inc_X_times_Y(rhs[igh_u], f.mask_w2[0]);
  builtins::inc_X_times_Y(rhs[igh_d], f.mask_w3[0]);
  builtins::inc_X_times_Y(rhs[igh_t], f.mask_wtheta);
}

void apply_mask_rhs(Model& model, const Bundle& rhs) {
  LamFields& f = lam(model);
  builtins::inc_X_times_Y(rhs[igh_u], f.mask_w2[0]);
  builtins::inc_X_times_Y(rhs[igh_d], f.mask_w3[0]);
  builtins::inc_X_times_Y(rhs[igh_p], f.mask_w3[0]);
  builtins::inc_X_times_Y(rhs[igh_t], f.mask_wtheta);
}

namespace {

// blend_field: field += blend (driving - field) on the LBC region.
void blend_field(const Field& field, const Field& driving, const Field& lbc_mask, const Field& blend_mask) {
  const Field lam_lbc(field.fs_ptr(), "lam_lbc"), inc(field.fs_ptr(), "inc"), driving_lbc(driving.fs_ptr(), "driving_lbc");
  builtins::X_times_Y(lam_lbc, field, lbc_mask);
  builtins::X_times_Y(driving_lbc, driving, lbc_mask);
  builtins::X_minus_Y(inc, driving_lbc, lam_lbc);
  builtins::inc_X_times_Y(inc, blend_mask);
  builtins::inc_X_plus_Y(field, inc);
}

}  // namespace

void lam_blend_lbc(Model& model, const Field& u, const Field& exner, const Field& rho, const Field& theta) {
  LamFields& f = lam(model);
  log_event("Blending analytic LBC data...");
  blend_field(u, f.lbc_u, f.lbc_w2, f.blend_w2);
  blend_field(exner, f.lbc_exner, f.lbc_w3, f.blend_w3);
  blend_field(rho, f.lbc_rho, f.lbc_w3, f.blend_w3);
  blend_field(theta, f.lbc_theta, f.lbc_wtheta, f.blend_wtheta);
  if (model.settings.moisture_formulation != "dry")
    for (int i = 0; i < nummr; ++i) blend_field(model.mr[i], f.lbc_mr[i], f.lbc_wtheta, f.blend_wtheta);
}

}  // namespace gungho_model
