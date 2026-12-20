// Limited-area models: see lam.hpp.
#include "applications/gungho_model/lam.hpp"

#include <array>

#include <cmath>
#include <functional>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include "applications/gungho_model/atm_fields.hpp"
#include "applications/gungho_model/atm_physics.hpp"
#include "applications/gungho_model/lam_kernels.hpp"
#include "applications/gungho_model/lbc_file.hpp"
#include "infrastructure/invoke.hpp"
#include "infrastructure/log.hpp"
#include "components/science/builtins.hpp"
#include "components/science/intergrid.hpp"
#include "components/science/kernels.hpp"
#include "components/science/operators.hpp"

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


// The onion-layer masks (lbc_method = 'onion_layer'): create_onion_layers, then the onion-layer branches of
// create_boundary_mask, create_limited_area_mask, create_lbc_mask and create_blend_mask.
void onion_masks(Model& model, LamFields& f) {
  const Settings::Lam& l = model.settings.lam;
  const auto w2 = model.fs(FsKind::W2), w3 = model.fs(FsKind::W3), wt = model.fs(FsKind::Wtheta);
  const int rim_width = static_cast<int>(l.blending_weights.size());
  lam_masks::BlendingWeights bw;
  bw.n = rim_width;
  for (int i = 0; i < rim_width; ++i) {
    bw.w[i] = l.blending_weights[i];
    bw.w2v[i] = l.blending_weights_w2v[i];
  }
  // create_onion_layers
  f.onion_layers = Field(w3, "onion_layers");
  const Field edge_mask(w3, "edge_mask"), tmp_mask(w3, "tmp_mask");
  builtins::setval_c(edge_mask, 0.0);
  builtins::setval_c(f.onion_layers, 0.0);
  psy::invoke(lam_masks::create_edge_mask_kernel{}, edge_mask, psy::stencil(tmp_mask, 1), 1);
  builtins::setval_X(tmp_mask, edge_mask);
  for (int iter = 1; iter <= rim_width - 1; ++iter) {
    psy::invoke(lam_masks::propagate_onion_layers_kernel{}, f.onion_layers, psy::stencil(tmp_mask, 1));
    builtins::setval_X(tmp_mask, f.onion_layers);
  }
  const r_def ON = 1.0, OFF = 0.0;
  // create_boundary_mask
  f.boundary_w2 = Field(w2, "w2boundary_mask");
  builtins::setval_c(f.boundary_w2, 0.0);
  psy::invoke(lam_masks::create_boundary_mask_kernel{}, f.boundary_w2, psy::stencil(f.onion_layers, 1),
              static_cast<r_def>(rim_width - l.solver_boundary_depth));
  // create_limited_area_mask: off between the solver boundary and the mesh's edge
  const auto la_mask = [&](const std::shared_ptr<const FunctionSpace>& fs, const char* name) {
    const Field mask(fs, name);
    builtins::setval_c(mask, ON);
    psy::invoke(lam_masks::create_threshold_mask_kernel{}, mask, f.onion_layers,
                static_cast<r_def>(rim_width - l.solver_boundary_depth), OFF);
    return mask;
  };
  f.mask_w2.push_back(la_mask(w2, "w2_mask"));
  f.mask_w3.push_back(la_mask(w3, "w3_mask"));
  f.mask_wtheta = la_mask(wt, "wtheta_mask");
  // create_lbc_mask: on in the blending zone
  const auto lbc_mask = [&](const std::shared_ptr<const FunctionSpace>& fs, const char* name) {
    const Field mask(fs, name);
    builtins::setval_c(mask, OFF);
    psy::invoke(lam_masks::create_threshold_mask_kernel{}, mask, f.onion_layers, 0.0, ON);
    return mask;
  };
  f.lbc_w3 = lbc_mask(w3, "w3lbc_mask");
  f.lbc_wtheta = lbc_mask(wt, "wthetalbc_mask");
  f.lbc_w2 = lbc_mask(w2, "w2lbc_mask");
  // create_blend_mask: the blending weights by onion layer
  f.blend_w3 = Field(w3, "w3blend_mask");
  f.blend_wtheta = Field(wt, "wthetablend_mask");
  f.blend_w2 = Field(w2, "w2blend_mask");
  psy::invoke(lam_masks::set_blending_weights_kernel{bw}, f.blend_w3, f.onion_layers, rim_width);
  psy::invoke(lam_masks::set_blending_weights_kernel{bw}, f.blend_wtheta, f.onion_layers, rim_width);
  builtins::setval_c(f.blend_w2, 0.0);
  psy::invoke(lam_masks::set_blending_weights_w2_kernel{bw}, f.blend_w2, psy::stencil(f.onion_layers, 1), rim_width);
}

}  // namespace

void lam_initialise(Model& model, const Field& u_init) {
  const Settings::Lam& l = model.settings.lam;
  log_event("GungHo: Creating lbc fields...");
  model.lam = std::make_shared<LamFields>();
  LamFields& f = *model.lam;
  const LocalMesh& lm = model.meshes.prime->local_mesh();
  const auto w2 = model.fs(FsKind::W2), w3 = model.fs(FsKind::W3), wt = model.fs(FsKind::Wtheta);
  if (l.onion) {
    onion_masks(model, f);
  } else {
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
  }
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

  if (l.lbc_option == "um2lfric_file") {
    // create_lbc_fields: the LBC fields, filled from the file by lbc_file_initialise (init_lbcs_file_alg)
    f.lbc_u = Field(w2, "lbc_u");
    f.lbc_rho = Field(w3, "lbc_rho");
    f.lbc_exner = Field(w3, "lbc_exner");
    f.lbc_theta = Field(wt, "lbc_theta");
    f.boundary_u_driving = Field(w2, "boundary_u_driving");
    f.boundary_u_diff = Field(w2, "boundary_u_diff");
    builtins::setval_c(f.boundary_u_diff, 0.0);
    for (int i = 0; i < nummr; ++i) {
      f.lbc_mr[i] = Field(wt, "lbc_mr");
      builtins::setval_c(f.lbc_mr[i], 0.0);
    }
    lbc_file_initialise(model);
    return;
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
  builtins::X_times_Y(f.lbc_u, u_init, f.lbc_w2);
  builtins::X_times_Y(f.lbc_rho, model.rho, f.lbc_w3);
  builtins::X_times_Y(f.lbc_exner, model.exner, f.lbc_w3);
  builtins::X_times_Y(f.lbc_theta, model.theta, f.lbc_wtheta);
  builtins::X_times_Y(f.boundary_u_driving, u_init, f.boundary_w2);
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

void calc_rhs_lbc(Model& model, const Bundle& rhs, const Operator& mm_vel, const Field& rho_at_u, const r_def tau_r_dt) {
  LamFields& f = lam(model);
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
  const bool from_file = model.settings.lam.lbc_option == "um2lfric_file";
  log_event(from_file ? "Blending um2lfric LBC data..." : "Blending analytic LBC data...");
  blend_field(u, f.lbc_u, f.lbc_w2, f.blend_w2);
  blend_field(exner, f.lbc_exner, f.lbc_w3, f.blend_w3);
  blend_field(rho, f.lbc_rho, f.lbc_w3, f.blend_w3);
  blend_field(theta, f.lbc_theta, f.lbc_wtheta, f.blend_wtheta);
  if (from_file) {
    // only vapour, cloud liquid, snow (the file's qcf) and rain are driven (no CASIM, no murk)
    for (const int i : {imr_v, imr_cl, imr_s, imr_r}) blend_field(model.mr[i], f.lbc_mr[i], f.lbc_wtheta, f.blend_wtheta);
    if (model.settings.lam.casim_lbc) {
      // CASIM's numbers (nr, ns, ni, ng) are set to 1e4 in the blending zone (nx_lbc, invoke_1)
      const Field nx(model.theta.fs_ptr(), "nx_lbc");
      builtins::setval_c(nx, 1.0e4);
      const int rim = static_cast<int>(model.settings.lam.blending_weights.size());
      for (const char* n : {"nr_mphys", "ns_mphys", "ni_mphys", "ng_mphys"}) {
        if (!model.atm || !model.atm->store.has(n)) continue;
        atm::Store& store = model.atm->store;
        const Field fld(model.theta.fs_ptr(), n);
        atm::export_field(store[n], fld, store.ncells);
        overwrite_blending_zone(model, fld, nx, rim);
        atm::import_field(store[n], fld, store.ncells);
      }
    }
    return;
  }
  if (model.settings.moisture_formulation != "dry")
    for (int i = 0; i < nummr; ++i) blend_field(model.mr[i], f.lbc_mr[i], f.lbc_wtheta, f.blend_wtheta);
}

void overwrite_blending_zone(Model& model, const Field& lam_field, const Field& fill_field, const int depth) {
  LamFields& f = lam(model);
  if (!f.onion_layers.is_initialised())
    throw std::runtime_error("overwrite_blending_zone: the limited area has no onion layers");
  const r_def threshold = static_cast<r_def>(model.settings.lam.blending_weights.size()) - depth +
                          std::numeric_limits<r_def>::epsilon();
  const Mesh& mesh = lam_field.fs().mesh();
  const Field* onion = &f.onion_layers;
  if (&mesh != &f.onion_layers.fs().mesh()) {
    // The same columns on another extrusion (the shifted mesh): a W3 field with each column's onion layer.
    onion = nullptr;
    for (const Field& g : f.onion_layers_on_mesh)
      if (&g.fs().mesh() == &mesh) onion = &g;
    if (onion == nullptr) {
      const FunctionSpace& w3 = f.onion_layers.fs();
      const auto fs = model.spaces.get_fs(lam_field.fs().mesh_ptr(), 0, 0, FsKind::W3);
      Field g(fs, "onion_layers");
      const auto src = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), f.onion_layers.data());
      auto dst = Kokkos::create_mirror_view(g.data());
      if (fs->ncell() != w3.ncell()) throw std::runtime_error("overwrite_blending_zone: meshes differ in columns");
      for (int cell = 0; cell < fs->ncell(); ++cell)
        for (int k = 0; k < fs->nlayers(); ++k) dst(fs->dofmap_host(cell, 0) + k) = src(w3.dofmap_host(cell, 0));
      Kokkos::deep_copy(g.data(), dst);
      g.set_clean(mesh.halo_depth());
      f.onion_layers_on_mesh.push_back(g);
      onion = &f.onion_layers_on_mesh.back();
    }
  }
  psy::invoke(lam_masks::splice_fields_kernel<>{}, lam_field, fill_field, *onion, threshold);
}

void end_of_transport_step_overwrite(Model& model, const Field& field_np1, const Field& field_start,
                                     const Field& field_in, const bool final_split_step) {
  const auto& l = model.settings.lam;
  if (!l.on || !l.onion) return;
  if (l.transport_overwrite_freq == "final") {
    if (final_split_step) overwrite_blending_zone(model, field_np1, field_start, l.transport_boundary_depth);
  } else {
    overwrite_blending_zone(model, field_np1, field_in, l.transport_boundary_depth);
  }
}

bool lam_mol_overwrite(const Model& model) { return model.settings.lam.on && model.settings.lam.onion; }

}  // namespace gungho_model
