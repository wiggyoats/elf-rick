// Limited-area models: see lam.hpp.
#include "apps/gungho_model/lam.hpp"

#include <cmath>
#include <functional>
#include <stdexcept>
#include <string>
#include <vector>

#include "infrastructure/log.hpp"
#include "science/builtins.hpp"
#include "science/intergrid.hpp"
#include "science/kernels.hpp"
#include "science/operators.hpp"

namespace gungho_model {

using namespace lfric;

namespace {

using HostData = Kokkos::View<r_def*, Kokkos::HostSpace>;
enum { W2_W = 0, W2_S = 1, W2_E = 2, W2_N = 3, W2_B = 4, W2_T = 5 };  // LFRic W2 dof order

HostData host_copy(const Field& f) {
  HostData h("host", f.data().extent(0));
  Kokkos::deep_copy(h, f.data());
  return h;
}

// The boundary coordinates (calculate_boundary_coordinates, planar):
// south, north, east, west, from boundaries counted in cells in from the
// domain's edges.
struct Box {
  r_def s, n, e, w;
};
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

// The coordinates of the nodes of a space in the bottom layer of each cell,
// as the mask kernels compute them: chi first evaluated at the nodes of Wchi
// of coord_order (nodal_coordinates_code), then interpolated with Wchi's
// basis to the target nodes.
struct NodeCoordinates {
  int ndf = 0;
  std::vector<r_def> x, y;  // (cell * ndf + df)
};
NodeCoordinates node_coordinates(Model& model, const FunctionSpace& target) {
  const Coordinates& c = model.coordinates;
  for (const Field& f : c.chi) ops::exchange_if_dirty(f);
  const FunctionSpace& wx = c.chi[0].fs();
  const int order = model.config.finite_element.coord_order;
  const auto wchi = model.spaces.get_fs(model.meshes.prime, order, order, FsKind::Wchi);
  const HostData chi1 = host_copy(c.chi[0]), chi2 = host_copy(c.chi[1]), chi3 = host_copy(c.chi[2]);
  std::vector<std::array<r_def, 3>> wchi_nodes, target_nodes;
  for (int df = 0; df < wchi->ndf(); ++df) wchi_nodes.push_back(wchi->nodal_coords(df));
  for (int df = 0; df < target.ndf(); ++df) target_nodes.push_back(target.nodal_coords(df));
  const bool already_wchi = wx.kind() == FsKind::Wchi;
  const auto basis_to_wchi = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), wx.basis_at(wchi_nodes, false));
  const auto basis_wchi = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), wchi->basis_at(target_nodes, false));
  const auto basis_wx = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), wx.basis_at(target_nodes, false));
  const int ncells = target.mesh().last_halo_cell(1);
  NodeCoordinates out;
  out.ndf = target.ndf();
  out.x.assign(static_cast<std::size_t>(ncells) * out.ndf, 0.0);
  out.y.assign(static_cast<std::size_t>(ncells) * out.ndf, 0.0);
  std::vector<r_def> cx(wchi->ndf()), cy(wchi->ndf());
  for (int cell = 0; cell < ncells; ++cell) {
    if (!already_wchi) {
      for (int dfx = 0; dfx < wchi->ndf(); ++dfx) {
        r_def x = 0.0, y = 0.0, z = 0.0;
        for (int dfc = 0; dfc < wx.ndf(); ++dfc) {
          const int i = wx.dofmap_host(cell, dfc);
          x = x + chi1(i) * basis_to_wchi(0, dfc, dfx);
          y = y + chi2(i) * basis_to_wchi(0, dfc, dfx);
          z = z + chi3(i) * basis_to_wchi(0, dfc, dfx);
        }
        (void)z;
        cx[dfx] = x;
        cy[dfx] = y;
      }
    }
    for (int df1 = 0; df1 < target.ndf(); ++df1) {
      r_def x = 0.0, y = 0.0;
      if (already_wchi) {
        for (int df2 = 0; df2 < wx.ndf(); ++df2) {
          const int i = wx.dofmap_host(cell, df2);
          x = x + chi1(i) * basis_wx(0, df2, df1);
          y = y + chi2(i) * basis_wx(0, df2, df1);
        }
      } else {
        for (int df2 = 0; df2 < wchi->ndf(); ++df2) {
          x = x + cx[df2] * basis_wchi(0, df2, df1);
          y = y + cy[df2] * basis_wchi(0, df2, df1);
        }
      }
      out.x[static_cast<std::size_t>(cell) * out.ndf + df1] = x;
      out.y[static_cast<std::size_t>(cell) * out.ndf + df1] = y;
    }
  }
  return out;
}

// A mask: value(ns, ew) at every node, written to all layers.
Field make_mask(Model& model, const std::shared_ptr<const FunctionSpace>& fs, const std::string& name,
                const std::function<r_def(r_def, r_def, int)>& value) {
  const Field mask(fs, name);
  builtins::setval_c(mask, 0.0);
  const NodeCoordinates nc = node_coordinates(model, *fs);
  HostData m = host_copy(mask);
  const int nlayers = fs->nlayers();
  for (int cell = 0; cell < fs->mesh().last_halo_cell(1); ++cell)
    for (int df1 = 0; df1 < fs->ndf(); ++df1) {
      const std::size_t i = static_cast<std::size_t>(cell) * nc.ndf + df1;
      const r_def v = value(nc.y[i], nc.x[i], df1);
      for (int k = 0; k < nlayers; ++k) m(fs->dofmap_host(cell, df1) + k) = v;
    }
  Kokkos::deep_copy(mask.data(), m);
  mask.set_dirty();
  return mask;
}

// max(a, b, c, d) as gfortran evaluates MAX.
r_def max4(const r_def a, const r_def b, const r_def c, const r_def d) {
  r_def m = a;
  if (b > m) m = b;
  if (c > m) m = c;
  if (d > m) m = d;
  return m;
}

// restrict_masked_w2_kernel_code over the owned coarse cells.
void restrict_masked_w2(const Field& coarse, const Field& fine, const Field& mask, const MeshMap& map) {
  const HostData f = host_copy(fine), mk = host_copy(mask);
  HostData c = host_copy(coarse);
  const auto cell_map = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), map.cell_map);
  const FunctionSpace &fc = coarse.fs(), &ff = fine.fs();
  const int nlayers = fc.nlayers(), nx = map.ncpc_x, ny = map.ncpc_y;
  // Face ranges in the fine cells under a coarse cell (W S E N B, 0-based
  // dofs 0..4): x from, x to, y from, y to.
  for (int cell = 0; cell < fc.mesh().last_edge_cell(); ++cell) {
    int xs[5], xe[5], ys[5], ye[5];
    r_def scaling[5];
    for (int df = 0; df < 5; ++df) {
      xs[df] = 0;
      xe[df] = nx - 1;
      ys[df] = 0;
      ye[df] = ny - 1;
    }
    xe[W2_W] = 0;                // W: the first column
    xs[W2_E] = nx - 1;           // E: the last column
    ys[W2_S] = ny - 1;           // S: the last row
    ye[W2_N] = 0;                // N: the first row
    for (int df = 0; df < 5; ++df) {
      r_def non_zero_cells = 0.0;
      for (int y = ys[df]; y <= ye[df]; ++y)
        for (int x = xs[df]; x <= xe[df]; ++x) non_zero_cells = non_zero_cells + mk(ff.dofmap_host(cell_map(cell, x, y), df));
      scaling[df] = non_zero_cells > 0.1 ? 1.0 / non_zero_cells : 1.0;
    }
    const int order[5] = {W2_W, W2_S, W2_E, W2_N, W2_B};
    for (int face = 0; face < 5; ++face) {
      const int df = order[face];
      const int ktop = df == W2_B ? nlayers : nlayers - 1;
      for (int k = 0; k <= ktop; ++k) {
        r_def new_coarse = 0.0;
        for (int y = ys[df]; y <= ye[df]; ++y)
          for (int x = xs[df]; x <= xe[df]; ++x) {
            const int fdof = ff.dofmap_host(cell_map(cell, x, y), df);
            new_coarse = new_coarse + mk(fdof) * f(fdof + k);
          }
        c(fc.dofmap_host(cell, df) + k) = new_coarse * scaling[df];
      }
    }
  }
  Kokkos::deep_copy(coarse.data(), c);
  coarse.set_dirty();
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

  // create_limited_area_mask
  {
    const r_def tol = 1.0e-9;
    f.mask_w2.push_back(make_mask(model, w2, "w2_mask", [&](const r_def ns, const r_def ew, int) {
      const bool ns_inner = ns > bound.s + tol && ns < bound.n - tol;
      const bool ew_inner = ew > bound.w + tol && ew < bound.e - tol;
      r_def v = 1.0;
      if (ns_on && !ns_inner) v = 0.0;
      if (ew_on && !ew_inner) v = 0.0;
      return v;
    }));
    const auto inner = [&](const r_def ns, const r_def ew, int) {
      return (ns > bound.s && ns < bound.n && ew > bound.w && ew < bound.e) ? 1.0 : 0.0;
    };
    f.mask_w3.push_back(make_mask(model, w3, "w3_mask", inner));
    f.mask_wtheta = make_mask(model, wt, "wtheta_mask", inner);
  }
  // create_boundary_mask (create_w2bmask_code)
  {
    const r_def tol = 1.0e-15;
    f.boundary_w2 = make_mask(model, w2, "w2boundary_mask", [&](const r_def ns, const r_def ew, int) {
      r_def v = 0.0;
      if (ns_on && ew > bound.w - tol && ew < bound.e + tol &&
          (std::fabs(ns - bound.s) < tol || std::fabs(ns - bound.n) < tol))
        v = 1.0;
      if (ew_on && ns > bound.s - tol && ns < bound.n + tol &&
          (std::fabs(ew - bound.e) < tol || std::fabs(ew - bound.w) < tol))
        v = 1.0;
      return v;
    });
  }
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
  // create_lbc_mask: the LBC mask uses the boundary (lbc) as its outer box
  // for W3 and Wtheta, and the outer coordinates for W2.
  {
    const Box lbc_outer = outer;
    const auto scalar = [&](const r_def ns, const r_def ew, int) {
      const bool outerbox = ns > lbc_outer.s && ns < lbc_outer.n && ew > lbc_outer.w && ew < lbc_outer.e;
      const bool innerbox = ns > rim.s && ns < rim.n && ew > rim.w && ew < rim.e;
      r_def v = 1.0;
      if (!outerbox) v = 0.0;
      if (innerbox) v = 0.0;
      return v;
    };
    f.lbc_w3 = make_mask(model, w3, "w3lbc_mask", scalar);
    f.lbc_wtheta = make_mask(model, wt, "wthetalbc_mask", scalar);
    const r_def tol = 1.0e-9;
    f.lbc_w2 = make_mask(model, w2, "w2lbc_mask", [&](const r_def ns, const r_def ew, int) {
      const bool ns_outer = ns >= lbc_outer.s - tol && ns <= lbc_outer.n + tol;
      const bool ew_outer = ew >= lbc_outer.w - tol && ew <= lbc_outer.e + tol;
      const bool ns_inner = ns > rim.s + tol && ns < rim.n - tol;
      const bool ew_inner = ew > rim.w + tol && ew < rim.e - tol;
      r_def v = 0.0;
      if (ns_on && !ns_inner) v = 1.0;
      if (ew_on && !ew_inner) v = 1.0;
      if (ns_on && !ns_outer) v = 0.0;
      if (ew_on && !ew_outer) v = 0.0;
      return v;
    });
  }
  // create_blend_mask
  {
    const auto scalar = [&](const r_def ns, const r_def ew, int) {
      const bool outerbox = ns > outer.s && ns < outer.n && ew > outer.w && ew < outer.e;
      const bool innerbox = ns > rim.s && ns < rim.n && ew > rim.w && ew < rim.e;
      const bool blendbox = ns > blend.s && ns < blend.n && ew > blend.w && ew < blend.e;
      r_def v = 1.0;
      if (blendbox) {
        r_def wn = 0.0, ws = 0.0, we = 0.0, ww = 0.0;
        if ((blend.n - rim.n) != 0.0) wn = (ns - rim.n) / (blend.n - rim.n);
        if ((blend.e - rim.e) != 0.0) we = (ew - rim.e) / (blend.e - rim.e);
        if ((rim.s - blend.s) != 0.0) ws = (rim.s - ns) / (rim.s - blend.s);
        if ((rim.w - blend.w) != 0.0) ww = (rim.w - ew) / (rim.w - blend.w);
        v = v * max4(wn, we, ws, ww);
      }
      if (!outerbox) v = 0.0;
      if (innerbox) v = 0.0;
      return v;
    };
    f.blend_w3 = make_mask(model, w3, "w3blend_mask", scalar);
    f.blend_wtheta = make_mask(model, wt, "wthetablend_mask", scalar);
    const r_def tol = 1.0e-15;
    f.blend_w2 = make_mask(model, w2, "w2blend_mask", [&](const r_def ns, const r_def ew, int) {
      const bool ns_outer = ns >= outer.s - tol && ns <= outer.n + tol;
      const bool ew_outer = ew >= outer.w - tol && ew <= outer.e + tol;
      const bool ns_inner = ns > rim.s + tol && ns < rim.n - tol;
      const bool ew_inner = ew > rim.w + tol && ew < rim.e - tol;
      const bool ns_blend = ns > blend.s + tol && ns < blend.n - tol;
      const bool ew_blend = ew > blend.w + tol && ew < blend.e - tol;
      r_def v = 0.0;
      if (ns_on && !ns_inner) v = 1.0;
      if (ew_on && !ew_inner) v = 1.0;
      r_def wn = 0.0, ws = 0.0, we = 0.0, ww = 0.0;
      if (ns_on && ns_blend) {
        if ((blend.n - rim.n) != 0.0) wn = (ns - rim.n) / (blend.n - rim.n);
        if ((rim.s - blend.s) != 0.0) ws = (rim.s - ns) / (rim.s - blend.s);
      }
      if (ew_on && ew_blend) {
        if ((blend.e - rim.e) != 0.0) we = (ew - rim.e) / (blend.e - rim.e);
        if ((rim.w - blend.w) != 0.0) ww = (rim.w - ew) / (rim.w - blend.w);
      }
      if (ns_blend || ew_blend) v = v * max4(wn, we, ws, ww);
      if (ns_on && !ns_blend) v = 1.0;
      if (ew_on && !ew_blend) v = 1.0;
      if (ns_on && !ns_outer) v = 0.0;
      if (ew_on && !ew_outer) v = 0.0;
      return v;
    });
  }
  // create_multigrid_masks: each coarser level's W3 and W2 masks restricted
  // from the finer level's, the mask itself as the weight.
  for (std::size_t i = 0; i < model.coarse_levels.size(); ++i) {
    const MeshLevel& coarse = *model.coarse_levels[i];
    const auto cw3 = model.spaces.get_fs(coarse.meshes.prime, 0, 0, FsKind::W3);
    const auto cw2 = model.spaces.get_fs(coarse.meshes.prime, 0, 0, FsKind::W2);
    const Field m3(cw3, "w3_mask"), m2(cw2, "w2_mask");
    for (const Field* g : {&f.mask_w3[i], &f.mask_w2[i]}) ops::exchange_if_dirty(*g);
    ops::restrict_scalar_masked(m3, f.mask_w3[i], f.mask_w3[i], coarse.map_to_finer);
    builtins::setval_c(m2, 0.0);
    restrict_masked_w2(m2, f.mask_w2[i], f.mask_w2[i], coarse.map_to_finer);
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
