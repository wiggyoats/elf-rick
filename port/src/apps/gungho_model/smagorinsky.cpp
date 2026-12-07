// Ports of LFRic's horizontal Smagorinsky mixing (smagorinsky_alg with
// conservative_diffusion, no UM boundary layer, smagorinsky_placement 'end')
// and the shear it reads (smagorinsky_shear_kernel in map_physics_fields_alg).
// See smagorinsky.hpp.
#include "apps/gungho_model/smagorinsky.hpp"

#include <stdexcept>

#include "apps/gungho_model/ffsl.hpp"
#include "apps/gungho_model/physics.hpp"
#include "infrastructure/log.hpp"
#include "science/builtins.hpp"
#include "science/operators.hpp"

namespace gungho_model {

using namespace lfric;

namespace {

// LFRic's reference-element numbering, zero-based: faces W S E N B T and the
// W1 edges WB SB EB NB (bottom), SW SE NE NW (vertical).
enum { W = 0, S = 1, E = 2, N = 3, B = 4, T = 5 };
enum { WB = 0, SB = 1, EB = 2, NB = 3, SW = 4, SE = 5, NE = 6, NW = 7 };

constexpr r_def EPS = 2.220446049250313e-16;  // epsilon(1.0_r_def)
constexpr r_def LARGE_REAL_POSITIVE = 1.7976931348623157e308;

}  // namespace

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
    const Field& dx = dx_at_w2(model, 0);
    f = Field(model.fs(FsKind::Wtheta), "delta_at_wtheta");
    const auto d = f.data();
    const kernels::ConstData dxd = dx.data();
    const kernels::Dofmap map_wt = f.fs().dofmap(), map_w2 = dx.fs().dofmap();
    const int nlayers = f.fs().nlayers();
    psy::for_each_cell(
        "calc_delta_at_wtheta", f.fs().mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
          d(map_wt(cell, 0)) = LARGE_REAL_POSITIVE;
          for (int k = 0; k < nlayers; ++k) {
            r_def mindx = LARGE_REAL_POSITIVE;
            for (int df = 0; df < 4; ++df) mindx = Kokkos::min(mindx, dxd(map_w2(cell, df) + k));
            d(map_wt(cell, 1) + k) = mindx;
            d(map_wt(cell, 0) + k) = Kokkos::min(mindx, d(map_wt(cell, 0) + k));
          }
        });
    f.set_dirty();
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
    const auto d = f.data();
    psy::for_each_dof("inc_X_powint_n", f.fs().last_dof_annexed(), KOKKOS_LAMBDA(const int df) { d(df) = d(df) * d(df); });
    f.set_dirty();
    builtins::inc_a_times_X(diffusion_const, f);
  }
  return f;
}

// x = (a y)^2 z, as a_times_X, inc_X_powint_n(2) and inc_X_times_Y.
void scaled_square_times(const Field& x, const r_def a, const Field& y, const Field& z) {
  builtins::a_times_X(x, a, y);
  const auto xd = x.data();
  psy::for_each_dof("inc_X_powint_n", x.fs().last_dof_annexed(), KOKKOS_LAMBDA(const int df) { xd(df) = xd(df) * xd(df); });
  x.set_dirty();
  builtins::inc_X_times_Y(x, z);
}

// cap_diffusion_coeff_kernel: visc = min(visc, cap), owned cells.
void cap_diffusion_coeff(const Field& visc, const Field& cap) {
  const auto v = visc.data();
  const kernels::ConstData c = cap.data();
  const kernels::Dofmap map = visc.fs().dofmap();
  const int nlayers = visc.fs().nlayers();
  psy::for_each_cell(
      "cap_diffusion_coeff", visc.fs().mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
        const int b = map(cell, 0);
        for (int k = 0; k <= nlayers; ++k) v(b + k) = Kokkos::min(v(b + k), c(b + k));
      });
  visc.set_dirty();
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
  // The two spaces number their dofs alike, so the copy is dof for dof.
  {
    const auto o = tracer_shifted.data();
    const kernels::ConstData i = tracer.data();
    psy::for_each_dof("setval_X", tracer_shifted.fs().last_dof_annexed(), KOKKOS_LAMBDA(const int df) { o(df) = i(df); });
    tracer_shifted.set_dirty();
  }
  builtins::setval_c(flux, 0.0);
  tracer_shifted.halo_exchange(1);
  ops::exchange_if_dirty(visc_h);
  ops::exchange_if_dirty(rho_in_w2h);
  ops::exchange_if_dirty(dx);
  ops::exchange_if_dirty(da);
  ops::exchange_if_dirty(rmult);
  {
    const auto fl = flux.data();
    const kernels::ConstData tr = tracer_shifted.data(), vi = visc_h.data(), rh = rho_in_w2h.data(), dxd = dx.data(),
                             dad = da.data(), rm = rmult.data();
    const kernels::Dofmap map_w2h = flux.fs().dofmap(), map_w3 = w3_sh->dofmap(), map_w2 = dx.fs().dofmap();
    const int nlayers = flux.fs().nlayers();
    const Mesh& mesh = flux.fs().mesh();
    psy::for_each_cell_coloured(
        "diffusion_flux", mesh, mesh.last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
          constexpr int grad_sign[4] = {1, -1, -1, 1};
          const int w3b = map_w3(cell, 0);
          for (int df = 0; df < 4; ++df) {
            const int h = map_w2h(cell, df), w = map_w2(cell, df);
            if (rm(h + 1) < 1.0 - EPS) {
              for (int k = 1; k <= nlayers - 2; ++k)
                fl(h + k) = fl(h + k) + vi(h + k) * rh(h + k) * dad(w + k) / dxd(w + k) *
                                            static_cast<r_def>(grad_sign[df]) * tr(w3b + k);
            }
          }
        });
    flux.set_dirty();
  }
  {
    // fv_divergence_2d_kernel, owned cells
    const auto dv = increment_shifted.data();
    const kernels::ConstData fl = flux.data(), vol = volume.data();
    const kernels::Dofmap map_w3 = w3_sh->dofmap(), map_w2h = flux.fs().dofmap();
    const int nlayers = w3_sh->nlayers();
    psy::for_each_cell(
        "fv_divergence_2d", w3_sh->mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
          const int c = map_w3(cell, 0), w = map_w2h(cell, W), s = map_w2h(cell, S), e = map_w2h(cell, E),
                    n = map_w2h(cell, N);
          for (int k = 0; k < nlayers; ++k)
            dv(c + k) = (fl(e + k) - fl(w + k) + fl(s + k) - fl(n + k)) / vol(c + k);
        });
    increment_shifted.set_dirty();
  }
  {
    // X_divideby_Y(increment, increment_shifted, rho_in_wth)
    const auto o = increment.data();
    const kernels::ConstData a = increment_shifted.data(), r = rho_in_wth.data();
    psy::for_each_dof("X_divideby_Y", increment.fs().last_dof_annexed(), KOKKOS_LAMBDA(const int df) { o(df) = a(df) / r(df); });
    increment.set_dirty();
  }
  builtins::inc_a_times_X(dt, increment);
}

// sample_wtheta_to_w3_kernel (owned cells).
void sample_wtheta_to_w3(const Field& w3, const Field& wt) {
  const auto o = w3.data();
  const kernels::ConstData i = wt.data();
  const kernels::Dofmap map_w3 = w3.fs().dofmap(), map_wt = wt.fs().dofmap();
  const int nlayers = w3.fs().nlayers();
  psy::for_each_cell(
      "sample_wtheta_to_w3", w3.fs().mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
        for (int k = 0; k < nlayers; ++k)
          o(map_w3(cell, 0) + k) = 0.5 * (i(map_wt(cell, 0) + k) + i(map_wt(cell, 1) + k));
      });
  w3.set_dirty();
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
  sample_wtheta_to_w3(visc_m_w3, visc_m);
  visc_m_w3.halo_exchange(1);
  w3_to_w2_average(visc_m_w2h, visc_m_w3, rmult);
  w3_to_w2_average(rho_in_w2h, rho_in_w3, rmult);

  builtins::X_divideby_Y(u_physics, u, da);
  builtins::setval_c(uflux_w3, 0.0);
  builtins::setval_c(vflux_w3, 0.0);
  builtins::setval_c(uflux_w1, 0.0);
  builtins::setval_c(vflux_w1, 0.0);
  builtins::setval_c(wflux_sh_w2h, 0.0);
  builtins::setval_c(du, 0.0);
  u_physics.halo_exchange(1);
  ops::exchange_if_dirty(dx);
  ops::exchange_if_dirty(da);
  ops::exchange_if_dirty(visc_m_w2h);
  ops::exchange_if_dirty(rho_in_w2h);
  ops::exchange_if_dirty(panel_id);

  const Mesh& mesh = u.fs().mesh();
  const int nlayers = u.fs().nlayers();
  const StencilDofmap &st_w2 = u.fs().stencil_cross(1), &st_w2h = w2h->stencil_cross(1),
                      &st_pid = panel_id.fs().stencil_cross(1), &st_w3 = w3->stencil_cross(1);
  const auto smap_w2 = st_w2.dofmap, smap_w2h = st_w2h.dofmap, smap_pid = st_pid.dofmap, smap_w3 = st_w3.dofmap;
  const auto size_w2 = st_w2.local_size, size_w3 = st_w3.local_size;
  const kernels::Dofmap map_w3 = w3->dofmap(), map_w1 = w1->dofmap(), map_w2 = u.fs().dofmap(),
                        map_sh_w2h = wflux_sh_w2h.fs().dofmap(), map_sh_w2 = dx_sh.fs().dofmap(),
                        map_w2h = w2h->dofmap(), map_pid = panel_id.fs().dofmap(), map_wt = rho_in_wth.fs().dofmap(),
                        map_2d = c.w3_2d->dofmap();
  const auto sel_ew = c.face_selector_ew, sel_ns = c.face_selector_ns;
  {
    const auto ufw3 = uflux_w3.data(), vfw3 = vflux_w3.data(), ufw1 = uflux_w1.data(), vfw1 = vflux_w1.data(),
               wfl = wflux_sh_w2h.data();
    const kernels::ConstData up = u_physics.data(), dxd = dx.data(), dad = da.data(), dxs = dx_sh.data(),
                             das = da_sh.data(), vmh = visc_m_w2h.data(), vms = visc_m_sh_w2h.data(),
                             vm3 = visc_m_w3.data(), r3 = rho_in_w3.data(), rsh = rho_in_sh_w2h.data(),
                             rh = rho_in_w2h.data(), pid = panel_id.data();
    // Vertical edges are filled by the first cell (in cell order) whose value
    // at the bottom level is non-zero, so this loop keeps the cell order.
    psy::for_each_cell_coloured(
        "diffusion_momentum_flux", mesh, mesh.last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
          if (size_w2(cell) < 5) return;
          int tw2[6][5], tw2h[4][5], vec_dir[6][5];
          const int cell_panel = static_cast<int>(pid(map_pid(cell, 0)));
          for (int sc = 0; sc < 5; ++sc) {
            const int stencil_panel = static_cast<int>(pid(smap_pid(cell, sc, 0)));
            // stencil_directions(2:5) = W, S, E, N
            const int rotation = cell_panel != stencil_panel ? rotated_panel_neighbour(cell_panel, sc - 1) : 0;
            if (rotation == 1) {
              tw2[W][sc] = smap_w2(cell, sc, S); tw2[S][sc] = smap_w2(cell, sc, E);
              tw2[E][sc] = smap_w2(cell, sc, N); tw2[N][sc] = smap_w2(cell, sc, W);
              tw2h[W][sc] = smap_w2h(cell, sc, S); tw2h[S][sc] = smap_w2h(cell, sc, E);
              tw2h[E][sc] = smap_w2h(cell, sc, N); tw2h[N][sc] = smap_w2h(cell, sc, W);
              vec_dir[W][sc] = -1; vec_dir[S][sc] = 1; vec_dir[E][sc] = -1; vec_dir[N][sc] = 1;
            } else if (rotation == -1) {
              tw2[W][sc] = smap_w2(cell, sc, N); tw2[S][sc] = smap_w2(cell, sc, W);
              tw2[E][sc] = smap_w2(cell, sc, S); tw2[N][sc] = smap_w2(cell, sc, E);
              tw2h[W][sc] = smap_w2h(cell, sc, N); tw2h[S][sc] = smap_w2h(cell, sc, W);
              tw2h[E][sc] = smap_w2h(cell, sc, S); tw2h[N][sc] = smap_w2h(cell, sc, E);
              vec_dir[W][sc] = 1; vec_dir[S][sc] = -1; vec_dir[E][sc] = 1; vec_dir[N][sc] = -1;
            } else {
              for (int df = 0; df < 4; ++df) {
                tw2[df][sc] = smap_w2(cell, sc, df);
                tw2h[df][sc] = smap_w2h(cell, sc, df);
                vec_dir[df][sc] = 1;
              }
              vec_dir[B][sc] = 1;
              vec_dir[T][sc] = 1;
            }
            tw2[B][sc] = smap_w2(cell, sc, B);
            tw2[T][sc] = smap_w2(cell, sc, T);
          }
          const int c3 = map_w3(cell, 0);
          for (int k = 0; k < nlayers; ++k) {
            const int e = map_w2(cell, E) + k, w = map_w2(cell, W) + k, n = map_w2(cell, N) + k,
                      s = map_w2(cell, S) + k;
            const r_def dudx_w3 = (up(e) - up(w)) * 2.0 / (dxd(e) + dxd(w));
            const r_def dax_at_w3 = 0.5 * (dad(e) + dad(w));
            ufw3(c3 + k) = -r3(c3 + k) * vm3(c3 + k) * dudx_w3 * dax_at_w3;
            r_def dvdy_w3 = (up(n) - up(s)) * 2.0 / (dxd(n) + dxd(s));
            dvdy_w3 = -1.0 * dvdy_w3;
            const r_def day_at_w3 = 0.5 * (dad(n) + dad(s));
            vfw3(c3 + k) = -r3(c3 + k) * vm3(c3 + k) * dvdy_w3 * day_at_w3;
          }
          if (fullstress)
            for (int k = 0; k < nlayers; ++k) {
              ufw3(c3 + k) = 2.0 * ufw3(c3 + k);
              vfw3(c3 + k) = 2.0 * vfw3(c3 + k);
            }
          constexpr int vertical_edges[4] = {SW, SE, NE, NW};
          for (int j = 0; j < 4; ++j) {
            const int df = vertical_edges[j];
            const int e1 = map_w1(cell, df);
            if (ufw1(e1) != 0.0) continue;
            int gsx = 0, gsy = 0, st_xu = 0, st_yv = 0, df_xu = 0, df_yv = 0;
            switch (df) {
              case SW: gsx = -1; gsy = -1; st_xu = 2; st_yv = 1; df_xu = W; df_yv = S; break;
              case SE: gsx = 1; gsy = -1; st_xu = 2; st_yv = 3; df_xu = E; df_yv = S; break;
              case NE: gsx = 1; gsy = 1; st_xu = 4; st_yv = 3; df_xu = E; df_yv = N; break;
              default: gsx = -1; gsy = 1; st_xu = 4; st_yv = 1; df_xu = W; df_yv = N; break;  // NW
            }
            for (int k = 0; k < nlayers; ++k) {
              const r_def visc_m_w1 = 0.25 * (vmh(tw2h[df_xu][0] + k) + vmh(tw2h[df_yv][0] + k) +
                                              vmh(tw2h[df_xu][st_xu] + k) + vmh(tw2h[df_yv][st_yv] + k));
              const r_def rho_in_w1 = 0.25 * (rh(tw2h[df_xu][0] + k) + rh(tw2h[df_yv][0] + k) +
                                              rh(tw2h[df_xu][st_xu] + k) + rh(tw2h[df_yv][st_yv] + k));
              const r_def dy_at_w1 = 0.5 * (dxd(tw2[df_yv][0] + k) + dxd(tw2[df_yv][st_yv] + k));
              const r_def dudy_w1 = static_cast<r_def>(gsy) *
                                    (static_cast<r_def>(vec_dir[df_xu][st_xu]) * up(tw2[df_xu][st_xu] + k) -
                                     up(tw2[df_xu][0] + k)) /
                                    dy_at_w1;
              ufw1(e1 + k) = -rho_in_w1 * visc_m_w1 * dudy_w1;
              const r_def dx_at_w1 = 0.5 * (dxd(tw2[df_xu][0] + k) + dxd(tw2[df_xu][st_xu] + k));
              r_def dvdx_w1 = static_cast<r_def>(gsx) *
                              (static_cast<r_def>(vec_dir[df_yv][st_yv]) * up(tw2[df_yv][st_yv] + k) -
                               up(tw2[df_yv][0] + k)) /
                              dx_at_w1;
              dvdx_w1 = -1.0 * dvdx_w1;
              vfw1(e1 + k) = -rho_in_w1 * visc_m_w1 * dvdx_w1;
            }
            if (fullstress)
              for (int k = 0; k < nlayers; ++k) {
                ufw1(e1 + k) = ufw1(e1 + k) + vfw1(e1 + k);
                vfw1(e1 + k) = ufw1(e1 + k);
              }
            for (int k = 0; k < nlayers; ++k) {
              const r_def day_at_w1 = 0.5 * (dad(tw2[df_yv][0] + k) + dad(tw2[df_yv][st_yv] + k));
              ufw1(e1 + k) = ufw1(e1 + k) * day_at_w1;
              const r_def dax_at_w1 = 0.5 * (dad(tw2[df_xu][0] + k) + dad(tw2[df_xu][st_xu] + k));
              vfw1(e1 + k) = vfw1(e1 + k) * dax_at_w1;
            }
          }
          const int ew = sel_ew(map_2d(cell, 0)), ns = sel_ns(map_2d(cell, 0));
          for (int j = 1; j <= Kokkos::abs(ew) + Kokkos::abs(ns); ++j) {
            const int df = face_from_face_selector(j, ew, ns);
            int sc = 0, grad_sign = 0, wind_sign = 0;
            switch (df) {
              case W: sc = 1; grad_sign = -1; wind_sign = 1; break;
              case S: sc = 2; grad_sign = -1; wind_sign = -1; break;
              case E: sc = 3; grad_sign = 1; wind_sign = 1; break;
              default: sc = 4; grad_sign = 1; wind_sign = -1; break;  // N
            }
            const int fh = map_sh_w2h(cell, df), fw = map_sh_w2(cell, df);
            for (int k = 1; k <= nlayers - 1; ++k) {
              const r_def dwdx = static_cast<r_def>(grad_sign) * (up(tw2[B][sc] + k) - up(tw2[B][0] + k)) / dxs(fw + k);
              wfl(fh + k) = -rsh(fh + k) * vms(fh + k) * dwdx * das(fw + k);
            }
            if (fullstress)
              for (int k = 1; k <= nlayers - 1; ++k) {
                const r_def dz = 0.5 * (dxd(tw2[B][sc] + k) + dxd(tw2[B][0] + k));
                r_def dudz = (up(map_w2(cell, df) + k) - up(map_w2(cell, df) + k - 1)) / dz;
                dudz = static_cast<r_def>(wind_sign) * dudz;
                wfl(fh + k) = wfl(fh + k) - rsh(fh + k) * vms(fh + k) * dudz * das(fw + k);
              }
          }
          if (fullstress) {
            for (int j = 0; j < 2; ++j) {
              const int df = j == 0 ? WB : EB;
              const int e1 = map_w1(cell, df);
              if (ufw1(e1 + 1) != 0.0) continue;
              const int df_w2 = j == 0 ? W : E, sc = j == 0 ? 1 : 3, grad_sign = j == 0 ? -1 : 1;
              for (int k = 1; k <= nlayers - 1; ++k) {
                const r_def daz = 0.5 * (dad(tw2[B][0] + k) + dad(tw2[B][sc] + k));
                const r_def dwdx = static_cast<r_def>(grad_sign) * (up(tw2[B][sc] + k) - up(tw2[B][0] + k)) /
                                   dxs(map_sh_w2(cell, df_w2) + k);
                ufw1(e1 + k) = -rsh(map_sh_w2h(cell, df_w2) + k) * vms(map_sh_w2h(cell, df_w2) + k) * dwdx * daz;
              }
            }
            for (int j = 0; j < 2; ++j) {
              const int df = j == 0 ? SB : NB;
              const int e1 = map_w1(cell, df);
              if (vfw1(e1 + 1) != 0.0) continue;
              const int df_w2 = j == 0 ? S : N, sc = j == 0 ? 2 : 4, grad_sign = j == 0 ? -1 : 1;
              for (int k = 1; k <= nlayers - 1; ++k) {
                const r_def daz = 0.5 * (dad(tw2[B][0] + k) + dad(tw2[B][sc] + k));
                const r_def dwdy = static_cast<r_def>(grad_sign) * (up(tw2[B][sc] + k) - up(tw2[B][0] + k)) /
                                   dxs(map_sh_w2(cell, df_w2) + k);
                vfw1(e1 + k) = -rsh(map_sh_w2h(cell, df_w2) + k) * vms(map_sh_w2h(cell, df_w2) + k) * dwdy * daz;
              }
            }
          }
        });
    uflux_w3.set_dirty();
    vflux_w3.set_dirty();
    uflux_w1.set_dirty();
    vflux_w1.set_dirty();
    wflux_sh_w2h.set_dirty();
  }
  uflux_w3.halo_exchange(1);
  vflux_w3.halo_exchange(1);
  {
    const auto ui = du.data();
    const kernels::ConstData ufw3 = uflux_w3.data(), vfw3 = vflux_w3.data(), ufw1 = uflux_w1.data(),
                             vfw1 = vflux_w1.data(), wfl = wflux_sh_w2h.data(), dj = detj.data(),
                             rwt = rho_in_wth.data(), rh = rho_in_w2h.data(), pid = panel_id.data();
    psy::for_each_cell(
        "divergence_momentum_flux", mesh.last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
          if (size_w3(cell) < 5) return;
          const int cell_panel = static_cast<int>(pid(map_pid(cell, 0)));
          const int ew = sel_ew(map_2d(cell, 0)), ns = sel_ns(map_2d(cell, 0));
          for (int j = 1; j <= Kokkos::abs(ew) + Kokkos::abs(ns); ++j) {
            const int df = face_from_face_selector(j, ew, ns);
            int p = 0, m = 0, b = 0, sc = 0, grad_sign = 0;
            switch (df) {
              case W: p = NW; m = SW; b = WB; sc = 1; grad_sign = -1; break;
              case S: p = SE; m = SW; b = SB; sc = 2; grad_sign = -1; break;
              case E: p = NE; m = SE; b = EB; sc = 3; grad_sign = 1; break;
              default: p = NE; m = NW; b = NB; sc = 4; grad_sign = 1; break;  // N
            }
            const int stencil_panel = static_cast<int>(pid(smap_pid(cell, sc, 0)));
            int rotation = 0, vec_dir_x = 0, vec_dir_y = 0;
            if (cell_panel != stencil_panel) {
              rotation = rotated_panel_neighbour(cell_panel, sc - 1);
              if (rotation == 1) { vec_dir_x = 1; vec_dir_y = -1; }
              if (rotation == -1) { vec_dir_x = -1; vec_dir_y = 1; }
            }
            const int f = map_w2(cell, df), fh = map_w2h(cell, df);
            const int c0 = smap_w3(cell, 0, 0), cs = smap_w3(cell, sc, 0);
            const int ep = map_w1(cell, p), em = map_w1(cell, m), eb = map_w1(cell, b);
            if (df == W || df == E) {
              for (int k = 0; k < nlayers; ++k) {
                const r_def r_volume = 1.0 / dj(f + k) / rh(fh + k);
                const r_def dflux = rotation != 0
                                        ? static_cast<r_def>(grad_sign) *
                                              (static_cast<r_def>(vec_dir_x) * vfw3(cs + k) - ufw3(c0 + k))
                                        : static_cast<r_def>(grad_sign) * (ufw3(cs + k) - ufw3(c0 + k));
                ui(f + k) = -dflux * r_volume;
              }
              for (int k = 0; k < nlayers; ++k) {
                const r_def r_volume = 1.0 / dj(f + k) / rh(fh + k);
                const r_def dflux = ufw1(ep + k) - ufw1(em + k);
                ui(f + k) = ui(f + k) - dflux * r_volume;
              }
              if (fullstress)
                for (int k = 0; k < nlayers; ++k) {
                  const r_def r_volume = 1.0 / dj(f + k) / rh(fh + k);
                  const r_def dflux = ufw1(eb + k + 1) - ufw1(eb + k);
                  ui(f + k) = ui(f + k) - dflux * r_volume;
                }
            } else {
              for (int k = 0; k < nlayers; ++k) {
                const r_def r_volume = 1.0 / dj(f + k) / rh(fh + k);
                const r_def dflux = rotation != 0
                                        ? static_cast<r_def>(grad_sign) *
                                              (static_cast<r_def>(vec_dir_y) * ufw3(cs + k) - vfw3(c0 + k))
                                        : static_cast<r_def>(grad_sign) * (vfw3(cs + k) - vfw3(c0 + k));
                ui(f + k) = dflux * r_volume;
              }
              for (int k = 0; k < nlayers; ++k) {
                const r_def r_volume = 1.0 / dj(f + k) / rh(fh + k);
                const r_def dflux = vfw1(ep + k) - vfw1(em + k);
                ui(f + k) = ui(f + k) + dflux * r_volume;
              }
              if (fullstress)
                for (int k = 0; k < nlayers; ++k) {
                  const r_def r_volume = 1.0 / dj(f + k) / rh(fh + k);
                  const r_def dflux = vfw1(eb + k + 1) - vfw1(eb + k);
                  ui(f + k) = ui(f + k) + dflux * r_volume;
                }
            }
          }
          const int fb = map_w2(cell, B);
          const int he = map_sh_w2h(cell, E), hw = map_sh_w2h(cell, W), hn = map_sh_w2h(cell, N),
                    hs = map_sh_w2h(cell, S);
          for (int k = 1; k <= nlayers - 1; ++k) {
            const r_def dflux = (wfl(he + k) - wfl(hw + k) + wfl(hn + k) - wfl(hs + k));
            ui(fb + k) = -dflux / dj(fb + k) / rwt(map_wt(cell, 0) + k);
          }
        });
    du.set_dirty();
  }
  builtins::inc_X_times_Y(du, da);
}

}  // namespace

void smagorinsky_shear(Model& model, const Field& shear, const Field& u_physics) {
  const Field& dx = dx_at_w2(model, 0);
  const Field& panel_id = model.coordinates.panel_id;
  ops::exchange_if_dirty(u_physics);
  ops::exchange_if_dirty(panel_id);
  const FunctionSpace &wt = shear.fs(), &w2 = u_physics.fs();
  const StencilDofmap &st = w2.stencil_cross(1), &st_pid = panel_id.fs().stencil_cross(1);
  const auto smap = st.dofmap, smap_pid = st_pid.dofmap;
  const auto size = st.local_size;
  const kernels::Dofmap map_wt = wt.dofmap(), map_w2 = w2.dofmap(), map_w3 = model.height_w3.fs().dofmap(),
                        map_pid = panel_id.fs().dofmap();
  const auto sh = shear.data();
  const kernels::ConstData un = u_physics.data(), dxd = dx.data(), hwt = model.height_wth.data(),
                           hw3 = model.height_w3.data(), pid = panel_id.data();
  const int nlayers = wt.nlayers();
  psy::for_each_cell(
      "smagorinsky_shear", wt.mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
        const int b = map_wt(cell, 0);
        if (size(cell) < 5) {
          for (int k = 0; k <= nlayers; ++k) sh(b + k) = 0.0;
          return;
        }
        int tsm[6][5], vec_dir[6][5];
        const int cell_panel = static_cast<int>(pid(map_pid(cell, 0)));
        for (int sc = 0; sc < 5; ++sc) {
          const int stencil_panel = static_cast<int>(pid(smap_pid(cell, sc, 0)));
          const int panel_edge = 10 * cell_panel + stencil_panel;
          const bool first = panel_edge == 41 || panel_edge == 32 || panel_edge == 16 || panel_edge == 25 ||
                             panel_edge == 64 || panel_edge == 53;
          const bool second = panel_edge == 14 || panel_edge == 23 || panel_edge == 61 || panel_edge == 52 ||
                              panel_edge == 46 || panel_edge == 35;
          if (first) {
            tsm[0][sc] = smap(cell, sc, 1); tsm[1][sc] = smap(cell, sc, 2);
            tsm[2][sc] = smap(cell, sc, 3); tsm[3][sc] = smap(cell, sc, 0);
            vec_dir[0][sc] = -1; vec_dir[1][sc] = 1; vec_dir[2][sc] = -1; vec_dir[3][sc] = 1;
          } else if (second) {
            tsm[0][sc] = smap(cell, sc, 3); tsm[1][sc] = smap(cell, sc, 0);
            tsm[2][sc] = smap(cell, sc, 1); tsm[3][sc] = smap(cell, sc, 2);
            vec_dir[0][sc] = 1; vec_dir[1][sc] = -1; vec_dir[2][sc] = 1; vec_dir[3][sc] = -1;
          } else {
            for (int df = 0; df < 4; ++df) {
              tsm[df][sc] = smap(cell, sc, df);
              vec_dir[df][sc] = 1;
            }
          }
          tsm[4][sc] = smap(cell, sc, 4);
          tsm[5][sc] = smap(cell, sc, 5);
          vec_dir[4][sc] = 1;
          vec_dir[5][sc] = 1;
        }
        const auto u = [&](const int df, const int sc, const int k) { return un(tsm[df][sc] + k); };
        const auto vd = [&](const int df, const int sc) { return static_cast<r_def>(vec_dir[df][sc]); };
        const auto idx_w2 = [&](const int k, const int df) { return 1.0 / dxd(map_w2(cell, df) + k); };
        const auto idx2 = [&](const int k) {
          const r_def a = 2.0 / (dxd(map_w2(cell, 0) + k) + dxd(map_w2(cell, 2) + k));
          return a * a;
        };
        const auto idy2 = [&](const int k) {
          const r_def a = 2.0 / (dxd(map_w2(cell, 1) + k) + dxd(map_w2(cell, 3) + k));
          return a * a;
        };
        const auto dz_w3 = [&](const int k) { return hwt(b + k + 1) - hwt(b + k); };
        const auto idz_w3_2 = [&](const int k) {
          const r_def i = 1.0 / dz_w3(k);
          return i * i;
        };
        const int c3 = map_w3(cell, 0);
        const auto idz_wth = [&](const int k) { return 1.0 / (hw3(c3 + k) - hw3(c3 + k - 1)); };
        const auto sq = [](const r_def x) { return x * x; };
        // Fortran stencil cells 1..5 and dofs 1..6 are 0..4 and 0..5 here.
        const auto ssq12_at = [&](const int k) {
          return (sq(idx_w2(k, 1) * (u(0, 0, k) - vd(0, 2) * u(0, 2, k)) -
                     idx_w2(k, 0) * (u(1, 0, k) - vd(1, 1) * u(1, 1, k))) +
                  sq(idx_w2(k, 1) * (u(2, 0, k) - vd(2, 2) * u(2, 2, k)) -
                     idx_w2(k, 2) * (vd(1, 3) * u(1, 3, k) - u(1, 0, k))) +
                  sq(idx_w2(k, 3) * (vd(0, 4) * u(0, 4, k) - u(0, 0, k)) -
                     idx_w2(k, 0) * (u(3, 0, k) - vd(3, 1) * u(3, 1, k))) +
                  sq(idx_w2(k, 3) * (vd(2, 4) * u(2, 4, k) - u(2, 0, k)) -
                     idx_w2(k, 2) * (vd(3, 3) * u(3, 3, k) - u(3, 0, k)))) /
                 4.0;
        };
        r_def ssq12k = ssq12_at(0);
        sh(b) = 0.0;
        for (int k = 1; k <= nlayers - 1; ++k) {
          const int km = k - 1;
          const r_def wp_w3 = (hwt(b + k) - hw3(c3 + km)) / (hw3(c3 + k) - hw3(c3 + km));
          const r_def wm_w3 = (hw3(c3 + k) - hwt(b + k)) / (hw3(c3 + k) - hw3(c3 + km));
          const r_def wp_wth = dz_w3(km) / (dz_w3(km) + dz_w3(k));
          const r_def wm_wth = dz_w3(k) / (dz_w3(km) + dz_w3(k));
          const r_def ssq11 = 2.0 * (wp_w3 * idx2(k) * sq(u(2, 0, k) - u(0, 0, k)) +
                                     wm_w3 * idx2(km) * sq(u(2, 0, km) - u(0, 0, km)));
          const r_def ssq22 = 2.0 * (wp_w3 * idy2(k) * sq(-u(3, 0, k) + u(1, 0, k)) +
                                     wm_w3 * idy2(km) * sq(-u(3, 0, km) + u(1, 0, km)));
          const r_def ssq33 = 2.0 * (wp_wth * idz_w3_2(km) * sq(u(5, 0, km) - u(4, 0, km)) +
                                     wm_wth * idz_w3_2(k) * sq(u(5, 0, k) - u(4, 0, k)));
          const r_def ssq13 = (sq(idz_wth(k) * (u(0, 0, k) - u(0, 0, km)) + idx_w2(k, 0) * (u(4, 0, k) - u(4, 1, k))) +
                               sq(idz_wth(k) * (u(2, 0, k) - u(2, 0, km)) + idx_w2(k, 2) * (u(4, 3, k) - u(4, 0, k)))) /
                              2.0;
          const r_def ssq23 = (sq(idx_w2(k, 3) * (u(4, 4, k) - u(4, 0, k)) - idz_wth(k) * (u(3, 0, k) - u(3, 0, km))) +
                               sq(idx_w2(k, 1) * (u(4, 0, k) - u(4, 2, k)) - idz_wth(k) * (u(1, 0, k) - u(1, 0, km)))) /
                              2.0;
          const r_def ssq12up = ssq12_at(k);
          const r_def ssq12 = wp_w3 * ssq12up + wm_w3 * ssq12k;
          ssq12k = ssq12up;
          const r_def sum_sij = ssq11 + ssq22 + ssq33 + ssq13 + ssq23 + ssq12 + EPS;
          sh(b + k) = Kokkos::sqrt(sum_sij);
        }
        sh(b + nlayers) = 0.0;
      });
  shear.set_dirty();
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
  if (sm.use_geo) throw std::runtime_error("gungho_model port: smag_l_calc = 'UseGeo' is not ported");
  scaled_square_times(pf.visc_h, sm.mix_factor, *delta, pf.shear);
  scaled_square_times(pf.visc_m, sm.mix_factor, *delta, pf.shear);
  const Field& cap = max_diff(model, dt);
  cap_diffusion_coeff(pf.visc_h, cap);
  cap_diffusion_coeff(pf.visc_m, cap);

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
  if (model.settings.physics.write_conservation_diag && use_moisture)
    throw std::runtime_error("gungho_model port: moisture conservation after mixing is not ported");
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
  cap_diffusion_coeff(visc_h, cap);
  cap_diffusion_coeff(visc_m, cap);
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
