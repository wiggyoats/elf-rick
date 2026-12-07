// Transport of the prognostic fields by the wind: ports of gungho's
// transport_controller_mod, wind_precomputations_mod and the method-of-lines
// algorithms, for the configuration the Met Office "linear" tests use.
//
// LFRic runs transport in its own precision, r_tran, which is 64 bits by
// default; the port assumes that and uses the model's fields directly.
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <cstdlib>
#include <limits>
#include <map>
#include <stdexcept>

#include "apps/gungho_model/gungho_model.hpp"
#include "apps/gungho_model/physics.hpp"
#include "apps/gungho_model/semi_implicit.hpp"
#include "infrastructure/fortran_format.hpp"
#include "infrastructure/log.hpp"
#include "infrastructure/psy.hpp"
#include "infrastructure/quadrature.hpp"
#include "science/algorithms.hpp"
#include "science/builtins.hpp"
#include "science/dynamics.hpp"
#include "science/gfortran_matmul.hpp"
#include "apps/gungho_model/ffsl.hpp"
#include "science/kernels.hpp"
#include "science/operators.hpp"

namespace gungho_model {

using namespace lfric;

namespace {
// sort_column_above_kernel: insertion sort of theta in each column above height_to_sort_above.
void sort_column_above(const Field& theta, const Field& height_wth, const r_def height_to_sort_above) {
  const auto& fs = theta.fs();
  const int nlayers = fs.nlayers();
  auto th = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), theta.data());
  const auto h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), height_wth.data());
  for (int cell = 0; cell < fs.mesh().last_edge_cell(); ++cell) {
    const int m = fs.dofmap_host(cell, 0);
    int k_low = nlayers + 1;
    for (int k = 1; k <= nlayers; ++k)
      if (h(m + k) >= height_to_sort_above) {
        k_low = k + 1;
        break;
      }
    for (int k = k_low; k <= nlayers; ++k) {
      const r_def theta_k = th(m + k);
      int kcnt = k;
      while (th(m + kcnt - 1) > theta_k) {
        th(m + kcnt) = th(m + kcnt - 1);
        kcnt = kcnt - 1;
        if (kcnt < k_low) break;
      }
      th(m + kcnt) = theta_k;
    }
  }
  Kokkos::deep_copy(theta.data(), th);
  theta.set_dirty();
}
}  // namespace

namespace {

// Dofs of a lowest-order W2 cell: the faces W, S, E, N, bottom, top.
enum { W2_W = 0, W2_S = 1, W2_E = 2, W2_N = 3, W2_B = 4, W2_T = 5 };

// ---------------------------------------------------------------------------
// Mesh-dependent constants
// ---------------------------------------------------------------------------

}  // namespace

// Port of get_detj_at_w3_fv: the diagonal of the W3 mass matrix.
// The diagonal of the W3 mass matrix (get_mass_matrix_diagonal_fv(W3)).
const Field& get_mm_w3_diag(Model& model) {
  Field& diag = model.transport.mm_w3_diag;
  if (!diag.is_initialised()) {
    diag = Field(model.fs(FsKind::W3), "mm_w3_diag");
    builtins::setval_c(diag, 0.0);
    ops::mm_diagonal(diag, model.constants->mass_matrix(FsKind::W3));
  }
  return diag;
}

const std::array<Field, 3>& get_extended_coordinates(Model& model);

// get_detj_at_w3_r_tran: the mass-matrix diagonal; with the extended mesh,
// det J at each cell centre from the extended coordinates, on owned and halo
// cells (calc_detj_at_w3_code).
const Field& get_detj_at_w3(Model& model) {
  Field& detj = model.transport.detj_at_w3;
  if (!detj.is_initialised()) {
    if (model.settings.transport.panel_edge_treatment != "extended_mesh") {
      detj = get_mm_w3_diag(model);
      return detj;
    }
    Coordinates c = model.coordinates;
    const std::array<Field, 3>& ext = get_extended_coordinates(model);
    for (int d = 0; d < 3; ++d) c.chi[d] = ext[d];
    const auto g = ops::make_geometry(c);
    detj = Field(model.fs(FsKind::W3), "detj_at_w3");
    const FunctionSpace& w3 = detj.fs();
    const std::vector<std::array<r_def, 3>> nodes = {w3.nodal_coords(0)};
    const kernels::Basis basis_chi = c.chi[0].fs().basis_at(nodes, false);
    const kernels::Basis diff_basis_chi = c.chi[0].fs().basis_at(nodes, true);
    const auto d = detj.data();
    const kernels::Dofmap map_w3 = w3.dofmap();
    const int nlayers = w3.nlayers();
    const Mesh& mesh = w3.mesh();
    Kokkos::parallel_for(
        "calc_detj_at_w3", Kokkos::RangePolicy<>(0, mesh.last_halo_cell(mesh.halo_depth())), KOKKOS_LAMBDA(const int cell) {
          const int ipanel = static_cast<int>(g.panel_id(g.map_pid(cell, 0)));
          r_def chi1_e[kernels::max_ndf_chi], chi2_e[kernels::max_ndf_chi], chi3_e[kernels::max_ndf_chi];
          for (int k = 0; k < nlayers; ++k) {
            kernels::gather_chi(g, cell, k, chi1_e, chi2_e, chi3_e);
            r_def jac[3][3], dj;
            coords::pointwise_coordinate_jacobian(g.transform, g.ndf_chi, chi1_e, chi2_e, chi3_e, ipanel, basis_chi,
                                                  diff_basis_chi, 0, jac, dj);
            d(map_w3(cell, 0) + k) = dj;
          }
        });
    detj.set_clean(mesh.halo_depth());
  }
  return detj;
}

namespace {

// The coordinate basis and its derivative at the W2 nodal points.
struct ChiAtW2Nodes {
  kernels::Basis basis, diff_basis;
};
ChiAtW2Nodes chi_at_w2_nodes(const Coordinates& coordinates, const FunctionSpace& w2) {
  std::vector<std::array<r_def, 3>> nodes;
  for (int df = 0; df < w2.ndf(); ++df) nodes.push_back(w2.nodal_coords(df));
  const FunctionSpace& chi = coordinates.chi[0].fs();
  return {chi.basis_at(nodes, false), chi.basis_at(nodes, true)};
}
ChiAtW2Nodes chi_at_w2_nodes(Model& model) { return chi_at_w2_nodes(model.coordinates, *model.fs(FsKind::W2)); }

}  // namespace

// Port of get_detj_at_w2_fv: det J at each W2 node, averaged over the cells
// that share it, for the mesh of the given coordinates and W2 space.
Field compute_detj_at_w2(const Coordinates& coordinates, const std::shared_ptr<const FunctionSpace>& w2) {
  const Field detj(w2, "detj_at_w2");
  const Field multiplicity(w2, "multiplicity_w2");
  const auto g = ops::make_geometry(coordinates);
  const ChiAtW2Nodes b = chi_at_w2_nodes(coordinates, *w2);
  const auto d = detj.data(), m = multiplicity.data();
  const kernels::Dofmap map_w2 = w2->dofmap();
  const int nlayers = w2->nlayers(), ndf_w2 = w2->ndf();
  const Mesh& mesh = w2->mesh();
  const int ncells = mesh.last_halo_cell(1);
  const auto basis = b.basis, diff_basis = b.diff_basis;
  builtins::setval_c(detj, 0.0);
  psy::for_each_cell_coloured(
      "calc_detj_at_w2", mesh, ncells, KOKKOS_LAMBDA(const int cell) {
        kernels::calc_detj_at_w2_code(cell, nlayers, d, g.chi1, g.chi2, g.chi3, g.panel_id, g.transform, ndf_w2,
                                      map_w2, g.ndf_chi, g.map_chi, basis, diff_basis, g.map_pid);
      });
  detj.set_dirty();
  builtins::setval_c(multiplicity, 0.0);
  psy::for_each_cell_coloured(
      "multiplicity", mesh, ncells,
      KOKKOS_LAMBDA(const int cell) { kernels::multiplicity_code(cell, nlayers, m, ndf_w2, map_w2); });
  multiplicity.set_dirty();
  builtins::inc_X_divideby_Y(detj, multiplicity);
  return detj;
}

const Field& get_detj_at_w2(Model& model) {
  Field& detj = model.transport.detj_at_w2;
  if (!detj.is_initialised()) detj = compute_detj_at_w2(model.coordinates, model.fs(FsKind::W2));
  return detj;
}

namespace {

// Port of get_detj_at_w2_above / _below (calc_directional_detj_at_w2_code):
// the averaged field, with each interior vertical face replaced by det J of
// the cell above (direction 1) or below (direction 0) it.
const Field& get_directional_detj_at_w2(Model& model, const int direction) {
  Field& detj = direction == 1 ? model.transport.detj_at_w2_above : model.transport.detj_at_w2_below;
  if (!detj.is_initialised()) {
    const Field& averaged = get_detj_at_w2(model);
    const auto w2 = model.fs(FsKind::W2);
    detj = Field(w2, direction == 1 ? "detj_at_w2_above" : "detj_at_w2_below");
    builtins::setval_X(detj, averaged);
    const auto g = ops::make_geometry(model.coordinates);
    const ChiAtW2Nodes b = chi_at_w2_nodes(model);
    const auto d = detj.data();
    const kernels::Dofmap map_w2 = w2->dofmap();
    const int nlayers = w2->nlayers();
    const Mesh& mesh = w2->mesh();
    const auto basis = b.basis, diff_basis = b.diff_basis;
    const int df = 5 - direction;  // bottom dof for "above", top dof for "below"
    const int k_start = direction, k_end = nlayers - 2 + direction;
    psy::for_each_cell_coloured(
        "calc_directional_detj_at_w2", mesh, mesh.last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
          const int ipanel = static_cast<int>(g.panel_id(g.map_pid(cell, 0)));
          r_def chi1_e[kernels::max_ndf_chi], chi2_e[kernels::max_ndf_chi], chi3_e[kernels::max_ndf_chi];
          for (int k = k_start; k <= k_end; ++k) {
            for (int cdf = 0; cdf < g.ndf_chi; ++cdf) {
              chi1_e[cdf] = g.chi1(g.map_chi(cell, cdf) + k);
              chi2_e[cdf] = g.chi2(g.map_chi(cell, cdf) + k);
              chi3_e[cdf] = g.chi3(g.map_chi(cell, cdf) + k);
            }
            r_def jac[3][3], dj;
            coords::pointwise_coordinate_jacobian(g.transform, g.ndf_chi, chi1_e, chi2_e, chi3_e, ipanel, basis,
                                                  diff_basis, df, jac, dj);
            d(map_w2(cell, df) + k) = dj;
          }
        });
    detj.set_dirty();
  }
  return detj;
}

// Port of select_detj_at_w2 with calculate_detj = 'upwind': the averaged
// det J, except on interior vertical faces where it is taken from the cell
// the wind blows out of (calc_upwind_detj_at_w2_code).
Field select_detj_at_w2(Model& model, const Field& advecting_wind) {
  const auto w2 = model.fs(FsKind::W2);
  const Field detj(w2, "detj_at_w2_transport");
  builtins::setval_X(detj, get_detj_at_w2(model));
  const Field& above = get_directional_detj_at_w2(model, 1);
  const Field& below = get_directional_detj_at_w2(model, 0);
  // As the generated code: owned cells only and no halo exchanges (an
  // exchange of the wind here would replace the annexed values that the
  // transport then reads).
  const auto d = detj.data();
  const kernels::ConstData a = above.data(), b = below.data(), wind = advecting_wind.data();
  const kernels::Dofmap map_w2 = w2->dofmap();
  const int nlayers = w2->nlayers();
  psy::for_each_cell(
      "calc_upwind_detj_at_w2", w2->mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
        for (int k = 1; k <= nlayers - 2; ++k) {
          const int i = map_w2(cell, W2_T) + k;
          const r_def sign = Kokkos::copysign(1.0, wind(i));
          d(i) = 0.5 * (1.0 - sign) * a(i) + 0.5 * (1.0 + sign) * b(i);
        }
      });
  detj.set_dirty();
  return detj;
}

// ---------------------------------------------------------------------------
// The transport controller: what is worked out from the wind once per
// transport step (ports of transport_controller_mod's initialise and of
// wind_precomputations_mod's compute_courant).
// ---------------------------------------------------------------------------

struct TransportController {
  Model& model;
  Field transporting_wind;  // W2: the flux of volume through each face
  r_def dt_substep = 0.0;
  r_def max_lipschitz_3d = 0.0;
  int num_substeps = 1;
  int num_mol_3d_substeps = 1;
  bool courant_computed = false;
};

r_def max_abs(const Field& f) {
  r_def fmin, fmax;
  builtins::field_min_max(f, fmin, fmax);
  return std::max(std::fabs(fmax), std::fabs(fmin));
}

// Port of fv_divergence_3d_code: the net flux out of each cell over its volume.
void fv_divergence_3d(const Field& divergence, const Field& mass_flux, const Field& detj_w3) {
  // No exchange: the generated Fortran makes none here, and one would
  // replace this process's annexed values (Finding 12).
  const auto div = divergence.data();
  const kernels::ConstData flux = mass_flux.data(), detj = detj_w3.data();
  const kernels::Dofmap map_w3 = divergence.fs().dofmap(), map_w2 = mass_flux.fs().dofmap();
  const int nlayers = divergence.fs().nlayers();
  psy::for_each_cell(
      "fv_divergence_3d", divergence.fs().mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
        for (int k = 0; k < nlayers; ++k) {
          const int b = map_w2(cell, W2_B) + k;
          div(map_w3(cell, 0) + k) = (flux(map_w2(cell, W2_E) + k) - flux(map_w2(cell, W2_W) + k) +
                                      flux(map_w2(cell, W2_S) + k) - flux(map_w2(cell, W2_N) + k) + flux(b + 1) -
                                      flux(b)) /
                                     detj(map_w3(cell, 0) + k);
        }
      });
  divergence.set_dirty();
}

TransportController initialise_transport_controller(Model& model, const Field& wind_n, const Field& wind_np1,
                                                    const Stepper stepper, const bool cheap_update_step = false) {
  const Settings& s = model.settings;
  TransportController tc{model, Field(wind_n.fs_ptr(), "transporting_wind")};
  // The stage's time step: the whole step, or 2 gamma dt and (1 - 2 gamma) dt
  // for the TR and BDF2 stages of TR-BDF2.
  r_def dt_rtran = s.dt;
  if (stepper == Stepper::tr) dt_rtran = 2.0 * tr_gamma * dt_rtran;
  if (stepper == Stepper::bdf2) dt_rtran = (1.0 - 2.0 * tr_gamma) * dt_rtran;
  tc.dt_substep = dt_rtran;
  if (cheap_update_step) {
    // The cheap update: half the change in wind since the last transport.
    builtins::X_minus_Y(tc.transporting_wind, wind_np1, wind_n);
    builtins::inc_a_times_X(0.5, tc.transporting_wind);
  } else if (stepper == Stepper::rk) {
    // Runge-Kutta stepping transports with the wind at the start of the stage.
    builtins::setval_X(tc.transporting_wind, wind_n);
  } else if (stepper == Stepper::bdf2) {
    // The BDF2 stage transports with the latest estimate of the end wind.
    builtins::setval_X(tc.transporting_wind, wind_np1);
  } else {
    // Semi-implicit: the mean of the winds at the start and (latest estimate
    // of the) end of the step.
    builtins::X_plus_Y(tc.transporting_wind, wind_np1, wind_n);
    builtins::inc_a_times_X(0.5, tc.transporting_wind);
  }

  // The 3D Lipschitz number: the divergence of the wind times the time step.
  const Field lipschitz_3d(model.fs(FsKind::W3), "lipschitz_3d");
  fv_divergence_3d(lipschitz_3d, tc.transporting_wind, get_detj_at_w3(model));
  builtins::inc_a_times_X(dt_rtran, lipschitz_3d);
  r_def min_lipschitz, max_lipschitz_3d;
  builtins::field_min_max(lipschitz_3d, min_lipschitz, max_lipschitz_3d);
  log_event("Transport: max 3D Lipschitz " + fortran_e(max_lipschitz_3d, 16, 8));
  tc.max_lipschitz_3d = max_lipschitz_3d;
  if (Logger::instance().at_level(LogLevel::Debug) || max_lipschitz_3d > 0.5)
    print_field_min_max(lipschitz_3d, "lipschitz_3d", LogLevel::Info);
  return tc;
}

// The end of transport_controller%initialise, after any Watkins adjustment:
// the debug-only Lipschitz diagnostics of the reference splitting and the
// number of substeps.
void finish_transport_controller(Model& model, const TransportController& tc) {
  if (!Logger::instance().at_level(LogLevel::Debug)) return;
  const NamelistTransport& t = model.settings.transport;
  lipschitz_diag(model, t.splitting[t.index_of("density")], tc.transporting_wind, tc.dt_substep, LogLevel::Debug);
  log_event("Transport: Number of transport substeps:    1");
}

// Port of vert_dep_dist_ffsl_code: how many cells (and what fraction of one)
// the flux through each vertical face empties in one step.
void vert_dep_dist_ffsl(const Field& dep_dist_z, const Field& wind, const Field& detj_w3) {
  const auto dep = dep_dist_z.data();
  const kernels::ConstData w = wind.data(), detj = detj_w3.data();
  const kernels::Dofmap map_w2 = wind.fs().dofmap(), map_w3 = detj_w3.fs().dofmap();
  const int nlayers = wind.fs().nlayers();
  const Mesh& mesh = wind.fs().mesh();
  // dep_dist_z is held on the W2 field's vertical dofs: face k of a column
  // is at map_w2(cell, bottom) + k.
  psy::for_each_cell(
      "vert_dep_dist_ffsl", mesh.last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
        const int base = map_w2(cell, W2_B), w3 = map_w3(cell, 0);
        dep(base) = 0.0;
        for (int k = 1; k <= nlayers - 1; ++k) {
          const r_def flux_face_k = w(base + k);
          const int max_num_cells = flux_face_k >= 0.0 ? k : nlayers - k;
          const int offset = flux_face_k >= 0.0 ? 0 : -1;
          const int sign_flux = flux_face_k >= 0.0 ? 1 : -1;
          int num_int_cells = 0;
          r_def running_flux_k = 0.0;
          for (int j = 1; j <= max_num_cells; ++j) {
            const int cell_idx = w3 + k - sign_flux * j + offset;
            if (running_flux_k + detj(cell_idx) > Kokkos::fabs(flux_face_k)) break;
            running_flux_k = running_flux_k + detj(cell_idx);
            num_int_cells = num_int_cells + 1;
          }
          const r_def frac_flux_face_k = sign_flux * (Kokkos::fabs(flux_face_k) - running_flux_k);
          int cell_idx = w3 + k - sign_flux * (num_int_cells + 1) + offset;
          cell_idx = cell_idx < w3 ? w3 : (cell_idx > w3 + nlayers - 1 ? w3 + nlayers - 1 : cell_idx);
          const r_def frac_dep_dist = frac_flux_face_k / detj(cell_idx);
          dep(base + k) = static_cast<r_def>(sign_flux * num_int_cells) + frac_dep_dist;
        }
        dep(base + nlayers) = 0.0;
      });
}

// Port of compute_courant: Courant numbers of the transporting wind, logged,
// and the number of method-of-lines substeps they call for.
MolCourant mol_courant(Model& model, const Field& wind_3d, const r_def dt_substep, const Field* wind_n = nullptr,
                       const Field* wind_np1 = nullptr);

// LFRIC_TRACE: a bit-exact hash of a field's owned values (as semi_implicit.cpp's).
void xh(const std::string& name, const Field& f) {
  if (!trace_enabled()) return;
  const auto d = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), f.data());
  std::uint64_t h = 0;
  for (int i = 0; i < f.fs().last_dof_owned(); ++i) {
    std::uint64_t bits;
    std::memcpy(&bits, &d(i), sizeof bits);
    const int r = (i + 1) % 64;
    h ^= r == 0 ? bits : (bits << r) | (bits >> (64 - r));
  }
  char buf[32];
  std::snprintf(buf, sizeof buf, "%016llX", static_cast<unsigned long long>(h));
  log_event("DBG " + name + " " + buf);
  if (std::getenv("LFRIC_DUMP_XH")) {
    std::FILE* out = std::fopen(("p_" + name + ".bin").c_str(), "wb");
    std::fwrite(d.data(), sizeof(r_def), f.fs().last_dof_owned(), out);
    std::fclose(out);
  }
}

void compute_courant(TransportController& tc) {
  const MolCourant c = mol_courant(tc.model, tc.transporting_wind, tc.dt_substep);
  const r_def eps_r_tran = 2.220446049250313e-16;
  tc.num_mol_3d_substeps = 1 + static_cast<int>(c.max_3d / (tc.model.settings.transport.cfl_mol_3d_stab + eps_r_tran));
  tc.courant_computed = true;
}

// The Courant numbers of wind_precomputations%compute_courant: the largest
// horizontal, vertical and total, logged.
MolCourant mol_courant(Model& model, const Field& wind_3d, const r_def dt_substep, const Field* wind_n,
                       const Field* wind_np1) {
  const NamelistTransport& t = model.settings.transport;
  const auto w2 = model.fs(FsKind::W2);
  const auto w3 = model.fs(FsKind::W3);
  const Field detj_at_w2_transport = select_detj_at_w2(model, wind_3d);
  struct {
    r_def dt_substep;
  } tc{dt_substep};

  const Field courant_3d(w2, "courant_3d");
  xh("twind", wind_3d);
  xh("detj_w2t", detj_at_w2_transport);
  builtins::X_divideby_Y(courant_3d, wind_3d, detj_at_w2_transport);
  builtins::inc_a_times_X(tc.dt_substep, courant_3d);

  if (model.k_h > 0 || model.k_v > 0) {
    // Above lowest order: split_w2_field_kernel copies W2 dof j to W2H dof j
    // (j < ndf_w2h) and the following dofs to W2V, and the maxima are taken
    // from those fields (no calc_max_cfl).
    if (t.max_vert_cfl_calc != "uniform")
      throw std::runtime_error("gungho_model port: above lowest order only max_vert_cfl_calc = 'uniform' is ported");
    const auto w2h = model.fs(FsKind::W2H), w2v = model.fs(FsKind::W2V);
    const Field hori(w2h, "courant_hori"), vert(w2v, "courant_vert");
    {
      const auto hd = hori.data(), vd = vert.data();
      const kernels::ConstData c3 = courant_3d.data();
      const kernels::Dofmap map_w2 = w2->dofmap(), map_h = w2h->dofmap(), map_v = w2v->dofmap();
      const int nlayers = w2->nlayers(), ndf_h = w2h->ndf(), ndf_v = w2v->ndf();
      psy::for_each_cell(
          "split_w2_field", w2->mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
            for (int df = 0; df < ndf_h; ++df)
              for (int k = 0; k < nlayers; ++k) hd(map_h(cell, df) + k) = c3(map_w2(cell, df) + k);
            for (int df = 0; df < ndf_v; ++df)
              for (int k = 0; k < nlayers; ++k) vd(map_v(cell, df) + k) = c3(map_w2(cell, ndf_h + df) + k);
          });
      hori.set_dirty();
      vert.set_dirty();
    }
    const r_def max_courant_vert = max_abs(vert), max_courant_hori = max_abs(hori);
    const r_def max_courant_3d = std::max(max_courant_hori, max_courant_vert);
    log_event("Transport: max horizontal MoL Courant " + fortran_e(max_courant_hori, 16, 8));
    log_event("Transport: max vertical MoL Courant " + fortran_e(max_courant_vert, 16, 8));
    log_event("Transport: max total MoL Courant " + fortran_e(max_courant_3d, 16, 8));
    return MolCourant{true, max_courant_hori, max_courant_vert, max_courant_3d};
  }

  // The vertical Courant number, on the vertical faces of courant_vert.
  const Field courant_vert(w2, "courant_vert");
  builtins::setval_c(courant_vert, 0.0);
  r_def max_courant_vert = 0.0;
  if (t.max_vert_cfl_calc == "dep_point") {
    // From the vertical departure distance (calc_vert_dep_pts, time-averaged
    // wind: at this point both winds are the transporting wind).
    if (model.settings.departure_vertical_method != "timeaverage")
      throw std::runtime_error("gungho_model port: only the 'timeaverage' vertical departure method is ported");
    // calc_vert_dep_pts averages the winds at the start and end of the step
    // the precomputations were given (both the transporting wind when only it
    // is known; not so for the cheap update, which transports with half their
    // difference).
    const Field vert_wind(w2, "vert_wind");
    builtins::setval_X(vert_wind, wind_n ? *wind_n : wind_3d);
    builtins::inc_X_plus_Y(vert_wind, wind_np1 ? *wind_np1 : wind_3d);
    builtins::inc_a_times_X(0.5, vert_wind);
    builtins::inc_a_times_X(tc.dt_substep, vert_wind);
    vert_dep_dist_ffsl(courant_vert, vert_wind, get_detj_at_w3(model));
  } else if (t.max_vert_cfl_calc == "uniform") {
    builtins::setval_X(courant_vert, courant_3d);
  } else {
    throw std::runtime_error("gungho_model port: unknown max_vert_cfl_calc");
  }
  {
    // The largest magnitude over the vertical faces only.
    const kernels::ConstData cv = courant_vert.data();
    const kernels::Dofmap map_w2 = w2->dofmap();
    const int nlayers = w2->nlayers();
    r_def vmin = 0.0, vmax = 0.0;
    const auto host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), cv);
    bool first = true;
    for (int cell = 0; cell < w2->mesh().last_edge_cell(); ++cell)
      for (int k = 0; k <= nlayers; ++k) {
        const r_def v = host(w2->dofmap_host(cell, W2_B) + k);
        if (first) {
          vmin = vmax = v;
          first = false;
        }
        vmin = v < vmin ? v : vmin;
        vmax = v > vmax ? v : vmax;
      }
    vmin = parallel::global_min(vmin);
    vmax = parallel::global_max(vmax);
    max_courant_vert = std::max(std::fabs(vmax), std::fabs(vmin));
    (void)map_w2;
  }

  // calc_max_cfl_code: per cell, the sum of the largest Courant number in
  // each direction.
  const Field sum_courant_3d(w3, "sum_courant_3d"), sum_courant_hori(w3, "sum_courant_hori");
  ops::exchange_if_dirty(courant_3d);
  {
    const auto s3 = sum_courant_3d.data(), sh = sum_courant_hori.data();
    const kernels::ConstData h = courant_3d.data(), v = courant_vert.data();
    const kernels::Dofmap map_w2 = w2->dofmap(), map_w3 = w3->dofmap();
    const int nlayers = w2->nlayers();
    psy::for_each_cell(
        "calc_max_cfl", w3->mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
          for (int k = 0; k < nlayers; ++k) {
            const r_def hw = Kokkos::fabs(h(map_w2(cell, W2_W) + k)), he = Kokkos::fabs(h(map_w2(cell, W2_E) + k));
            const r_def hs = Kokkos::fabs(h(map_w2(cell, W2_S) + k)), hn = Kokkos::fabs(h(map_w2(cell, W2_N) + k));
            const r_def vb = Kokkos::fabs(v(map_w2(cell, W2_B) + k)), vt = Kokkos::fabs(v(map_w2(cell, W2_B) + k + 1));
            const r_def max_cfl_h = (hw > he ? hw : he) + (hs > hn ? hs : hn);
            const r_def max_cfl_v = vb > vt ? vb : vt;
            s3(map_w3(cell, 0) + k) = max_cfl_h + max_cfl_v;
            sh(map_w3(cell, 0) + k) = max_cfl_h;
          }
        });
    sum_courant_3d.set_dirty();
    sum_courant_hori.set_dirty();
  }
  const r_def max_courant_hori = max_abs(sum_courant_hori);
  const r_def max_courant_3d = max_abs(sum_courant_3d);
  log_event("Transport: max horizontal MoL Courant " + fortran_e(max_courant_hori, 16, 8));
  log_event("Transport: max vertical MoL Courant " + fortran_e(max_courant_vert, 16, 8));
  log_event("Transport: max total MoL Courant " + fortran_e(max_courant_3d, 16, 8));
  return MolCourant{true, max_courant_hori, max_courant_vert, max_courant_3d};
}

int get_number_mol_substeps(TransportController& tc) {
  if (!tc.courant_computed) compute_courant(tc);
  return tc.num_mol_3d_substeps;
}

// ---------------------------------------------------------------------------
// Reconstruction weights (ports of poly2d_flux_coeffs_kernel_mod,
// poly_helper_functions_mod and poly1d_vert_flux_coeffs_kernel_mod)
// ---------------------------------------------------------------------------

using Vec3 = std::array<r_def, 3>;

Vec3 cross_product(const Vec3& x, const Vec3& y) {
  return {x[1] * y[2] - x[2] * y[1], x[2] * y[0] - x[0] * y[2], x[0] * y[1] - x[1] * y[0]};
}
r_def dot_product(const Vec3& x, const Vec3& y) {
  r_def s = 0.0;
  for (int i = 0; i < 3; ++i) s = s + x[i] * y[i];
  return s;
}
r_def magnitude(const Vec3& x) { return std::sqrt(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]); }

// Port of local_distance_2d on the sphere: the position of x1 relative to x0
// in a local plane, with xn fixing the first axis.
std::array<r_def, 2> local_distance_2d(const Vec3& x0, const Vec3& x1, const Vec3& xn, const bool spherical = true,
                                       const r_def domain_x = 0.0, const r_def domain_y = 0.0) {
  if (!spherical) {
    // Planar: the displacement, across the periodic boundary where that is
    // shorter, in the frame of xn.
    Vec3 dx = {x1[0] - x0[0], x1[1] - x0[1], x1[2] - x0[2]};
    if (std::fabs(dx[0]) > 0.5 * domain_x) dx[0] = dx[0] - std::copysign(1.0, dx[0]) * domain_x;
    if (std::fabs(dx[1]) > 0.5 * domain_y) dx[1] = dx[1] - std::copysign(1.0, dx[1]) * domain_y;
    return {-dx[0] * xn[1] + dx[1] * xn[0], -dx[1] * xn[1] + dx[0] * xn[0]};
  }
  const r_def eps = 2.220446049250313e-16;
  const r_def m0 = magnitude(x0), m1 = magnitude(x1);
  const Vec3 y0 = {x0[0] / m0, x0[1] / m0, x0[2] / m0}, y1 = {x1[0] / m1, x1[1] / m1, x1[2] / m1};
  Vec3 xn1 = cross_product(y0, y1);
  const r_def mag = magnitude(xn1);
  if (mag > eps) xn1 = {xn1[0] / mag, xn1[1] / mag, xn1[2] / mag};
  const r_def sinth = dot_product(y0, cross_product(xn, xn1));
  const r_def costh = dot_product(xn, xn1);
  return {std::asin(mag) * costh, std::asin(mag) * sinth};
}

// x**n for the small whole powers the monomials use, as the Fortran does it.
r_def int_power(const r_def x, const int n) {
  r_def y = (n % 2) ? x : 1.0, base = x;
  for (int m = n >> 1; m > 0; m >>= 1) {
    base = base * base;
    if (m % 2) y = y * base;
  }
  return y;
}

// The monomials x^px y^py of degree up to `order`, in LFRic's order.
std::vector<r_def> monomials(const std::array<r_def, 2>& xx, const int nmonomial) {
  std::vector<r_def> fn(nmonomial);
  int px = 0, py = 0;
  for (int m = 0; m < nmonomial; ++m) {
    if (px == 0 && py == 0)
      fn[m] = 1.0;
    else if (px == 0)
      fn[m] = int_power(xx[1], py);
    else if (py == 0)
      fn[m] = int_power(xx[0], px);
    else
      fn[m] = int_power(xx[0], px) * int_power(xx[1], py);
    px = px - 1;
    py = py + 1;
    if (px < 0) {
      px = py;
      py = 0;
    }
  }
  return fn;
}

// Port of buildadvcoeff: turn the integrals of each monomial over each stencil
// cell into the weights of the constrained least-squares polynomial fit.
void buildadvcoeff(gfortran::Matrix& int_monomial, const int ns, const int nmonomial) {
  const int nm = nmonomial + 1;
  gfortran::Matrix l = int_monomial, lt(nmonomial, std::vector<r_def>(ns));
  for (int i = 0; i < ns; ++i)
    for (int j = 0; j < nmonomial; ++j) lt[j][i] = l[i][j];
  const gfortran::Matrix ltl = gfortran::matmul(lt, l);
  r_def m[kernels::max_ndf_local][kernels::max_ndf_local], minv[kernels::max_ndf_local][kernels::max_ndf_local];
  if (nm > kernels::max_ndf_local) throw std::runtime_error("buildadvcoeff: polynomial order too high");
  for (int i = 0; i < nmonomial; ++i) {
    for (int j = 0; j < nmonomial; ++j) m[i][j] = ltl[i][j];
    m[i][nmonomial] = lt[i][0];
    m[nmonomial][i] = l[0][i];
  }
  m[nmonomial][nmonomial] = 0.0;
  kernels::matrix_invert_lu(m, minv, nm);
  gfortran::Matrix r(nm, std::vector<r_def>(ns, 0.0)), minv_m(nm, std::vector<r_def>(nm));
  for (int i = 0; i < nmonomial; ++i) r[i] = lt[i];
  r[nmonomial][0] = 1.0;
  for (int i = 0; i < nm; ++i)
    for (int j = 0; j < nm; ++j) minv_m[i][j] = minv[i][j];
  const gfortran::Matrix q = gfortran::matmul(minv_m, r);
  for (int i = 0; i < ns; ++i)
    for (int j = 0; j < nmonomial; ++j) int_monomial[i][j] = q[j][i];
}

// Host copies of the coordinate fields, with the conversion of a point to
// Cartesian coordinates the coefficient kernels use (chir2xyz).
struct HostGeometry {
  Kokkos::View<r_def*, Kokkos::HostSpace> chi1, chi2, chi3, panel;
  bool xyz;
  explicit HostGeometry(const Coordinates& c)
      : chi1(Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), c.chi[0].data())),
        chi2(Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), c.chi[1].data())),
        chi3(Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), c.chi[2].data())),
        panel(Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), c.panel_id.data())),
        xyz(c.transform.xyz) {
    if (!c.transform.xyz && c.transform.to_stretch)
      throw std::runtime_error("gungho_model port: stretched meshes are not ported");
  }
  Vec3 chir2xyz(const Vec3& chi, const int ipanel) const {
    if (xyz) return chi;
    Vec3 out;
    coords::alphabetar2xyz(chi[0], chi[1], chi[2], ipanel, out[0], out[1], out[2]);
    return out;
  }
};

}  // namespace

// Port of extend_chi_field_code (get_extended_coordinates): the coordinates
// with every halo cell in another panel moved into the panel of this
// process's first cell, continuing that panel across the edge.
const std::array<Field, 3>& get_extended_coordinates(Model& model) {
  std::array<Field, 3>& ext = model.transport.extended_chi;
  if (ext[0].is_initialised()) return ext;
  const Coordinates& c = model.coordinates;
  if (c.transform.xyz) throw std::runtime_error("Extended coordinates only implemented for native coord_system option");
  for (const Field& chi : c.chi) ops::exchange_if_dirty(chi);
  ops::exchange_if_dirty(c.panel_id);
  const FunctionSpace& wx = c.chi[0].fs();
  const FunctionSpace& pid = c.panel_id.fs();
  const auto chi1 = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), c.chi[0].data());
  const auto chi2 = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), c.chi[1].data());
  const auto chi3 = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), c.chi[2].data());
  const auto panel = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), c.panel_id.data());
  std::vector<r_def> a(chi1.data(), chi1.data() + chi1.extent(0)), b(chi2.data(), chi2.data() + chi2.extent(0)),
      r(chi3.data(), chi3.data() + chi3.extent(0));
  const Mesh& mesh = wx.mesh();
  const int nlayers = wx.nlayers(), ndf = wx.ndf();
  const int owned_panel = static_cast<int>(panel(0));
  for (int cell = 0; cell < mesh.last_halo_cell(mesh.halo_depth()); ++cell) {
    const int halo_panel = static_cast<int>(panel(pid.dofmap_host(cell, 0)));
    if (halo_panel == owned_panel) continue;
    std::vector<r_def> alpha_halo(ndf), beta_halo(ndf), alpha_owned(ndf), beta_owned(ndf), alpha_e(ndf), beta_e(ndf);
    for (int df = 0; df < ndf; ++df) {
      alpha_halo[df] = a[wx.dofmap_host(cell, df)];
      beta_halo[df] = b[wx.dofmap_host(cell, df)];
      r_def x, y, z, h;
      coords::alphabetar2xyz(alpha_halo[df], beta_halo[df], 1.0, halo_panel, x, y, z);
      coords::xyz2alphabetar(x, y, z, owned_panel, alpha_owned[df], beta_owned[df], h);
    }
    switch (10 * owned_panel + halo_panel) {
      case 12: case 21: case 36: case 45: case 54: case 63: alpha_e = alpha_owned; beta_e = beta_halo; break;
      case 15: case 26: case 34: case 43: case 51: case 62: alpha_e = alpha_halo; beta_e = beta_owned; break;
      case 14: case 23: case 35: case 46: case 52: case 61: beta_e = alpha_halo; alpha_e = alpha_owned; break;
      case 16: case 25: case 32: case 41: case 53: case 64: alpha_e = beta_halo; beta_e = beta_owned; break;
      default: throw std::runtime_error("Invalid panel edge");
    }
    for (int df = 0; df < ndf; ++df)
      for (int k = 0; k < nlayers; ++k) {
        a[wx.dofmap_host(cell, df) + k] = alpha_e[df];
        b[wx.dofmap_host(cell, df) + k] = beta_e[df];
      }
  }
  const std::vector<r_def>* src[3] = {&a, &b, &r};
  for (int d = 0; d < 3; ++d) {
    ext[d] = Field(c.chi[d].fs_ptr(), "extended_chi");
    const auto h = Kokkos::create_mirror_view(ext[d].data());
    for (std::size_t i = 0; i < h.extent(0); ++i) h(i) = (*src[d])[i];
    Kokkos::deep_copy(ext[d].data(), h);
    ext[d].set_clean(mesh.halo_depth());  // the halo holds the extended values: never exchange them
  }
  return ext;
}

namespace {

// Port of initialise_remap_on_extended_mesh (init_remap_on_extended_mesh_code,
// linear remap): for each halo cell in another panel, the two cells of the
// halo panel, along the line through it in the direction that crosses the
// edge, nearest its extended position, and the linear interpolation
// weights.
void init_remap_on_extended_mesh(Model& model) {
  TransportConstants& tc = model.transport;
  if (tc.ext_remap_weights.extent(0) != 0) return;
  if (model.settings.transport.panel_edge_high_order)
    throw std::runtime_error("gungho_model port: only the linear extended-mesh remap is ported");
  constexpr int ext_mesh_stencil_depth = 6;
  const Coordinates& c = model.coordinates;
  const std::array<Field, 3>& ext = get_extended_coordinates(model);
  const FunctionSpace& wx = c.chi[0].fs();
  const FunctionSpace& pid = c.panel_id.fs();
  const Mesh& mesh = wx.mesh();
  const FunctionSpace& w3 = *model.fs(FsKind::W3);
  const auto basis = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), wx.basis_at({w3.nodal_coords(0)}, false));
  const auto chi1 = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), c.chi[0].data());
  const auto chi2 = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), c.chi[1].data());
  const auto chi3 = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), c.chi[2].data());
  const auto e1 = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), ext[0].data());
  const auto e2 = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), ext[1].data());
  const auto panel = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), c.panel_id.data());
  const Stencil2D& swx = wx.stencil_cross2d(ext_mesh_stencil_depth);
  const Stencil2D& spid = pid.stencil_cross2d(ext_mesh_stencil_depth);
  const auto wx_map = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), swx.dofmap);
  const auto wx_size = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), swx.size);
  const auto pid_map = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), spid.dofmap);
  const auto pid_size = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), spid.size);
  const int ndf = wx.ndf(), ncells = mesh.last_halo_cell(mesh.halo_depth());
  const auto w3_map = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), w3.stencil_cross2d(ext_mesh_stencil_depth).dofmap);
  std::map<int, int> w3_cell;  // W3 column start -> local cell
  for (int cl = 0; cl < mesh.ncells_2d_with_ghost(); ++cl) w3_cell[w3.dofmap_host(cl, 0)] = cl;
  Kokkos::View<r_def**> weights("ext_remap_weights", ncells, 2);
  Kokkos::View<int**> srcs("ext_remap_src", ncells, 2);
  const auto wh = Kokkos::create_mirror_view(weights);
  const auto sh = Kokkos::create_mirror_view(srcs);
  const int owned_panel = static_cast<int>(panel(0));
  const r_def large = std::numeric_limits<r_def>::max();
  for (int cell = 0; cell < ncells; ++cell) {
    wh(cell, 0) = 1.0;
    wh(cell, 1) = 0.0;
    sh(cell, 0) = sh(cell, 1) = -1;  // no remap: the cell's own values
    if (cell < mesh.last_edge_cell()) continue;
    const int halo_panel = static_cast<int>(panel(pid.dofmap_host(cell, 0)));
    if (halo_panel == owned_panel) continue;
    const int panel_edge = 10 * owned_panel + halo_panel;
    int interp_dir = 0;  // 0 alpha, 1 beta
    switch (panel_edge) {
      case 15: case 16: case 25: case 26: case 32: case 34: case 41: case 43: case 51: case 53: case 62: case 64:
        interp_dir = 0; break;
      default: interp_dir = 1;
    }
    int alpha_dir = 0, beta_dir = 1;  // branches (W, S, E, N = 0..3)
    switch (panel_edge) {
      case 14: case 16: case 23: case 25: case 32: case 35: case 41: case 46: case 52: case 53: case 61: case 64:
        alpha_dir = 1; beta_dir = 0; break;
      default: break;
    }
    const int dir = interp_dir == 0 ? alpha_dir : beta_dir;
    // The 1D stencil: one branch, then the opposite one without its centre.
    const auto wx_dof = [&](const int branch, const int n, const int df) { return wx_map(cell, branch, n, df); };
    std::vector<std::vector<int>> cells_wx;  // dofs of each stencil cell
    std::vector<int> cells_pid;
    for (int n = 0; n < wx_size(cell, dir); ++n) {
      std::vector<int> d(ndf);
      for (int df = 0; df < ndf; ++df) d[df] = wx_dof(dir, n, df);
      cells_wx.push_back(d);
    }
    for (int n = 1; n < wx_size(cell, dir + 2); ++n) {
      std::vector<int> d(ndf);
      for (int df = 0; df < ndf; ++df) d[df] = wx_dof(dir + 2, n, df);
      cells_wx.push_back(d);
    }
    for (int n = 0; n < pid_size(cell, dir); ++n) cells_pid.push_back(pid_map(cell, dir, n, 0));
    for (int n = 1; n < pid_size(cell, dir + 2); ++n) cells_pid.push_back(pid_map(cell, dir + 2, n, 0));
    const int ncells_in_stencil = static_cast<int>(cells_wx.size());
    r_def abh[3] = {0.0, 0.0, 0.0};
    for (int df = 0; df < ndf; ++df) {
      abh[0] = abh[0] + e1(wx.dofmap_host(cell, df)) * basis(0, df, 0);
      abh[1] = abh[1] + e2(wx.dofmap_host(cell, df)) * basis(0, df, 0);
    }
    const r_def x0 = abh[interp_dir];
    std::vector<r_def> x1(ncells_in_stencil), dx(ncells_in_stencil);
    for (int n = 0; n < ncells_in_stencil; ++n) {
      const int pn = static_cast<int>(panel(cells_pid[n]));
      if (halo_panel != pn) {
        x1[n] = large;
      } else {
        r_def p[3] = {0.0, 0.0, 0.0};
        for (int df = 0; df < ndf; ++df) {
          p[0] = p[0] + chi1(cells_wx[n][df]) * basis(0, df, 0);
          p[1] = p[1] + chi2(cells_wx[n][df]) * basis(0, df, 0);
          p[2] = p[2] + chi3(cells_wx[n][df]) * basis(0, df, 0);
        }
        p[2] = p[2] + 1.0;
        r_def x, y, z;
        coords::alphabetar2xyz(p[0], p[1], p[2], pn, x, y, z);
        coords::xyz2alphabetar(x, y, z, owned_panel, p[0], p[1], p[2]);
        x1[n] = p[interp_dir];
      }
    }
    for (int n = 0; n < ncells_in_stencil; ++n) dx[n] = std::fabs(x1[n] - x0);
    const auto minloc = [&]() {
      int best = 0;
      for (int n = 1; n < ncells_in_stencil; ++n)
        if (dx[n] < dx[best]) best = n;
      return best;
    };
    const int id1 = minloc();
    dx[id1] = large;
    const int id2 = minloc();
    wh(cell, 0) = (x0 - x1[id2]) / (x1[id1] - x1[id2]);
    wh(cell, 1) = (x0 - x1[id1]) / (x1[id2] - x1[id1]);
    // The source cells (as local cell ids, so the remap serves any space).
    const auto cell_of = [&](const int id) {
      const int w3dof = id < wx_size(cell, dir) ? w3_map(cell, dir, id, 0) : w3_map(cell, dir + 2, id - wx_size(cell, dir) + 1, 0);
      return w3_cell.at(w3dof);
    };
    sh(cell, 0) = cell_of(id1);
    sh(cell, 1) = cell_of(id2);
  }
  Kokkos::deep_copy(weights, wh);
  Kokkos::deep_copy(srcs, sh);
  tc.ext_remap_weights = weights;
  tc.ext_remap_src = srcs;
}

// Port of remap_on_extended_mesh (remap_on_extended_mesh_code, linear, no
// limiter): a copy of the field whose halo cells, to the given depth, in
// another panel take the values interpolated onto their extended positions.
Field remap_on_extended_mesh(Model& model, const Field& field, const int depth_in) {
  init_remap_on_extended_mesh(model);
  const FunctionSpace& fs = field.fs();
  fs.stencil_cross2d(6);  // the field's own 2D stencil, which LFRic builds here (and warns about)
  const Mesh& mesh = fs.mesh();
  const int depth = std::min(depth_in, mesh.halo_depth());
  if (field.is_dirty(mesh.halo_depth())) field.halo_exchange(mesh.halo_depth());
  const Field remap(field.fs_ptr(), "remap_field");
  builtins::setval_X(remap, field);
  remap.halo_exchange(mesh.halo_depth());
  const auto out = remap.data();
  const kernels::ConstData in = field.data();
  const Kokkos::View<const r_def**> w = model.transport.ext_remap_weights;
  const Kokkos::View<const int**> src = model.transport.ext_remap_src;
  const kernels::Dofmap map = fs.dofmap();
  const int nl = (fs.nlayers() - 1) + (fs.ndf() - 1);
  Kokkos::parallel_for(
      "remap_on_extended_mesh", Kokkos::RangePolicy<>(mesh.last_edge_cell(), mesh.last_halo_cell(depth)),
      KOKKOS_LAMBDA(const int cell) {
        if (src(cell, 0) < 0) return;
        const int i0 = map(src(cell, 0), 0), i1 = map(src(cell, 1), 0), o = map(cell, 0);
        for (int k = 0; k <= nl; ++k) out(o + k) = w(cell, 0) * in(i0 + k) + w(cell, 1) * in(i1 + k);
      });
  return remap;
}

// Port of local_distance_1d: the signed distance of x1 from x0 along the
// line through the two cell centres (xn is its normal).
r_def local_distance_1d(const Vec3& x0, const Vec3& x1, const Vec3& xn, const r_def domain_x, const r_def domain_y,
                        const bool spherical) {
  if (spherical) {
    const r_def eps = 2.220446049250313e-16;
    const r_def m0 = std::sqrt(x0[0] * x0[0] + x0[1] * x0[1] + x0[2] * x0[2]);
    const r_def m1 = std::sqrt(x1[0] * x1[0] + x1[1] * x1[1] + x1[2] * x1[2]);
    const Vec3 y0 = {x0[0] / m0, x0[1] / m0, x0[2] / m0}, y1 = {x1[0] / m1, x1[1] / m1, x1[2] / m1};
    Vec3 xn1 = cross_product(y0, y1);
    const r_def mag = magnitude(xn1);
    if (mag > eps) xn1 = {xn1[0] / mag, xn1[1] / mag, xn1[2] / mag};
    return std::asin(mag) * dot_product(xn, xn1);
  }
  Vec3 dx = {x1[0] - x0[0], x1[1] - x0[1], x1[2] - x0[2]};
  if (std::fabs(dx[0]) > 0.5 * domain_x) dx[0] = dx[0] - std::copysign(1.0, dx[0]) * domain_x;
  if (std::fabs(dx[1]) > 0.5 * domain_y) dx[1] = dx[1] - std::copysign(1.0, dx[1]) * domain_y;
  return -dx[0] * xn[1] + dx[1] * xn[0];
}

// Ports of poly1d_flux_coeffs_code (W3) and poly1d_advective_coeffs_code
// (Wtheta, with for_wtheta), for oned_reconstruction: for each column and
// each side face, the weights of the order + 1 cells in a line through the
// cell across that face, in the value reconstructed on it. Stored as
// (cell, face * (order + 1) + point); points are the cell, then pairs of
// neighbours going out (the cross stencil's W, E or S, N branches).
Kokkos::View<r_def**> compute_hori_mol_coeffs_1d(Model& model, const bool for_wtheta) {
  const NamelistTransport& t = model.settings.transport;
  const int order = t.fv_horizontal_order;
  const int stencil_depth = order / 2, np = order + 1;
  if (order != 2) throw std::runtime_error("gungho_model port: 1D reconstruction is ported for order 2 only");
  if (np > kernels::max_ndf_local) throw std::runtime_error("compute_hori_mol_coeffs_1d: order too high");
  // With the extended mesh the coordinates are the extended ones and every
  // point is in the owned panel. (The extended mass-matrix diagonal LFRic
  // builds equals the plain one: owned cells keep their coordinates and the
  // halo values are exchanged.)
  const bool extended_mesh = t.panel_edge_treatment == "extended_mesh";
  Coordinates c = model.coordinates;
  if (extended_mesh) {
    const std::array<Field, 3>& ext = get_extended_coordinates(model);
    for (int d = 0; d < 3; ++d) c.chi[d] = ext[d];
  }
  for (const Field& chi : c.chi) ops::exchange_if_dirty(chi);
  ops::exchange_if_dirty(c.panel_id);
  if (for_wtheta && !model.transport.mm_wtheta_diag.is_initialised()) {
    model.transport.mm_wtheta_diag = Field(model.fs(FsKind::Wtheta), "mm_wtheta_diag");
    builtins::setval_c(model.transport.mm_wtheta_diag, 0.0);
    ops::mm_diagonal(model.transport.mm_wtheta_diag, model.constants->mass_matrix(FsKind::Wtheta));
  }
  const Field& mm_diag = for_wtheta ? model.transport.mm_wtheta_diag : get_mm_w3_diag(model);
  ops::exchange_if_dirty(mm_diag);
  const FunctionSpace& fs = mm_diag.fs();
  const FunctionSpace& wx = c.chi[0].fs();
  const FunctionSpace& pid = c.panel_id.fs();
  const Mesh& mesh = fs.mesh();
  const bool spherical = mesh.is_spherical();
  const LocalMesh& lm = mesh.local_mesh();
  const r_def domain_x = lm.domain_max_x - lm.domain_min_x, domain_y = lm.domain_max_y - lm.domain_min_y;
  const auto smap = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), fs.stencil_cross(1).dofmap);
  const auto ssize = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), fs.stencil_cross(1).local_size);
  const auto smap_wx = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), wx.stencil_cross(1).dofmap);
  const auto smap_pid = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pid.stencil_cross(1).dofmap);

  // Wtheta: Gauss-Lobatto points over the cell at the top of the model, and
  // the middle of each top edge. W3: Gaussian points at mid-height of the
  // top layer, and the middle of each side face.
  const QuadratureXYoZ qr = for_wtheta ? QuadratureXYoZ(order + 3, order + 3, 2, gauss_lobatto_rule)
                                       : QuadratureXYoZ(order + 1, order + 1, order + 1);
  const kernels::QuadratureViews q(qr);
  const QuadratureFace qrf = for_wtheta ? QuadratureFace::top_edges(1) : QuadratureFace(1, 1);
  const auto basis_wx = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), wx.basis_at(q.points, false));
  const auto face_basis_wx = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), ops::face_basis(wx, qrf));
  const int nqp_h = q.nqp_h, nqp_v = q.nqp_v;
  // The point the cell centre is taken at: Wtheta (nqp_h + 1) / 2 at the top;
  // W3 nqp_v + (nqp_v + 1) / 2 (the Fortran's qh0) at the middle level.
  const int qv = for_wtheta ? nqp_v - 1 : (nqp_v + 1) / 2 - 1;
  const int qc = for_wtheta ? (nqp_h + 1) / 2 - 1 : nqp_v + (nqp_v + 1) / 2 - 1;

  r_def transform_radius = 0.0;
  if (spherical && !c.transform.xyz) {
    r_def chi3_min, chi3_max;
    builtins::field_min_max(c.chi[2], chi3_min, chi3_max);
    transform_radius = 1.0 + std::fabs(chi3_min);
  }
  const HostGeometry g(c);
  const int owned_panel = static_cast<int>(g.panel(0));
  const auto mdiag = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), mm_diag.data());
  const int nlayers = fs.nlayers(), kx = nlayers - 1, ndf_wx = wx.ndf();
  const int ncells = mesh.last_edge_cell();
  // map1d(point, face): the stencil entry (cross order: centre, W, S, E, N).
  int map1d[kernels::max_ndf_local][4];
  for (int face = 0; face < 4; ++face) {
    map1d[0][face] = 0;
    int depth = 1;
    const int face_mod = ((face + 2) % 2) * stencil_depth;
    for (int st = 2; st <= stencil_depth + 1; ++st) {
      map1d[st + depth - 2][face] = st + face_mod - 1;
      map1d[st + depth - 1][face] = st + order + face_mod - 1;
      ++depth;
    }
  }

  Kokkos::View<r_def**> coeffs("hori_mol_coeffs_1d", ncells, 4 * np);
  const auto coeff = Kokkos::create_mirror_view(coeffs);
  const auto point = [&](const int cell, const int stencil, const auto& basis_value) {
    Vec3 x = {0.0, 0.0, 0.0};
    for (int df = 0; df < ndf_wx; ++df) {
      const int ijk = smap_wx(cell, stencil, df) + kx;
      const r_def b = basis_value(df);
      x[0] = x[0] + g.chi1(ijk) * b;
      x[1] = x[1] + g.chi2(ijk) * b;
      x[2] = x[2] + g.chi3(ijk) * b;
    }
    const int ipanel = extended_mesh ? owned_panel : static_cast<int>(g.panel(smap_pid(cell, stencil, 0)));
    return g.chir2xyz({x[0], x[1], x[2] + transform_radius}, ipanel);
  };
  const int ispherical = spherical ? 1 : 0;
  for (int cell = 0; cell < ncells; ++cell) {
    for (int df = 0; df < 4 * np; ++df) coeff(cell, df) = 0.0;
    if (stencil_depth * 4 + 1 > ssize(cell)) {
      coeff(cell, 0) = 1.0;
      continue;
    }
    const Vec3 x0 = point(cell, 0, [&](int df) { return basis_wx(0, df, qc + qv * nqp_h); });
    for (int face = 0; face < 4; ++face) {
      r_def int_monomial[kernels::max_ndf_local][kernels::max_ndf_local], inv[kernels::max_ndf_local][kernels::max_ndf_local];
      for (int i = 0; i < np; ++i)
        for (int j = 0; j < np; ++j) int_monomial[i][j] = 0.0;
      Vec3 x1 = point(cell, face + 1, [&](int df) { return basis_wx(0, df, qc + qv * nqp_h); });
      Vec3 xn1;
      if (for_wtheta) {
        xn1 = spherical ? cross_product(x0, x1)
                        : Vec3{x0[1] - x1[1], x0[0] - x1[0], x0[0] * x1[1] - x0[1] * x1[0]};
      } else {
        x1[2] = ispherical * x1[2] + (1 - ispherical) * x0[2];
        xn1 = cross_product(x0, x1);
      }
      const r_def mag = std::sqrt(xn1[0] * xn1[0] + xn1[1] * xn1[1] + xn1[2] * xn1[2]);
      xn1 = {xn1[0] / mag, xn1[1] / mag, xn1[2] / mag};
      r_def area[kernels::max_ndf_local];
      for (int st = 0; st < np; ++st) {
        const int e = map1d[st][face];
        if (for_wtheta) {
          const int k = nlayers;  // the top level: the cell's bottom dof plus nlayers
          area[st] = mdiag(smap(cell, e, 0) + k);
        } else {
          area[st] = mdiag(smap(cell, e, 0) + kx);
        }
        for (int qp = 0; qp < nqp_h; ++qp) {
          Vec3 xq = point(cell, e, [&](int df) { return basis_wx(0, df, qp + qv * nqp_h); });
          if (for_wtheta) xq[2] = ispherical * xq[2] + (1 - ispherical) * x0[2];
          const r_def xx = local_distance_1d(x0, xq, xn1, domain_x, domain_y, spherical);
          for (int m = 0; m < np; ++m) {
            const r_def fn = m == 0 ? 1.0 : int_power(xx, m);
            int_monomial[st][m] = int_monomial[st][m] + q.wqp_h_host[qp] * fn * area[st];
          }
        }
      }
      kernels::matrix_invert_lu(int_monomial, inv, np);
      for (int qp = 0; qp < qrf.np; ++qp) {
        const Vec3 xq = point(cell, 0, [&](int df) { return face_basis_wx(0, df, qp, face); });
        const r_def xx = local_distance_1d(x0, xq, xn1, domain_x, domain_y, spherical);
        r_def monomial[kernels::max_ndf_local];
        for (int st = 0; st < np; ++st) monomial[st] = st == 0 ? 1.0 : int_power(xx, st);
        for (int st = 0; st < np; ++st) {
          // beta = MATMUL(inv, delta_st) is column st of inv.
          r_def dot = 0.0;
          for (int i = 0; i < np; ++i) dot = dot + monomial[i] * inv[i][st];
          coeff(cell, st + face * np) = dot * area[st];
        }
      }
    }
  }
  Kokkos::deep_copy(coeffs, coeff);
  return coeffs;
}

// Port of get_hori_w3_mol_coeffs (poly2d_flux_coeffs_code) and, with
// for_wtheta, of get_hori_wt_mol_coeffs (poly2d_advective_coeffs_code): for
// each column and each of its four side faces, the weight of every cell of
// the 3 x 3 stencil in the value reconstructed on that face. The W3 version
// works at mid-height of the top layer with Gaussian quadrature over cells
// and faces; the Wtheta version at the top of the model with Gauss-Lobatto
// quadrature over cells and Gaussian points along the cells' top edges.
Kokkos::View<r_def**> compute_hori_mol_coeffs(Model& model, const bool for_wtheta) {
  const NamelistTransport& t = model.settings.transport;
  const int order = t.fv_horizontal_order;
  if (t.oned_reconstruction) return compute_hori_mol_coeffs_1d(model, for_wtheta);
  if (order % 2 != 0)
    throw std::runtime_error("gungho_model port: only even-order 2D horizontal reconstruction is ported");
  const int stencil_size = 1 + 2 * order + order * order, stencil_extent = order / 2;
  const int nmonomial = (order + 1) * (order + 2) / 2;
  const Coordinates& c = model.coordinates;
  for (const Field& chi : c.chi) ops::exchange_if_dirty(chi);
  ops::exchange_if_dirty(c.panel_id);
  if (for_wtheta && !model.transport.mm_wtheta_diag.is_initialised()) {
    model.transport.mm_wtheta_diag = Field(model.fs(FsKind::Wtheta), "mm_wtheta_diag");
    builtins::setval_c(model.transport.mm_wtheta_diag, 0.0);
    ops::mm_diagonal(model.transport.mm_wtheta_diag, model.constants->mass_matrix(FsKind::Wtheta));
  }
  const Field& mm_w3_diag = for_wtheta ? model.transport.mm_wtheta_diag : get_mm_w3_diag(model);
  ops::exchange_if_dirty(mm_w3_diag);

  const FunctionSpace& w3 = mm_w3_diag.fs();
  const FunctionSpace& wx = c.chi[0].fs();
  const FunctionSpace& pid = c.panel_id.fs();
  const auto smap_w3 = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), w3.stencil_region(stencil_extent).dofmap);
  const auto cells_in_stencil =
      Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), w3.stencil_region(stencil_extent).local_size);
  const auto smap_wx = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), wx.stencil_region(stencil_extent).dofmap);
  const auto smap_pid = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pid.stencil_region(stencil_extent).dofmap);

  const QuadratureXYoZ qr = for_wtheta ? QuadratureXYoZ(order + 3, order + 3, 2, gauss_lobatto_rule)
                                       : QuadratureXYoZ(order + 1, order + 1, order + 1);
  const kernels::QuadratureViews q(qr);
  const QuadratureFace qrf = for_wtheta ? QuadratureFace::top_edges(order + 1) : QuadratureFace(order + 1, 1);
  const auto basis_wx = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), wx.basis_at(q.points, false));
  const auto face_basis_wx = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), ops::face_basis(wx, qrf));
  const int nqp_h = q.nqp_h, nqp_v = q.nqp_v;
  const int qv0 = for_wtheta ? nqp_v - 1 : (nqp_v + 1) / 2 - 1, qh0 = (nqp_h + 1) / 2 - 1;

  r_def transform_radius = 0.0;
  if (!c.transform.xyz) {
    r_def chi3_min, chi3_max;
    builtins::field_min_max(c.chi[2], chi3_min, chi3_max);
    transform_radius = 1.0 + std::fabs(chi3_min);
  }
  const HostGeometry g(c);
  const bool spherical = w3.mesh().is_spherical();
  const LocalMesh& lm = w3.mesh().local_mesh();
  const r_def domain_x = lm.domain_max_x - lm.domain_min_x, domain_y = lm.domain_max_y - lm.domain_min_y;
  const auto mdw3 = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), mm_w3_diag.data());
  // The layer the coordinates are taken from, and the level of the area field.
  const int k = w3.nlayers() - 1, ndf_wx = wx.ndf();
  const int k_area = for_wtheta ? w3.nlayers() : w3.nlayers() - 1;
  const int ncells = w3.mesh().last_edge_cell();

  Kokkos::View<r_def**> coeffs("hori_mol_coeffs", ncells, 4 * stencil_size);
  const auto coeff = Kokkos::create_mirror_view(coeffs);

  // The coordinates at a quadrature point of stencil cell `stencil`.
  const auto point = [&](const int cell, const int stencil, const auto& basis_value) {
    Vec3 x = {0.0, 0.0, 0.0};
    for (int df = 0; df < ndf_wx; ++df) {
      const int ijk = smap_wx(cell, stencil, df) + k;
      const r_def b = basis_value(df);
      x[0] = x[0] + g.chi1(ijk) * b;
      x[1] = x[1] + g.chi2(ijk) * b;
      x[2] = x[2] + g.chi3(ijk) * b;
    }
    const int ipanel = static_cast<int>(g.panel(smap_pid(cell, stencil, 0)));
    return g.chir2xyz({x[0], x[1], x[2] + transform_radius}, ipanel);
  };

  for (int cell = 0; cell < ncells; ++cell) {
    const int nstencil = cells_in_stencil(cell);
    const Vec3 x0 = point(cell, 0, [&](int df) { return basis_wx(0, df, qh0 + qv0 * nqp_h); });
    Vec3 x1 = point(cell, 1, [&](int df) { return basis_wx(0, df, qh0 + qv0 * nqp_h); });
    const int ispherical = spherical ? 1 : 0;
    x1[2] = ispherical * x1[2] + (1 - ispherical) * x0[2];
    Vec3 xn1 = cross_product(x0, x1);
    const r_def mag = magnitude(xn1);
    xn1 = {xn1[0] / mag, xn1[1] / mag, xn1[2] / mag};

    for (int df = 0; df < 4 * stencil_size; ++df) coeff(cell, df) = 0.0;
    std::vector<r_def> area(stencil_size, 1.0);
    gfortran::Matrix int_monomial(stencil_size, std::vector<r_def>(nmonomial, 0.0));
    for (int stencil = 0; stencil < nstencil; ++stencil) {
      area[stencil] = mdw3(smap_w3(cell, stencil, 0) + k_area);
      for (int qp = 0; qp < nqp_h; ++qp) {
        const Vec3 xq = point(cell, stencil, [&](int df) { return basis_wx(0, df, qp + qv0 * nqp_h); });
        const std::vector<r_def> fn = monomials(local_distance_2d(x0, xq, xn1, spherical, domain_x, domain_y), nmonomial);
        for (int m = 0; m < nmonomial; ++m)
          int_monomial[stencil][m] = int_monomial[stencil][m] + q.wqp_h_host[qp] * fn[m] * area[stencil];
      }
    }
    buildadvcoeff(int_monomial, stencil_size, nmonomial);

    for (int face = 0; face < 4; ++face)
      for (int qp = 0; qp < qrf.np; ++qp) {
        const Vec3 xq = point(cell, 0, [&](int df) { return face_basis_wx(0, df, qp, face); });
        const std::vector<r_def> fn = monomials(local_distance_2d(x0, xq, xn1, spherical, domain_x, domain_y), nmonomial);
        for (int stencil = 0; stencil < nstencil; ++stencil) {
          r_def poly = 0.0;
          for (int m = 0; m < nmonomial; ++m) poly = poly + int_monomial[stencil][m] * fn[m];
          const int ijp = stencil + face * stencil_size;
          coeff(cell, ijp) = coeff(cell, ijp) + qrf.weights[face][qp] * poly * area[stencil];
        }
      }
  }
  Kokkos::deep_copy(coeffs, coeff);
  return coeffs;
}

// Port of poly1d_vert_flux_coeffs_code: for each level of a column, the
// weights of the cells nearest it in the value reconstructed at that level.
// With an odd number of cells there are two sets per level, one biased each
// way. Stored flat per column: level * ndata + set * (global_order + 1) + cell.
Kokkos::View<r_def**> compute_vert_mol_coeffs(Model& model, const int global_order, const int ndata) {
  const NamelistTransport& t = model.settings.transport;
  const FunctionSpace& wth = model.height_wth.fs();
  const int nlayers = wth.nlayers();
  const int vertical_order = std::min(global_order, nlayers - 1);
  const int np = vertical_order + 1;
  const int use_upwind = (vertical_order + 1) % 2;
  const QuadratureXYoZ qr(t.fv_vertical_order + 1, t.fv_vertical_order + 1, t.fv_vertical_order + 1);
  const kernels::QuadratureViews q(qr);
  const auto basis_wx = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), wth.basis_at(q.points, false));
  const int nqp_h = q.nqp_h, nqp_v = q.nqp_v, qh0 = (nqp_h + 1) / 2 - 1;
  ops::exchange_if_dirty(model.height_wth);
  const auto height = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), model.height_wth.data());
  const int ncells = wth.mesh().last_edge_cell();

  Kokkos::View<r_def**> coeffs("vert_mol_coeffs", ncells, (nlayers + 1) * ndata);
  const auto coeff = Kokkos::create_mirror_view(coeffs);
  std::vector<int> stencil(np);
  for (int cell = 0; cell < ncells; ++cell)
    for (int k = 0; k <= nlayers; ++k) {
      for (int df = 0; df < ndata; ++df) coeff(cell, k * ndata + df) = 0.0;
      const r_def z0 = height(wth.dofmap_host(cell, 0) + k);
      for (int direction = 0; direction <= use_upwind; ++direction) {
        for (int p = 0; p <= vertical_order; ++p)
          stencil[p] = k - static_cast<int>(std::floor(static_cast<r_def>(vertical_order + 1) / 2.0)) + p;
        if (k < nlayers)
          for (int& v : stencil) v -= direction;
        int kmin = stencil[0];
        for (const int v : stencil) kmin = std::min(kmin, v);
        if (kmin < 0)
          for (int& v : stencil) v -= kmin;
        int kmax = stencil[0];
        for (const int v : stencil) kmax = std::max(kmax, v);
        kmax = kmax - (nlayers - 1);
        if (kmax > 0)
          for (int& v : stencil) v -= kmax;

        r_def monomial[kernels::max_ndf_local][kernels::max_ndf_local],
            inverse[kernels::max_ndf_local][kernels::max_ndf_local];
        for (int p = 0; p < np; ++p)
          for (int j = 0; j < np; ++j) monomial[p][j] = 0.0;
        for (int qp = 0; qp < nqp_v; ++qp)
          for (int p = 0; p < np; ++p) {
            r_def z = 0.0;
            for (int df = 0; df < wth.ndf(); ++df)
              z = z + height(wth.dofmap_host(cell, df) + stencil[p]) * basis_wx(0, df, qh0 + qp * nqp_h);
            z = z - z0;
            for (int j = 0; j < np; ++j) monomial[p][j] = monomial[p][j] + q.wqp_v_host[qp] * int_power(z, j);
          }
        kernels::matrix_invert_lu(monomial, inverse, np);
        // alpha = MATMUL(inverse, unit vector p): its first element is inverse(1, p).
        const int first = k * ndata + direction * (global_order + 1);
        for (int p = 0; p < np; ++p) coeff(cell, first + p) = inverse[0][p];
        r_def sum = 0.0;
        for (int p = 0; p < np; ++p) sum = sum + coeff(cell, first + p);
        const r_def total_coeff = 1.0 / sum;
        for (int p = 0; p < np; ++p) coeff(cell, first + p) = coeff(cell, first + p) * total_coeff;
      }
    }
  Kokkos::deep_copy(coeffs, coeff);
  return coeffs;
}

// ---------------------------------------------------------------------------
// Method-of-lines transport of a W3 field in conservative form (ports of
// mol_conservative_alg, advective_and_flux_alg, reconstruct_w3_field_alg and
// end_of_conservative_step_alg for one forward-Euler stage)
// ---------------------------------------------------------------------------

using Reconstruction = Kokkos::View<r_def***>;  // (cell, face W S E N bottom top, layer)

// LFRic holds a reconstruction as a multi-valued field and halo-exchanges it
// before kernels read a neighbour's values. The port keeps it as an array and
// exchanges it face by face through fields of the same space (W3, or Wtheta
// for one more level), copying owned cells in and halo cells back out.
void exchange_reconstruction(const Reconstruction& recon, const std::shared_ptr<const FunctionSpace>& fs,
                             const int depth) {
  const Mesh& mesh = fs->mesh();
  const int owned = mesh.last_edge_cell(), halo = mesh.last_halo_cell(depth);
  if (halo == owned) return;  // nothing held in the halo (one process)
  const int nfaces = static_cast<int>(recon.extent(1)), nlevels = static_cast<int>(recon.extent(2));
  const kernels::Dofmap map = fs->dofmap();
  for (int f = 0; f < nfaces; ++f) {
    const Field face(fs, "reconstruction_face");
    const auto d = face.data();
    psy::for_each_cell(
        "pack_reconstruction", owned, KOKKOS_LAMBDA(const int cell) {
          for (int k = 0; k < nlevels; ++k) d(map(cell, 0) + k) = recon(cell, f, k);
        });
    face.set_dirty();
    face.halo_exchange(depth);
    Kokkos::parallel_for(
        "unpack_reconstruction", Kokkos::RangePolicy<>(owned, halo), KOKKOS_LAMBDA(const int cell) {
          for (int k = 0; k < nlevels; ++k) recon(cell, f, k) = d(map(cell, 0) + k);
        });
  }
}

// Port of poly2d_reconstruction_code: the field's value on each side face,
// from the 3 x 3 block of columns around the cell.
void hori_reconstruct(Model& model, const Reconstruction& recon, const Field& field, const bool koren = false) {
  TransportConstants& tc = model.transport;
  const bool on_wtheta = field.fs().kind() == FsKind::Wtheta;
  if (koren) {
    // polyh_wtheta_koren_code: the upwind-biased edge value with the Koren
    // limiter, from the cross of five columns (centre, W, S, E, N).
    if (!on_wtheta) throw std::runtime_error("gungho_model port: the Koren limiter is ported for Wtheta fields only");
    if (model.settings.transport.panel_edge_treatment != "none")
      throw std::runtime_error("gungho_model port: the Koren limiter is ported without panel-edge treatment only");
    const int extent = model.settings.transport.fv_horizontal_order / 2;
    if (field.is_dirty(extent)) field.halo_exchange(extent);
    const FunctionSpace& fs = field.fs();
    const Kokkos::View<const int***> smap = fs.stencil_cross(extent).dofmap;
    const Kokkos::View<const int*> ssize = fs.stencil_cross(extent).local_size;
    const kernels::ConstData tracer = field.data();
    const int nlayers = fs.nlayers();
    psy::for_each_cell(
        "polyh_wtheta_koren", fs.mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
          // point(:, df): the three columns (0-based cross indices) for face df
          const int point[4][3] = {{3, 0, 1}, {4, 0, 2}, {1, 0, 3}, {2, 0, 4}};
          const r_def small_r_tran = 1.0e-30;
          for (int df = 0; df < 4; ++df)
            for (int k = 0; k <= nlayers; ++k) {
              if (ssize(cell) < 5) {
                recon(cell, df, k) = tracer(smap(cell, 0, 0) + k);
                continue;
              }
              const r_def t0 = tracer(smap(cell, point[df][0], 0) + k), t1 = tracer(smap(cell, point[df][1], 0) + k),
                          t2 = tracer(smap(cell, point[df][2], 0) + k);
              const r_def x = t1 - t0;
              const r_def y = t2 - t1;
              const r_def r = y / (Kokkos::fmax(Kokkos::fabs(x), small_r_tran) * Kokkos::copysign(1.0, x));
              const r_def r1 = 2.0 * r;
              const r_def r2 = (1.0 + r1) / 3.0;
              // max(0, min(r1, r2, 2)), as gfortran evaluates MIN and MAX
              r_def m = r1;
              if (r2 < m) m = r2;
              if (2.0 < m) m = 2.0;
              const r_def phi = m > 0.0 ? m : 0.0;
              recon(cell, df, k) = t1 + 0.5 * phi * x;
            }
        });
    return;
  }
  Kokkos::View<r_def**>& coeffs = on_wtheta ? tc.hori_wt_mol_coeffs : tc.hori_w3_mol_coeffs;
  if (coeffs.extent(0) == 0) coeffs = compute_hori_mol_coeffs(model, on_wtheta);
  const int extent = model.settings.transport.fv_horizontal_order / 2;
  if (field.is_dirty(extent)) field.halo_exchange(extent);
  if (model.settings.transport.oned_reconstruction) {
    // poly1d_reconstruction_code, on the field remapped onto the extended
    // mesh when the panel edges are treated that way.
    const int order = model.settings.transport.fv_horizontal_order, np = order + 1;
    const FunctionSpace& fs = field.fs();
    const Kokkos::View<const int***> smap = fs.stencil_cross(extent).dofmap;
    const int nl = fs.nlayers() + (on_wtheta ? 1 : 0);
    const Kokkos::View<const r_def**> coeff = coeffs;
    const std::string& edges = model.settings.transport.panel_edge_treatment;
    if (edges != "none" && edges != "extended_mesh")
      throw std::runtime_error("gungho_model port: panel_edge_treatment '" + edges + "' with method-of-lines transport is not ported");
    const Field source = edges == "extended_mesh" ? remap_on_extended_mesh(model, field, order / 2) : field;
    const kernels::ConstData tracer = source.data();
    const int stencil_depth = order / 2;
    psy::for_each_cell(
        "poly1d_reconstruction", fs.mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
          for (int f = 0; f < 4; ++f) {
            for (int k = 0; k < nl; ++k) recon(cell, f, k) = 0.0;
            const int face_mod = ((f + 2) % 2) * stencil_depth;
            for (int p = 0; p < np; ++p) {
              // map1d for stencil depth one: the cell, then the two neighbours on the line.
              const int stencil = p == 0 ? 0 : (p == 1 ? 1 + face_mod : 1 + order + face_mod);
              const r_def c = coeff(cell, p + f * np);
              const int id_t = smap(cell, stencil, 0);
              for (int k = 0; k < nl; ++k) recon(cell, f, k) = recon(cell, f, k) + tracer(id_t + k) * c;
            }
          }
        });
    return;
  }
  const FunctionSpace& w3 = field.fs();
  const StencilDofmap& st = w3.stencil_region(extent);
  const Kokkos::View<const int***> stencil = st.dofmap;
  const Kokkos::View<const int*> cells_in_stencil = st.local_size;
  // Values per column: one per layer for W3, one per level for Wtheta.
  const int stencil_size = st.size, nlayers = w3.nlayers() + (on_wtheta ? 1 : 0);
  const Kokkos::View<const r_def**> coeff = coeffs;
  const kernels::ConstData tracer = field.data();
  psy::for_each_cell(
      "poly2d_reconstruction", w3.mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
        for (int f = 0; f < 4; ++f) {
          for (int k = 0; k < nlayers; ++k) recon(cell, f, k) = 0.0;
          for (int p = 0; p < cells_in_stencil(cell); ++p) {
            const r_def c = coeff(cell, p + f * stencil_size);
            const int id_t = stencil(cell, p, 0);
            for (int k = 0; k < nlayers; ++k) recon(cell, f, k) = recon(cell, f, k) + tracer(id_t + k) * c;
          }
        }
      });
}

// Port of poly1d_vert_w3_reconstruction_code: the field's value on the bottom
// and top faces of each cell. `reversible` picks the two-cell weights centred
// on each face; otherwise the three-cell sets are used.
void vert_w3_reconstruct(Model& model, const Reconstruction& recon, const Field& field, const bool logspace,
                         const bool reversible) {
  TransportConstants& tc = model.transport;
  const int fv_vertical_order = model.settings.transport.fv_vertical_order;
  const int global_order = reversible ? fv_vertical_order - 1 : fv_vertical_order;
  const int ndata = reversible ? fv_vertical_order : 2 * (fv_vertical_order + 1);
  Kokkos::View<r_def**>& coeffs = reversible ? tc.rev_vert_w3_mol_coeffs : tc.vert_w3_mol_coeffs;
  if (coeffs.extent(0) == 0) coeffs = compute_vert_mol_coeffs(model, global_order, ndata);
  const FunctionSpace& w3 = field.fs();
  const int nlayers = w3.nlayers();
  const int order = global_order < nlayers - 1 ? global_order : nlayers - 1;
  const int use_upwind = (order + 1) % 2;
  const Kokkos::View<const r_def**> coeff = coeffs;
  const kernels::ConstData tracer = field.data();
  const kernels::Dofmap map_w3 = w3.dofmap();
  const int half = (order + 1) / 2;  // floor((order + 1) / 2)
  const r_def eps_r_tran = 2.220446049250313e-16;
  psy::for_each_cell(
      "poly1d_vert_w3_reconstruction", w3.mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
        const int ij = map_w3(cell, 0);
        for (int f = 0; f < 2; ++f)
          for (int k = 0; k < nlayers; ++k) {
            // The cells used, shifted to stay inside the column.
            int first = k - half + f * (1 - use_upwind);
            if (first < 0) first = 0;
            if (first + order > nlayers - 1) first = nlayers - 1 - order;
            r_def new_tracer = logspace ? 1.0 : 0.0;
            for (int p = 0; p <= order; ++p) {
              const r_def value = tracer(ij + first + p);
              const r_def c = coeff(cell, p + f * (global_order + 1) + k * ndata);
              if (logspace) {
                const r_def magnitude = Kokkos::fabs(value);
                new_tracer = new_tracer * Kokkos::pow(magnitude > eps_r_tran ? magnitude : eps_r_tran, c);
              } else {
                new_tracer = new_tracer + c * value;
              }
            }
            recon(cell, 4 + f, k) = new_tracer;
          }
      });
}

// Ports of horizontal_mass_flux_code and vertical_mass_flux_code: the flux of
// the field through each face, taking the value reconstructed in the cell
// the wind blows out of.
void mass_flux_from_reconstruction(const Field& mass_flux, const Field& wind, const Reconstruction& recon,
                                   const bool do_h = true, const bool do_v = true) {
  ops::exchange_if_dirty(wind);
  builtins::setval_c(mass_flux, 0.0);
  const auto flux = mass_flux.data();
  const kernels::ConstData w = wind.data();
  const FunctionSpace& w2 = wind.fs();
  const kernels::Dofmap map_w2 = w2.dofmap();
  const int nlayers = w2.nlayers();
  const Mesh& mesh = w2.mesh();
  if (do_h)
  psy::for_each_cell_coloured(
      "horizontal_mass_flux", mesh, mesh.last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
        const r_def v_dot_n[4] = {-1.0, 1.0, 1.0, -1.0};
        for (int df = 0; df < 4; ++df)
          for (int k = 0; k < nlayers; ++k) {
            const int i = map_w2(cell, df) + k;
            if (w(i) * v_dot_n[df] > 0.0) flux(i) = flux(i) + recon(cell, df, k) * w(i);
          }
      });
  if (do_v)
  psy::for_each_cell(
      "vertical_mass_flux", mesh.last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
        const int base = map_w2(cell, W2_B);
        flux(base) = 0.0;
        for (int k = 1; k <= nlayers - 1; ++k) {
          const r_def wgt = 0.5 - Kokkos::copysign(0.5, w(base + k));
          flux(base + k) = w(base + k) * (wgt * recon(cell, 4, k) + (1.0 - wgt) * recon(cell, 5, k - 1));
        }
        flux(base + nlayers) = 0.0;
      });
  mass_flux.set_dirty();
}

// Port of get_rk_transport_weights: the stages of the Runge-Kutta scheme the
// method of lines steps with. weights[stage][s] multiplies the field at the
// start of stage s in the state that stage's tendency is computed from.
struct RkWeights {
  int nstage = 0;
  std::array<std::array<r_def, 5>, 5> ak{};
};
RkWeights get_rk_transport_weights(const std::string& method) {
  RkWeights w;
  if (method == "forward_euler") {
    w.nstage = 1;
    w.ak[0] = {1.0};
  } else if (method == "ssp2") {
    w.nstage = 2;
    w.ak[0] = {1.0, 0.0};
    w.ak[1] = {0.5, 0.5};
  } else if (method == "ssp3") {
    w.nstage = 3;
    w.ak[0] = {1.0, 0.0, 0.0};
    w.ak[1] = {0.25, 0.25, 0.0};
    w.ak[2] = {1.0 / 6.0, 1.0 / 6.0, 4.0 / 6.0};
  } else if (method == "ssp4") {
    w.nstage = 4;
    w.ak[0] = {0.5, 0.0, 0.0, 0.0};
    w.ak[1] = {0.5, 0.5, 0.0, 0.0};
    w.ak[2] = {1.0 / 6.0, 1.0 / 6.0, 1.0 / 6.0, 0.0};
    w.ak[3] = {1.0 / 6.0, 1.0 / 6.0, 1.0 / 6.0, 3.0 / 6.0};
  } else if (method == "ssp5") {
    w.nstage = 5;
    w.ak[0] = {0.377268915331368, 0.0, 0.0, 0.0, 0.0};
    w.ak[1] = {0.377268915331368, 0.377268915331368, 0.0, 0.0, 0.0};
    w.ak[2] = {0.242995220537395, 0.242995220537395, 0.242995220537395, 0.0, 0.0};
    w.ak[3] = {0.153589067695126, 0.153589067695126, 0.153589067695126, 0.23845893284629, 0.0};
    w.ak[4] = {0.206734020864804, 0.206734020864804, 0.117097251841844, 0.181802560120140, 0.287632146308408};
  } else {
    throw std::runtime_error("gungho_model port: unknown transport runge_kutta_method '" + method + "'");
  }
  return w;
}

// What every method-of-lines transport in the port needs of its settings.
// advective_wtheta: 'clipping' (2) is ported for advective Wtheta transport
// (monotonic_update after the last stage).
void check_mol_options(TransportController& tc, const int field_index, const bool advective_wtheta = false) {
  const NamelistTransport& t = tc.model.settings.transport;
  const auto unlimited = [&](const int m) { return m == 1 || (advective_wtheta && m == 2); };
  if (!unlimited(t.horizontal_monotone[field_index]) || !unlimited(t.vertical_monotone[field_index]))
    throw std::runtime_error("gungho_model port: monotone method-of-lines transport is not ported");
  if (t.enforce_min_value[field_index]) throw std::runtime_error("gungho_model port: enforce_min_value is not ported");

}

// The state a Runge-Kutta stage computes its tendency from: the weighted sum
// of the fields at the start of this and the earlier stages.
void rk_stage_state(const Field& rhs_field, const RkWeights& rk, const std::vector<Field>& rk_field, const int stage) {
  builtins::setval_c(rhs_field, 0.0);
  for (int s = 0; s <= stage; ++s) builtins::inc_X_plus_bY(rhs_field, rk.ak[stage][s], rk_field[s]);
}

void w3_advective_update(Model& model, const Field& adv_inc, const Reconstruction& recon, const Field& wind,
                         bool do_h = true, bool do_v = true);

// field_np1 = field transported conservatively by the controller's wind.
// ---------------------------------------------------------------------------
// Finite-element transport (operators = 'fem')
// ---------------------------------------------------------------------------

// advective_and_flux_alg's FEM reconstruction (sample_field_code, 64-bit):
// the W3 field at each W2 node, averaged over the cells sharing it.
void fem_reconstruct_w3(const Field& recon, const Field& density) {
  const auto w2 = recon.fs_ptr();
  const Field multiplicity(w2, "nodal_multiplicity"), ones(w2), rmultiplicity(w2);
  {
    builtins::setval_c(multiplicity, 0.0);
    const auto m = multiplicity.data();
    const kernels::Dofmap map = w2->dofmap();
    const int nl = w2->nlayers(), ndf = w2->ndf();
    psy::for_each_cell_coloured(
        "multiplicity", w2->mesh(), w2->mesh().last_halo_cell(1),
        KOKKOS_LAMBDA(const int cell) { kernels::multiplicity_code(cell, nl, m, ndf, map); });
    multiplicity.set_dirty();
  }
  builtins::setval_c(ones, 1.0);
  builtins::X_divideby_Y(rmultiplicity, ones, multiplicity);
  builtins::setval_c(recon, 0.0);
  ops::exchange_if_dirty(rmultiplicity);
  ops::exchange_if_dirty(density);
  const FunctionSpace& w3 = density.fs();
  std::vector<std::array<r_def, 3>> nodes;
  for (int df = 0; df < w2->ndf(); ++df) nodes.push_back(w2->nodal_coords(df));
  const kernels::Basis basis = w3.basis_at(nodes, false);
  const auto f1 = recon.data();
  const kernels::ConstData rm = rmultiplicity.data(), f2 = density.data();
  const kernels::Dofmap map1 = w2->dofmap(), map2 = w3.dofmap();
  const int nlayers = w3.nlayers(), ndf1 = w2->ndf(), ndf2 = w3.ndf();
  psy::for_each_cell_coloured(
      "sample_field", w3.mesh(), w3.mesh().last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
        for (int k = 0; k < nlayers; ++k)
          for (int df = 0; df < ndf1; ++df) {
            r_def f_at_node = 0.0;
            for (int d2 = 0; d2 < ndf2; ++d2) f_at_node = f_at_node + f2(map2(cell, d2) + k) * basis(0, d2, df);
            const int ijk = map1(cell, df) + k;
            f1(ijk) = f1(ijk) + f_at_node * rm(ijk);
          }
      });
  recon.set_dirty();
}

// Port of fem_advective_update_alg: the advective increment as the
// conservative one corrected by the divergence of the wind,
// (field - (field - dt div(recon u)) / (1 - dt div u)) / dt.
void fem_advective_update(Model& model, const Field& increment, const Field& field, const Field& recon,
                          const Field& wind, const r_def dt) {
  const r_def one_over_dt = 1.0 / dt, minus_one_over_dt = -1.0 / dt;
  const Operator& div = model.constants->im3_div();
  const Field flux(recon.fs_ptr(), "flux"), field_inc(field.fs_ptr(), "field_inc"), con_field(field.fs_ptr()),
      adv_field(field.fs_ptr()), unity(field.fs_ptr()), unity_inc(field.fs_ptr()), unity_np1(field.fs_ptr());
  builtins::X_times_Y(flux, recon, wind);
  builtins::setval_c(unity, 1.0);
  ops::dg_matrix_vector(field_inc, flux, div);
  ops::dg_matrix_vector(unity_inc, wind, div);
  builtins::X_minus_bY(con_field, field, dt, field_inc);
  builtins::X_minus_bY(unity_np1, unity, dt, unity_inc);
  builtins::X_divideby_Y(adv_field, con_field, unity_np1);
  builtins::aX_plus_bY(increment, one_over_dt, field, minus_one_over_dt, adv_field);
}

// Ports of rtheta_code and rtheta_bd_code (the FEM branch of
// wt_advective_update_alg): u_grad_f gains -(theta, div(gamma u)) over the
// cell and the centred flux of theta u through its side faces.
void fem_wtheta_advective(Model& model, const Field& r_theta, const Field& theta, const Field& u) {
  const int k_h = model.k_h, k_v = model.k_v;
  const kernels::QuadratureViews q(QuadratureXYoZ(k_h + 3, k_h + 3, k_v + 3));
  const FunctionSpace &wt = theta.fs(), &w2 = u.fs();
  const Mesh& mesh = wt.mesh();
  // rtheta reads only its own cells, with no exchange first (an exchange of
  // the wind would replace the annexed values it reads); rtheta_bd's stencil
  // reads need them.
  const auto rt = r_theta.data();
  const kernels::ConstData th = theta.data(), ud = u.data();
  const kernels::Dofmap map_wt = wt.dofmap(), map_w2 = w2.dofmap();
  const int nlayers = wt.nlayers(), ndf_wt = wt.ndf(), ndf_w2 = w2.ndf();
  {
    const kernels::Basis wt_basis = wt.basis_at(q.points, false), wt_diff = wt.basis_at(q.points, true);
    const kernels::Basis w2_basis = w2.basis_at(q.points, false), w2_diff = w2.basis_at(q.points, true);
    const int nqp_h = q.nqp_h, nqp_v = q.nqp_v;
    const auto wh = q.wqp_h, wv = q.wqp_v;
    psy::for_each_cell(
        "rtheta", mesh.last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
          for (int k = 0; k < nlayers; ++k) {
            r_def rtheta_e[kernels::max_ndf_local];
            for (int df = 0; df < ndf_wt; ++df) rtheta_e[df] = 0.0;
            for (int qp2 = 0; qp2 < nqp_v; ++qp2)
              for (int qp1 = 0; qp1 < nqp_h; ++qp1) {
                const int p = qp1 + qp2 * nqp_h;
                r_def uq[3] = {0.0, 0.0, 0.0};
                for (int df = 0; df < ndf_w2; ++df)
                  for (int d = 0; d < 3; ++d) uq[d] = uq[d] + ud(map_w2(cell, df) + k) * w2_basis(d, df, p);
                r_def div_u = 0.0;
                for (int df = 0; df < ndf_w2; ++df) div_u = div_u + ud(map_w2(cell, df) + k) * w2_diff(0, df, p);
                r_def theta_q = 0.0;
                for (int df = 0; df < ndf_wt; ++df) theta_q = theta_q + th(map_wt(cell, df) + k) * wt_basis(0, df, p);
                for (int df = 0; df < ndf_wt; ++df) {
                  r_def dot = 0.0;
                  for (int d = 0; d < 3; ++d) dot = dot + uq[d] * wt_diff(d, df, p);
                  rtheta_e[df] = rtheta_e[df] + wh(qp1) * wv(qp2) * theta_q * (wt_basis(0, df, p) * div_u + dot);
                }
              }
            for (int df = 0; df < ndf_wt; ++df) rt(map_wt(cell, df) + k) = rt(map_wt(cell, df) + k) - rtheta_e[df];
          }
        });
  }
  r_theta.set_dirty();
  ops::exchange_if_dirty(theta);
  ops::exchange_if_dirty(u);
  {
    const QuadratureFace qf(k_h + 3, k_v + 3);
    const kernels::FaceBasis wt_face = ops::face_basis(wt, qf), w2_face = ops::face_basis(w2, qf);
    Kokkos::View<r_def**> weights("wqp_f", qf.np, 4);
    {
      const auto host = Kokkos::create_mirror_view(weights);
      for (int face = 0; face < 4; ++face)
        for (int p = 0; p < qf.np; ++p) host(p, face) = qf.weights[face][p];
      Kokkos::deep_copy(weights, host);
    }
    const Kokkos::View<const r_def**> wqp_f = weights;
    const Kokkos::View<const int***> st_wt = wt.stencil_cross(1).dofmap, st_w2 = w2.stencil_cross(1).dofmap;
    const auto adjacent = ops::adjacent_face(mesh);
    const int nqp_f = qf.np;
    psy::for_each_cell(
        "rtheta_bd", mesh.last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
          // normals_to_horizontal_faces and their outward versions (W, S, E, N)
          const r_def normal[4][3] = {{1.0, 0.0, 0.0}, {0.0, -1.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, -1.0, 0.0}};
          const r_def outward[4][3] = {{-1.0, 0.0, 0.0}, {0.0, -1.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}};
          for (int k = 0; k < nlayers; ++k) {
            r_def bd_e[kernels::max_ndf_local];
            for (int df = 0; df < ndf_wt; ++df) bd_e[df] = 0.0;
            for (int face = 0; face < 4; ++face) {
              const int face_next = adjacent(cell, face);  // zero-based
              const int fn1 = face_next + 1;
              const int i_face = static_cast<int>(Kokkos::floor(static_cast<r_def>(fn1 % 4) / 2.0) + 1.0);
              const r_def sign_outward = (i_face % 2 == 1) ? -1.0 : 1.0;  // (-1)**i_face
              r_def inward[3];
              for (int d = 0; d < 3; ++d) inward[d] = -sign_outward * normal[face_next][d];
              for (int qp = 0; qp < nqp_f; ++qp) {
                r_def t0 = 0.0, t1 = 0.0;
                for (int df = 0; df < ndf_wt; ++df) {
                  t0 = t0 + th(st_wt(cell, 0, df) + k) * wt_face(0, df, qp, face);
                  t1 = t1 + th(st_wt(cell, face + 1, df) + k) * wt_face(0, df, qp, face_next);
                }
                r_def u0[3] = {0.0, 0.0, 0.0}, u1[3] = {0.0, 0.0, 0.0};
                for (int df = 0; df < ndf_w2; ++df)
                  for (int d = 0; d < 3; ++d) {
                    u0[d] = u0[d] + ud(st_w2(cell, 0, df) + k) * w2_face(d, df, qp, face);
                    u1[d] = u1[d] + ud(st_w2(cell, face + 1, df) + k) * w2_face(d, df, qp, face_next);
                  }
                r_def dot1 = 0.0, dot0 = 0.0;
                for (int d = 0; d < 3; ++d) dot1 = dot1 + u1[d] * inward[d];
                for (int d = 0; d < 3; ++d) dot0 = dot0 + u0[d] * outward[face][d];
                const r_def flux_term = 0.5 * (t1 * dot1 + t0 * dot0);
                for (int df = 0; df < ndf_wt; ++df) {
                  const r_def bdary_term = wt_face(0, df, qp, face) * flux_term;
                  bd_e[df] = bd_e[df] + wqp_f(qp, face) * bdary_term;
                }
              }
            }
            for (int df = 0; df < ndf_wt; ++df)
              rt(st_wt(cell, 0, df) + k) = rt(st_wt(cell, 0, df) + k) + bd_e[df];
          }
        });
  }
  r_theta.set_dirty();
}

void mol_conservative(TransportController& tc, const Field& field_np1, const Field& field, const int field_index) {
  Model& model = tc.model;
  const NamelistTransport& t = model.settings.transport;
  check_mol_options(tc, field_index);
  const int number_substeps = get_number_mol_substeps(tc);
  const r_def dt_mol_substep = tc.dt_substep * 1.0 / static_cast<r_def>(number_substeps);
  const RkWeights rk = get_rk_transport_weights(t.runge_kutta_method);

  const FunctionSpace& w3 = field.fs();
  const Field flux_step(tc.transporting_wind.fs_ptr(), "flux_step"), sum_flux(tc.transporting_wind.fs_ptr(), "sum_flux");
  const Field increment(field.fs_ptr(), "increment"), rhs_field(field.fs_ptr(), "rhs_field");
  const Field field_n(field.fs_ptr(), "field_n"), adv_inc(field.fs_ptr(), "adv_inc");
  std::vector<Field> rk_field;
  for (int stage = 0; stage < rk.nstage; ++stage) rk_field.emplace_back(field.fs_ptr(), "rk_field");
  builtins::setval_X(field_np1, field);
  builtins::setval_c(sum_flux, 0.0);

  // Every stage but the last advances the field in advective form; the last
  // forms the flux that the step as a whole is made from (and, on all but the
  // last substep, also advances the field for the next substep).
  const bool fem = t.operators == "fem";
  const Reconstruction recon("reconstruction", w3.mesh().ncells_2d(), 6, w3.nlayers());
  const Field recon_fem = fem ? Field(tc.transporting_wind.fs_ptr(), "reconstruction") : Field();
  for (int substep = 1; substep <= number_substeps; ++substep) {
    const bool final_substep = substep == number_substeps;
    builtins::setval_X(field_n, field_np1);
    for (int stage = 0; stage < rk.nstage; ++stage) {
      const bool final_rk_stage = stage == rk.nstage - 1;
      builtins::setval_X(rk_field[stage], field_np1);
      rk_stage_state(rhs_field, rk, rk_field, stage);
      const bool do_flux = final_rk_stage, do_advective = !final_rk_stage || !final_substep;
      if (fem) {
        fem_reconstruct_w3(recon_fem, rhs_field);
        if (do_flux) builtins::X_times_Y(flux_step, recon_fem, tc.transporting_wind);
        if (do_advective) {
          fem_advective_update(model, adv_inc, rhs_field, recon_fem, tc.transporting_wind, dt_mol_substep);
          builtins::X_minus_bY(field_np1, field_n, dt_mol_substep, adv_inc);
        }
        continue;
      }
      hori_reconstruct(model, recon, rhs_field);
      vert_w3_reconstruct(model, recon, rhs_field, t.log_space[field_index], t.reversible[field_index] && final_rk_stage);
      exchange_reconstruction(recon, field.fs_ptr(), 1);
      if (do_flux) mass_flux_from_reconstruction(flux_step, tc.transporting_wind, recon);
      if (do_advective) {
        w3_advective_update(model, adv_inc, recon, tc.transporting_wind);
        builtins::X_minus_bY(field_np1, field_n, dt_mol_substep, adv_inc);
      }
    }
    builtins::inc_X_plus_bY(sum_flux, dt_mol_substep, flux_step);
  }

  // end_of_conservative_step_alg: the field loses the divergence of the flux.
  const Field total_flux(sum_flux.fs_ptr(), "total_flux");
  builtins::setval_c(total_flux, 0.0);
  builtins::inc_X_plus_Y(total_flux, sum_flux);
  if (fem)
    ops::dg_matrix_vector(increment, total_flux, model.constants->im3_div());
  else
    fv_divergence_3d(increment, total_flux, get_detj_at_w3(model));
  builtins::X_minus_Y(field_np1, field, increment);
  log_field_minmax(LogLevel::Debug, "field_np1: end_of_conservative_step", field_np1);

  char line[96];
  std::snprintf(line, sizeof line, "Transport: number of MoL substeps in 3D direction = %4d", number_substeps);
  log_event(line);
}

// ---------------------------------------------------------------------------
// Method-of-lines transport of a Wtheta field in advective form (ports of
// mol_advective_alg and wt_advective_update_alg for one forward-Euler stage)
// ---------------------------------------------------------------------------

// Port of poly1d_vert_adv_coeffs_code: at each interior level, the weights of
// the nearest levels in the vertical derivative there. An odd order has an
// even number of points, so two sets: one for each direction of the wind.
// (cell, level, set x (order + 1) + point).
Kokkos::View<r_def***> compute_vert_adv_coeffs(Model& model, const int order) {
  const FunctionSpace& wth = model.height_wth.fs();
  const int nlayers = wth.nlayers();
  const int vertical_order = std::min(order, nlayers - 1), np = vertical_order + 1;
  const int use_upwind = vertical_order % 2;
  if (np > kernels::max_ndf_local) throw std::runtime_error("poly1d_vert_adv_coeffs: order too high");
  ops::exchange_if_dirty(model.height_wth);
  const auto height = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), model.height_wth.data());
  const int ncells = wth.mesh().last_edge_cell();
  Kokkos::View<r_def***> coeffs("vert_adv_coeffs", ncells, nlayers + 1, 2 * (order + 1));
  const auto coeff = Kokkos::create_mirror_view(coeffs);
  std::vector<int> stencil(np);
  std::vector<r_def> z(np);
  for (int cell = 0; cell < ncells; ++cell) {
    const int base = wth.dofmap_host(cell, 0);
    for (int k = 0; k <= nlayers; ++k)
      for (int p = 0; p < 2 * (order + 1); ++p) coeff(cell, k, p) = 0.0;
    for (int k = 1; k <= nlayers - 1; ++k)
      for (int direction = 0; direction <= use_upwind; ++direction) {
        for (int p = 0; p <= vertical_order; ++p)
          stencil[p] = k - static_cast<int>(std::floor(static_cast<r_def>(vertical_order) / 2.0)) + p - direction;
        int kmin = stencil[0], kmax = stencil[0];
        for (const int v : stencil) kmin = std::min(kmin, v);
        if (kmin < 0)
          for (int& v : stencil) v -= kmin;
        for (const int v : stencil) kmax = std::max(kmax, v);
        kmax = kmax - nlayers;
        if (kmax > 0)
          for (int& v : stencil) v -= kmax;
        for (int p = 0; p < np; ++p) z[p] = height(base + stencil[p]) - height(base + k);
        const r_def idz = 2.0 / (height(base + k + 1) - height(base + k - 1));
        for (int p = 0; p < np; ++p) z[p] = z[p] * idz;
        r_def monomial[kernels::max_ndf_local][kernels::max_ndf_local], inverse[kernels::max_ndf_local][kernels::max_ndf_local];
        for (int i = 0; i < np; ++i)
          for (int j = 0; j < np; ++j) monomial[i][j] = j == 0 ? 1.0 : int_power(z[i], j);
        kernels::matrix_invert_lu(monomial, inverse, np);
        // alpha = MATMUL(inverse, unit vector p): its second element is inverse(2, p).
        for (int p = 0; p < np; ++p) coeff(cell, k, direction * (order + 1) + p) = inverse[1][p];
      }
  }
  Kokkos::deep_copy(coeffs, coeff);
  return coeffs;
}

}  // namespace

// Port of get_inverse_lumped_mass_matrix_fv for Wtheta.
const Field& get_mm_wtheta_lumped_inv(Model& model) {
  Field& inv = model.transport.mm_wtheta_lumped_inv;
  if (!inv.is_initialised()) {
    const auto wt = model.fs(FsKind::Wtheta);
    inv = Field(wt, "mm_wtheta_lumped_inv");
    const Field ones(wt, "ones");
    builtins::setval_c(ones, 1.0);
    builtins::setval_c(inv, 0.0);
    ops::matrix_vector(inv, ones, model.constants->mass_matrix(FsKind::Wtheta));
    const auto d = inv.data();
    psy::for_each_dof("inc_X_powint_n", wt->last_dof_annexed(), KOKKOS_LAMBDA(const int df) { d(df) = 1.0 / d(df); });
    inv.set_dirty();
  }
  return inv;
}

namespace {

// Port of poly_adv_update_code: u.grad(field) in the horizontal, from the
// field reconstructed on the four side faces, each face taking the value
// from whichever of its two cells is upwind.
void poly_adv_update(const Field& advective, const Reconstruction& recon, const Field& wind) {
  ops::exchange_if_dirty(wind);
  const FunctionSpace& wt = advective.fs();
  const FunctionSpace& w2 = wind.fs();
  const Mesh& mesh = wt.mesh();
  const auto adjacent = ops::adjacent_face(mesh);
  Kokkos::View<int**> next("cell_next", mesh.ncells_2d_with_ghost(), 4);
  {
    const auto host = Kokkos::create_mirror_view(next);
    for (int cell = 0; cell < mesh.ncells_2d_with_ghost(); ++cell)
      for (int f = 0; f < 4; ++f) host(cell, f) = mesh.cell_next(f, cell);
    Kokkos::deep_copy(next, host);
  }
  const Kokkos::View<const int**> cell_next = next;
  const auto adv = advective.data();
  const kernels::ConstData w = wind.data();
  const kernels::Dofmap map_w2 = w2.dofmap(), map_wt = wt.dofmap();
  const int nlayers = wt.nlayers();
  psy::for_each_cell(
      "poly_adv_update", mesh.last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
        const r_def v_dot_n[4] = {-1.0, 1.0, 1.0, -1.0};
        const int direction_dofs[4] = {0, 1, 0, 1};
        for (int k = 0; k <= nlayers; ++k) {
          // The wind at this level: the mean of the faces' values above and below.
          r_def uv[2];
          for (int d = 0; d < 2; ++d) {
            const int a = map_w2(cell, d), b = map_w2(cell, d + 2);
            if (k == 0)
              uv[d] = 0.25 * (w(a) + w(b));
            else if (k == nlayers)
              uv[d] = 0.25 * (w(a + k - 1) + w(b + k - 1));
            else
              uv[d] = 0.25 * (w(a + k - 1) + w(a + k) + w(b + k - 1) + w(b + k));
          }
          r_def tracer[4];
          for (int df = 0; df < 4; ++df) {
            const int neighbour = cell_next(cell, df);
            const r_def direction = uv[direction_dofs[df]] * v_dot_n[df];
            if (direction > 0.0 || neighbour < 0)
              tracer[df] = recon(cell, df, k);
            else
              tracer[df] = recon(neighbour, adjacent(cell, df), k);
          }
          const r_def dtdx = tracer[W2_E] - tracer[W2_W];
          const r_def dtdy = tracer[W2_N] - tracer[W2_S];
          adv(map_wt(cell, 0) + k) = uv[0] * dtdx - uv[1] * dtdy;
        }
      });
  advective.set_dirty();
}

// Port of poly1d_vert_adv_code: adds w d(field)/dz at the interior levels.
// `reversible` uses the centred set of levels; otherwise one more level is
// used, taken from the side the wind blows from.
void poly1d_vert_adv(Model& model, const Field& advective, const Field& wind, const Field& field, const bool logspace,
                     const bool reversible) {
  TransportConstants& tc = model.transport;
  const int global_order = model.settings.transport.fv_vertical_order + (reversible ? 0 : 1);
  Kokkos::View<r_def***>& coeffs = reversible ? tc.rev_vert_wt_mol_coeffs : tc.vert_wt_mol_coeffs;
  if (coeffs.extent(0) == 0) coeffs = compute_vert_adv_coeffs(model, global_order);
  const FunctionSpace& wt = field.fs();
  const int nlayers = wt.nlayers();
  const int vertical_order = global_order < nlayers - 1 ? global_order : nlayers - 1;
  const int half = vertical_order / 2;  // floor(vertical_order / 2)
  const int use_upwind = vertical_order % 2;
  const Kokkos::View<const r_def***> coeff = coeffs;
  const auto adv = advective.data();
  const kernels::ConstData w = wind.data(), tracer = field.data();
  const kernels::Dofmap map_wt = wt.dofmap(), map_w2 = wind.fs().dofmap();
  const r_def eps_r_tran = 2.220446049250313e-16;
  psy::for_each_cell(
      "poly1d_vert_adv", wt.mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
        const int ij = map_wt(cell, 0), wbase = map_w2(cell, W2_B);
        for (int k = 1; k <= nlayers - 1; ++k) {
          // nint(0.5 (1 + sign(1, w))): one for an upward (or zero) wind.
          const int upwind = Kokkos::signbit(w(wbase + k)) ? 0 : 1;
          const int upwind_offset = use_upwind * upwind;
          int first = k - half - upwind_offset;
          if (first < 0) first = 0;
          if (first + vertical_order > nlayers) first = nlayers - vertical_order;
          r_def dpdz = 0.0;
          for (int p = 0; p <= vertical_order; ++p) {
            const r_def value = tracer(ij + first + p);
            const r_def c = coeff(cell, k, p + upwind_offset * (global_order + 1));
            if (logspace) {
              const r_def magnitude = Kokkos::fabs(value);
              dpdz = dpdz + c * Kokkos::log(magnitude > eps_r_tran ? magnitude : eps_r_tran);
            } else {
              dpdz = dpdz + c * value;
            }
          }
          if (logspace) dpdz = tracer(ij + k) * dpdz;
          adv(ij + k) = adv(ij + k) + w(wbase + k) * dpdz;
        }
      });
}

}  // namespace

// Port of hori_wt_update_alg (u_grad_f = u.grad(field) in the horizontal)
// for consistent_wind_alg with method-of-lines theta transport.
void hori_wt_update(Model& model, const Field& u_grad_f, const Field& wind_h, const Field& field) {
  const FunctionSpace& wt = field.fs();
  const Reconstruction recon("h_reconstruction", wt.mesh().ncells_2d(), 4, wt.nlayers() + 1);
  hori_reconstruct(model, recon, field);
  exchange_reconstruction(recon, field.fs_ptr(), 1);
  poly_adv_update(u_grad_f, recon, wind_h);
}

namespace {

// Port of monotonic_update_code ('clipping'): limits the advective
// increment so that the update stays within the range of the field's
// values in the cross stencil (horizontal) and the levels next to it
// (vertical).
void monotonic_update(const Field& adv, const Field& field, const int stencil_extent, const r_def dt,
                      const bool do_horizontal, const bool do_vertical) {
  if (field.is_dirty(stencil_extent)) field.halo_exchange(stencil_extent);
  const FunctionSpace& fs = field.fs();
  const StencilDofmap& st = fs.stencil_cross(stencil_extent);
  const Kokkos::View<const int***> smap = st.dofmap;
  const Kokkos::View<const int*> ssize = st.local_size;
  const auto a = adv.data();
  const kernels::ConstData f = field.data();
  const kernels::Dofmap map = adv.fs().dofmap();
  const int nl = (fs.nlayers() - 1) + (fs.ndf() - 1);
  psy::for_each_cell(
      "monotonic_update", fs.mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
        const int base = smap(cell, 0, 0);
        for (int k = 0; k <= nl; ++k) {
          const r_def field0 = f(base + k);
          r_def field_max = field0, field_min = field0;
          if (do_horizontal)
            for (int c = 1; c < ssize(cell); ++c) {
              const r_def v = f(smap(cell, c, 0) + k);
              field_max = field_max > v ? field_max : v;
              field_min = field_min < v ? field_min : v;
            }
          if (do_vertical) {
            const int pmin = k - 1 > 0 ? k - 1 : 0, pmax = nl < k + 1 ? nl : k + 1;
            for (int p = pmin; p <= pmax; ++p) {
              const r_def v = f(base + p);
              field_max = field_max > v ? field_max : v;
              field_min = field_min < v ? field_min : v;
            }
          }
          const r_def a_min = (field0 - field_max) / dt, a_max = (field0 - field_min) / dt;
          const r_def x = a(base + k) > a_min ? a(base + k) : a_min;
          a(map(cell, 0) + k) = a_max < x ? a_max : x;
        }
      });
  adv.set_dirty();
}

// field_np1 = a Wtheta field advected by the controller's wind.
void mol_advective_wtheta(TransportController& tc, const Field& field_np1, const Field& field, const int field_index) {
  Model& model = tc.model;
  const NamelistTransport& t = model.settings.transport;
  check_mol_options(tc, field_index, true);
  const int number_substeps = get_number_mol_substeps(tc);
  const r_def dt_mol_substep = tc.dt_substep * 1.0 / static_cast<r_def>(number_substeps);
  const RkWeights rk = get_rk_transport_weights(t.runge_kutta_method);

  const FunctionSpace& wt = field.fs();
  builtins::setval_X(field_np1, field);
  const Field field_n(field.fs_ptr(), "field_n"), u_grad_f(field.fs_ptr(), "u_grad_f"), rhs(field.fs_ptr(), "rhs");
  const Field rhs_field(field.fs_ptr(), "rhs_field");
  std::vector<Field> rk_field;
  for (int stage = 0; stage < rk.nstage; ++stage) rk_field.emplace_back(field.fs_ptr(), "rk_field");

  const Reconstruction recon("h_reconstruction", wt.mesh().ncells_2d(), 4, wt.nlayers() + 1);
  for (int substep = 1; substep <= number_substeps; ++substep) {
  builtins::setval_X(field_n, field_np1);
  for (int stage = 0; stage < rk.nstage; ++stage) {
    const bool final_rk_stage = stage == rk.nstage - 1;
    builtins::setval_X(rk_field[stage], field_np1);
    rk_stage_state(rhs_field, rk, rk_field, stage);
    builtins::setval_c(u_grad_f, 0.0);
    if (t.operators == "fem") {
      fem_wtheta_advective(model, u_grad_f, rhs_field, tc.transporting_wind);
    } else {
    hori_reconstruct(model, recon, rhs_field);
    exchange_reconstruction(recon, field.fs_ptr(), 1);
    poly_adv_update(u_grad_f, recon, tc.transporting_wind);
    poly1d_vert_adv(model, u_grad_f, tc.transporting_wind, rhs_field, t.log_space[field_index],
                    t.reversible[field_index] && final_rk_stage);
    }
    builtins::X_times_Y(rhs, u_grad_f, get_mm_wtheta_lumped_inv(model));
    // advective_and_flux_alg: 'clipping' limits the last stage's increment.
    const bool clip_h = t.horizontal_monotone[field_index] == 2, clip_v = t.vertical_monotone[field_index] == 2;
    if (final_rk_stage && (clip_h || clip_v))
      monotonic_update(rhs, field_n, t.fv_horizontal_order / 2, dt_mol_substep, clip_h, clip_v);
    builtins::X_minus_bY(field_np1, field_n, dt_mol_substep, rhs);
  }
  }
  log_field_minmax(LogLevel::Debug, "field_np1: end_of_advective_step", field_np1);
}

// ---------------------------------------------------------------------------
// Transport of the wind (port of wind_transport_alg): the wind is turned
// into three Cartesian components in W3, each is advected, and the changes
// are projected back onto W2.
// ---------------------------------------------------------------------------

}  // namespace

// Port of dg_convert_hdiv_native_code (with native_jacobian): the Cartesian
// components of a W2 field at cell centres, in native coordinates.
void dg_convert_hdiv_native(Model& model, const std::array<Field, 3>& physical, const Field& hdiv) {
  const Coordinates& c = model.coordinates;
  // native_jacobian: on a plane the Jacobian is the reference one.
  const bool planar = !hdiv.fs().mesh().is_spherical();
  if ((c.transform.xyz && !planar) || c.transform.to_stretch)
    throw std::runtime_error("gungho_model port: wind transport is ported for unstretched native coordinates only");
  const auto g = ops::make_geometry(c);
  // No halo exchange of the wind: the kernel reads only owned cells' faces,
  // and the generated Fortran exchanges nothing here (an exchange would
  // replace this process's annexed values; see Finding 12).
  const FunctionSpace &w3 = physical[0].fs(), &w2 = hdiv.fs(), &wx = c.chi[0].fs();
  std::vector<std::array<r_def, 3>> centre = {w3.nodal_coords(0)};
  const kernels::Basis basis_w2 = w2.basis_at(centre, false);
  const kernels::Basis basis_chi = wx.basis_at(centre, false), diff_basis_chi = wx.basis_at(centre, true);
  const auto p1 = physical[0].data(), p2 = physical[1].data(), p3 = physical[2].data();
  const kernels::ConstData h = hdiv.data();
  const kernels::Dofmap map_w3 = w3.dofmap(), map_w2 = w2.dofmap();
  const int nlayers = w3.nlayers(), ndf_w2 = w2.ndf();
  const r_def radius = c.transform.scaled_radius;
  psy::for_each_cell(
      "dg_convert_hdiv_native", w3.mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
        const int ipanel = static_cast<int>(g.panel_id(g.map_pid(cell, 0)));
        for (int k = 0; k < nlayers; ++k) {
          // native_jacobian: alpha and beta are read from the bottom layer.
          r_def ref[3][3] = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
          for (int dir = 0; dir < 3; ++dir)
            for (int df = 0; df < g.ndf_chi; ++df) {
              const int i = g.map_chi(cell, df);
              ref[0][dir] = ref[0][dir] + g.chi1(i) * diff_basis_chi(dir, df, 0);
              ref[1][dir] = ref[1][dir] + g.chi2(i) * diff_basis_chi(dir, df, 0);
              ref[2][dir] = ref[2][dir] + g.chi3(i + k) * diff_basis_chi(dir, df, 0);
            }
          r_def alpha = 0.0, beta = 0.0, height = 0.0;
          for (int df = 0; df < g.ndf_chi; ++df) {
            const int i = g.map_chi(cell, df);
            alpha = alpha + g.chi1(i) * basis_chi(0, df, 0);
            beta = beta + g.chi2(i) * basis_chi(0, df, 0);
            height = height + g.chi3(i + k) * basis_chi(0, df, 0);
          }
          // jacobian_abr2XYZ as written in sci_native_jacobian_mod.
          const r_def r = height + radius;
          const r_def ta = Kokkos::tan(alpha), tb = Kokkos::tan(beta);
          const r_def panel_rho = Kokkos::sqrt(1.0 + ta * ta + tb * tb);
          const r_def inv_prho3 = 1.0 / (panel_rho * panel_rho * panel_rho);
          r_def abr[3][3];
          abr[0][0] = -r * ta * (1.0 + ta * ta) * inv_prho3;
          abr[1][0] = r * (1.0 + tb * tb) * (1.0 + ta * ta) * inv_prho3;
          abr[2][0] = -r * ta * tb * (1.0 + ta * ta) * inv_prho3;
          abr[0][1] = -r * tb * (1.0 + tb * tb) * inv_prho3;
          abr[1][1] = -r * ta * tb * (1.0 + tb * tb) * inv_prho3;
          abr[2][1] = r * (1.0 + ta * ta) * (1.0 + tb * tb) * inv_prho3;
          abr[0][2] = 1.0 / panel_rho;
          abr[1][2] = ta / panel_rho;
          abr[2][2] = tb / panel_rho;
          r_def sph[3][3], jac[3][3];
          for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) {
              r_def s = 0.0;
              for (int l = 0; l < 3; ++l) s = s + coords::panel_rot(i, l, ipanel) * abr[l][j];
              sph[i][j] = s;
            }
          for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) {
              r_def s = 0.0;
              for (int l = 0; l < 3; ++l) s = s + sph[i][l] * ref[l][j];
              jac[i][j] = planar ? ref[i][j] : s;
            }
          const r_def dj = jac[0][0] * (jac[1][1] * jac[2][2] - jac[1][2] * jac[2][1]) -
                           jac[0][1] * (jac[1][0] * jac[2][2] - jac[1][2] * jac[2][0]) +
                           jac[0][2] * (jac[1][0] * jac[2][1] - jac[1][1] * jac[2][0]);

          r_def vector_in[3] = {0.0, 0.0, 0.0};
          for (int df = 0; df < ndf_w2; ++df)
            for (int i = 0; i < 3; ++i) vector_in[i] = vector_in[i] + h(map_w2(cell, df) + k) * basis_w2(i, df, 0);
          r_def vector_out[3];
          for (int i = 0; i < 3; ++i) {
            r_def s = 0.0;
            for (int j = 0; j < 3; ++j) s = s + jac[i][j] * vector_in[j];
            vector_out[i] = s / dj;
          }
          const int w3_idx = map_w3(cell, 0) + k;
          p1(w3_idx) = vector_out[0];
          p2(w3_idx) = vector_out[1];
          p3(w3_idx) = vector_out[2];
        }
      });
  for (const Field& f : physical) f.set_dirty();
}
namespace {

// Ports of w3h_advective_update_code and w3v_advective_update_code:
// u.grad(field) from the field reconstructed on each cell's six faces, each
// face taking the value from the upwind side.
void w3_advective_update(Model& model, const Field& adv_inc, const Reconstruction& recon, const Field& wind,
                         const bool do_h, const bool do_v) {
  ops::exchange_if_dirty(wind);
  const FunctionSpace& w3 = adv_inc.fs();
  const Mesh& mesh = w3.mesh();
  const auto adjacent = ops::adjacent_face(mesh);
  Kokkos::View<int**> next("cell_next", mesh.ncells_2d_with_ghost(), 4);
  {
    const auto host = Kokkos::create_mirror_view(next);
    for (int cell = 0; cell < mesh.ncells_2d_with_ghost(); ++cell)
      for (int f = 0; f < 4; ++f) host(cell, f) = mesh.cell_next(f, cell);
    Kokkos::deep_copy(next, host);
  }
  const Kokkos::View<const int**> cell_next = next;
  const kernels::ConstMatrix m3_inv = model.constants->inverse_mass_matrix_w3().matrix();
  const auto adv = adv_inc.data();
  const kernels::ConstData w = wind.data();
  const kernels::Dofmap map_w2 = wind.fs().dofmap(), map_w3 = w3.dofmap();
  const int nlayers = w3.nlayers();
  builtins::setval_c(adv_inc, 0.0);
  psy::for_each_cell(
      "w3_advective_update", mesh.last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
        const auto neighbour_value = [&](const int face, const int k) {
          return recon(cell_next(cell, face), adjacent(cell, face), k);
        };
        if (do_h)
        for (int k = 0; k < nlayers; ++k) {
          const int ik = cell * nlayers + k, i = map_w3(cell, 0) + k;
          // horizontal
          const r_def u = 0.5 * (w(map_w2(cell, W2_W) + k) + w(map_w2(cell, W2_E) + k));
          const r_def t_W = (u > 0.0 && cell_next(cell, W2_W) >= 0) ? neighbour_value(W2_W, k) : recon(cell, W2_W, k);
          const r_def t_E = (u <= 0.0 && cell_next(cell, W2_E) >= 0) ? neighbour_value(W2_E, k) : recon(cell, W2_E, k);
          const r_def dtdx = t_E - t_W;
          const r_def v = -0.5 * (w(map_w2(cell, W2_S) + k) + w(map_w2(cell, W2_N) + k));
          const r_def t_S = (v > 0.0 && cell_next(cell, W2_S) >= 0) ? neighbour_value(W2_S, k) : recon(cell, W2_S, k);
          const r_def t_N = (v <= 0.0 && cell_next(cell, W2_N) >= 0) ? neighbour_value(W2_N, k) : recon(cell, W2_N, k);
          const r_def dtdy = t_N - t_S;
          adv(i) = adv(i) + m3_inv(ik, 0, 0) * (u * dtdx + v * dtdy);
        }
        if (do_v)
        for (int k = 0; k < nlayers; ++k) {
          const int ik = cell * nlayers + k, i = map_w3(cell, 0) + k;
          // vertical
          const int b = map_w2(cell, W2_B) + k;
          const r_def ww = 0.5 * (w(b) + w(b + 1));
          const r_def t_D = (ww > 0.0 && k > 0) ? recon(cell, 5, k - 1) : recon(cell, 4, k);
          const r_def t_U = (ww <= 0.0 && k < nlayers - 1) ? recon(cell, 4, k + 1) : recon(cell, 5, k);
          const r_def dtdz = t_U - t_D;
          adv(i) = adv(i) + m3_inv(ik, 0, 0) * ww * dtdz;
        }
      });
  adv_inc.set_dirty();
}

// field_np1 = a W3 field advected by the controller's wind (mol_advective_alg).
void mol_advective_w3(TransportController& tc, const Field& field_np1, const Field& field, const int field_index) {
  Model& model = tc.model;
  const NamelistTransport& t = model.settings.transport;
  check_mol_options(tc, field_index);
  const RkWeights rk = get_rk_transport_weights(t.runge_kutta_method);
  const FunctionSpace& w3 = field.fs();
  builtins::setval_X(field_np1, field);
  const Field field_n(field.fs_ptr(), "field_n"), rhs(field.fs_ptr(), "rhs"), rhs_field(field.fs_ptr(), "rhs_field");
  std::vector<Field> rk_field;
  for (int stage = 0; stage < rk.nstage; ++stage) rk_field.emplace_back(field.fs_ptr(), "rk_field");
  builtins::setval_X(field_n, field_np1);
  const Reconstruction recon("reconstruction", w3.mesh().ncells_2d(), 6, w3.nlayers());
  for (int stage = 0; stage < rk.nstage; ++stage) {
    const bool final_rk_stage = stage == rk.nstage - 1;
    builtins::setval_X(rk_field[stage], field_np1);
    rk_stage_state(rhs_field, rk, rk_field, stage);
    hori_reconstruct(model, recon, rhs_field);
    vert_w3_reconstruct(model, recon, rhs_field, t.log_space[field_index], t.reversible[field_index] && final_rk_stage);
    exchange_reconstruction(recon, field.fs_ptr(), 1);
    w3_advective_update(model, rhs, recon, tc.transporting_wind);
    builtins::X_minus_bY(field_np1, field_n, tc.dt_substep, rhs);
  }
  log_field_minmax(LogLevel::Debug, "field_np1: end_of_advective_step", field_np1);
}

// Port of project_ws_to_w2_operator_code: the operator taking Cartesian
// component `direction` of a velocity in W3 to its weak projection on W2.
const Operator& get_project_to_w2(Model& model, const int direction) {
  Operator& op = model.transport.project_to_w2[direction];
  if (!op.is_initialised()) {
    const auto w2 = model.fs(FsKind::W2), w3 = model.fs(FsKind::W3);
    op = Operator(w2, w3, "project_to_w2");
    const Coordinates& c = model.coordinates;
    const auto g = ops::make_geometry(c);
    const kernels::QuadratureViews& q = model.constants->quadrature();
    const kernels::Basis basis_w2 = w2->basis_at(q.points, false), basis_ws = w3->basis_at(q.points, false);
    const kernels::Basis basis_wx = c.chi[0].fs().basis_at(q.points, false);
    const kernels::Basis diff_basis_wx = c.chi[0].fs().basis_at(q.points, true);
    const auto m = op.matrix();
    const int nlayers = w2->nlayers(), ndf_w2 = w2->ndf(), ndf_ws = w3->ndf(), nqp_h = q.nqp_h, nqp_v = q.nqp_v;
    const auto wh = q.wqp_h, wv = q.wqp_v;
    psy::for_each_cell(
        "project_ws_to_w2_operator", w2->mesh().last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
          const int ipanel = static_cast<int>(g.panel_id(g.map_pid(cell, 0)));
          r_def chi1_e[kernels::max_ndf_chi], chi2_e[kernels::max_ndf_chi], chi3_e[kernels::max_ndf_chi];
          for (int k = 0; k < nlayers; ++k) {
            kernels::gather_chi(g, cell, k, chi1_e, chi2_e, chi3_e);
            const int ik = cell * nlayers + k;
            for (int df2 = 0; df2 < ndf_w2; ++df2)
              for (int dfs = 0; dfs < ndf_ws; ++dfs) m(ik, df2, dfs) = 0.0;
            for (int qp_v = 0; qp_v < nqp_v; ++qp_v)
              for (int qp_h = 0; qp_h < nqp_h; ++qp_h) {
                const int p = qp_h + qp_v * nqp_h;
                r_def jac[3][3], detj;
                coords::pointwise_coordinate_jacobian(g.transform, g.ndf_chi, chi1_e, chi2_e, chi3_e, ipanel, basis_wx,
                                                      diff_basis_wx, p, jac, detj);
                for (int dfs = 0; dfs < ndf_ws; ++dfs) {
                  r_def a3d[3] = {0.0, 0.0, 0.0};
                  a3d[direction] = basis_ws(0, dfs, p);
                  for (int df2 = 0; df2 < ndf_w2; ++df2) {
                    r_def dot = 0.0;
                    for (int i = 0; i < 3; ++i) {
                      r_def v = 0.0;
                      for (int j = 0; j < 3; ++j) v = coords::matmul_step(v, jac[i][j], basis_w2(j, df2, p));
                      dot = dot + v * a3d[i];
                    }
                    m(ik, df2, dfs) = m(ik, df2, dfs) + wh(qp_h) * wv(qp_v) * dot;
                  }
                }
              }
          }
        });
  }
  return op;
}

// rhs_u = the change in the wind from advection by itself, as a W2 residual.
template <class Transport>
void wind_transport_with(Model& model, const Field& rhs_u, const Field& wind_n, const Transport& transport_component);

void wind_transport(TransportController& tc, const Field& rhs_u, const Field& wind_n, const int field_index) {
  wind_transport_with(tc.model, rhs_u, wind_n, [&](const Field& np1, const Field& n) {
    mol_advective_w3(tc, np1, n, field_index);
  });
}

// Port of wind_transport_alg for advective transport of the wind's
// Cartesian components (not native W2), with the components transported
// by `transport_component(np1, n)`.
template <class Transport>
void wind_transport_with(Model& model, const Field& rhs_u, const Field& wind_n, const Transport& transport_component) {
  // With the semi-implicit momentum equation the wind is not transported:
  // its advection is in the right-hand side of the solver.
  if (model.settings.si_momentum_equation) {
    builtins::setval_c(rhs_u, 0.0);
    return;
  }

  const auto w3 = model.fs(FsKind::W3);
  std::array<Field, 3> u_w3_n, u_w3_np1, u_w3_inc;
  for (int dir = 0; dir < 3; ++dir) {
    u_w3_n[dir] = Field(w3);
    u_w3_np1[dir] = Field(w3);
    u_w3_inc[dir] = Field(w3);
  }
  dg_convert_hdiv_native(model, u_w3_n, wind_n);
  for (int dir = 0; dir < 3; ++dir) transport_component(u_w3_np1[dir], u_w3_n[dir]);
  for (int dir = 0; dir < 3; ++dir) builtins::X_minus_Y(u_w3_inc[dir], u_w3_np1[dir], u_w3_n[dir]);
  builtins::setval_c(rhs_u, 0.0);
  for (int dir = 0; dir < 3; ++dir) ops::matrix_vector(rhs_u, u_w3_inc[dir], get_project_to_w2(model, dir));
  ops::enforce_bc(rhs_u);

  // Debugging aid: LFRIC_DUMP_WIND=n writes the fields of the n-th call as
  // raw binary, to compare with the same dump from the Fortran.
  static int call_count = 0;
  ++call_count;
  if (const char* which = std::getenv("LFRIC_DUMP_WIND"); which && std::atoi(which) == call_count) {
    const auto dump = [](const std::string& name, const Field& f) {
      std::FILE* out = std::fopen(name.c_str(), "wb");
      std::fwrite(f.data().data(), sizeof(r_def), f.data().extent(0), out);
      std::fclose(out);
    };
    for (int dir = 0; dir < 3; ++dir) {
      dump("dbg_un_" + std::to_string(dir + 1) + ".bin", u_w3_n[dir]);
      dump("dbg_unp1_" + std::to_string(dir + 1) + ".bin", u_w3_np1[dir]);
    }
    dump("dbg_wind.bin", wind_n);
    dump("dbg_rhs.bin", rhs_u);
  }
  log_field_minmax(LogLevel::Debug, "advection increment", rhs_u);
}

}  // namespace

void gungho_transport_control_alg(Model& model, const Bundle& advection_inc, const Bundle& advected_fields,
                                  const Field& wind_np1, const Field& wind_n_in, const Stepper stepper,
                                  const std::array<Field, 6>* mr_out, const std::array<Field, 6>* mr_in,
                                  const TransportOuterState* os) {
  const bool moist = model.settings.moisture_formulation != "dry";
  if (moist && (mr_out == nullptr || mr_in == nullptr))
    throw std::runtime_error("gungho_model port: moisture transport needs the mixing ratios");
  const NamelistTransport& tt = model.settings.transport;
  const int outer = os ? os->outer : 1;
  const bool cheap = tt.cheap_update;
  if (cheap && (stepper != Stepper::siqn || os == nullptr || os->prev_inc == nullptr || os->wind_prev == nullptr))
    throw std::runtime_error("Cheap transport update not implemented for this stepper");
  if (cheap && (moist || tt.consistent_metric || tt.scheme[tt.index_of("density")] != 3))
    throw std::runtime_error("gungho_model port: the cheap update is ported for dry split transport only");
  const bool cheap_update_step = cheap && outer > 1;
  // wind_for_adv: after the second outer iteration the cheap update starts
  // from the wind it last transported with.
  const Field& wind_n = (cheap && outer > 2) ? *os->wind_prev : wind_n_in;
  // rho_d_latest: the reference density, advanced by the last increment.
  Field rho_d_latest;
  if (os && os->rho_d_n) {
    if (cheap_update_step) {
      rho_d_latest = Field(os->rho_d_n->fs_ptr(), "rho_d_latest");
      builtins::X_plus_Y(rho_d_latest, *os->rho_d_n, (*os->prev_inc)[igh_d]);
    } else {
      rho_d_latest = *os->rho_d_n;
    }
  }
  Field wind_adv;
  if (tt.consistent_metric) {
    // consistent_wind_alg: the controller is first set up with the given
    // winds (its diagnostics are logged), then again with the consistent wind.
    {
      TransportController first = initialise_transport_controller(model, wind_n, wind_np1, stepper);
      if (tt.scheme[tt.index_of("density")] == 3) {
        FfslTransport ffirst(model);
        ffirst.transporting_wind = first.transporting_wind;
        ffirst.dt_substep = first.dt_substep;
        if (tt.adjust_vhv_wind) ffirst.initialise_watkins();
        else ffirst.get_ffsl_precomputations();
      }
      finish_transport_controller(model, first);
    }
    wind_adv = consistent_wind(model, wind_n, wind_np1, stepper);
  }
  TransportController tc = tt.consistent_metric
                               ? initialise_transport_controller(model, wind_adv, wind_adv, stepper)
                               : initialise_transport_controller(model, wind_n, wind_np1, stepper, cheap_update_step);

  const NamelistTransport& t = model.settings.transport;
  for (const Field& f : advection_inc) builtins::setval_c(f, 0.0);
  if (t.scheme[t.index_of("density")] != 3) finish_transport_controller(model, tc);
  if (t.scheme[t.index_of("density")] == 3) {
    // Split FFSL transport (ffsl.cpp).
    // A planar mesh has no panel edges, so 'none' is the only treatment there.
    const bool planar = !model.u.fs().mesh().is_spherical();
    const bool edges_ok = planar ? (t.panel_edge_treatment == "none" || t.panel_edge_treatment == "special_edges")
                                 : t.panel_edge_treatment == "special_edges";
    if (t.operators != "fv" || (t.substep_transport != "off" && t.substep_transport != "adaptive") || !edges_ok)
      throw std::runtime_error("gungho_model port: this combination of FFSL transport options is not ported");
    // Adaptive substepping substeps (not ported) when the 3D Lipschitz number is large.
    if (t.substep_transport == "adaptive" && tc.max_lipschitz_3d > 0.95)
      throw std::runtime_error("gungho_model port: transport substepping is not ported");
    FfslTransport ftc(model);
    ftc.transporting_wind = tc.transporting_wind;
    ftc.dt_substep = tc.dt_substep;
    ftc.cheap_update_step = cheap_update_step;
    ftc.outer = os ? os->outer : 0;
    if (cheap_update_step) {  // the controller's wind_n_rtran and wind_np1_rtran
      ftc.wind_n = wind_n;
      ftc.wind_np1 = wind_np1;
    }
    ftc.ref_field = Field(advected_fields[igh_d].fs_ptr(), "ref_field_rtran");
    builtins::setval_X(ftc.ref_field, rho_d_latest.is_initialised() ? rho_d_latest : advected_fields[igh_d]);
    if (t.adjust_vhv_wind) ftc.initialise_watkins();
    finish_transport_controller(model, tc);
    log_event("Transporting density...", LogLevel::Debug);
    {
      const int i = t.index_of("density");
      const Field rho_np1(advected_fields[igh_d].fs_ptr(), "rho_np1");
      ffsl_split_transport_field(ftc, rho_np1, advected_fields[igh_d], i);
      builtins::X_minus_Y(advection_inc[igh_d], rho_np1, advected_fields[igh_d]);
    }
    // check_reference_field (any field transported in consistent form)
    bool any_consistent = false;
    for (const int e : t.equation_form) any_consistent = any_consistent || e == 3;
    if (any_consistent && !ftc.get_flux_precomputations().check_all_reference_field())
      throw std::runtime_error("gungho_model port: recovering from unsafe reference fields is not ported");
    log_event("Transporting wind...", LogLevel::Debug);
    {
      const int i = t.index_of("wind");
      if (t.equation_form[i] != 2) throw std::runtime_error("gungho_model port: FFSL wind transport must be advective");
      wind_transport_with(model, advection_inc[igh_u], advected_fields[igh_u], [&](const Field& np1, const Field& n) {
        ffsl_split_transport_field(ftc, np1, n, i);
      });
    }
    if (moist) {
      // moist_mr_transport_alg: the first nummr_to_transport (4) mixing
      // ratios are transported, the rest copied.
      log_event("Transporting moisture mixing ratio fields...", LogLevel::Debug);
      const int i = t.index_of("moisture");
      if (t.equation_form[i] != 3 && t.equation_form[i] != 2)
        throw std::runtime_error("gungho_model port: conservative moisture transport is not ported");
      constexpr int nummr_to_transport = 4;
      for (int imr = 0; imr < nummr_to_transport; ++imr) {
        const Field mr_np1((*mr_in)[imr].fs_ptr(), "mr_np1");
        ffsl_split_transport_field(ftc, mr_np1, (*mr_in)[imr], i);
        builtins::setval_X((*mr_out)[imr], mr_np1);
      }
      for (int imr = nummr_to_transport; imr < nummr; ++imr) builtins::setval_X((*mr_out)[imr], (*mr_in)[imr]);
    }
    log_event("Transporting potential temperature...", LogLevel::Debug);
    {
      const int i = t.index_of("potential_temperature");
      if (t.equation_form[i] != 3 && t.equation_form[i] != 2)
        throw std::runtime_error("gungho_model port: conservative split theta transport is not ported");
      const Field theta_np1(advected_fields[igh_t].fs_ptr(), "theta_np1");
      if (t.theta_variable == "virtual_dry") {
        // theta_transport_alg, theta_variable_virtual_dry: transport theta * (1 + mr_v / epsilon)
        const r_def recip_epsilon = gas_constant_h2o / model.settings.rd;
        const Field mfi(advected_fields[igh_t].fs_ptr(), "moist_factor_in"), mfo(advected_fields[igh_t].fs_ptr(), "moist_factor_out");
        const Field theta_vd_in(advected_fields[igh_t].fs_ptr(), "theta_vd_in"), theta_vd_out(advected_fields[igh_t].fs_ptr(), "theta_vd_out");
        builtins::a_times_X(mfi, recip_epsilon, (*mr_in)[imr_v]);
        builtins::a_times_X(mfo, recip_epsilon, (*mr_out)[imr_v]);
        // inc_a_plus_X(one, x): x = 1 + x
        for (const Field* f : {&mfi, &mfo}) {
          const auto d = f->data();
          psy::for_each_dof("inc_a_plus_X", f->fs().last_dof_annexed(), KOKKOS_LAMBDA(const int df) { d(df) = 1.0 + d(df); });
          f->set_dirty();
        }
        builtins::X_times_Y(theta_vd_in, advected_fields[igh_t], mfi);
        ffsl_split_transport_field(ftc, theta_vd_out, theta_vd_in, i);
        builtins::X_divideby_Y(theta_np1, theta_vd_out, mfo);
      } else {
        ffsl_split_transport_field(ftc, theta_np1, advected_fields[igh_t], i);
      }
      // The shifted mesh is in use here (theta in consistent form).
      if (moist && model.settings.theta_moist_source) theta_moist_source(ftc, theta_np1, *mr_out);
      if (t.adjust_theta) sort_column_above(theta_np1, model.height_wth, t.adjust_theta_above);
      builtins::X_minus_Y(advection_inc[igh_t], theta_np1, advected_fields[igh_t]);
    }
    if (os && os->tracer_hook) os->tracer_hook(ftc);  // the physics tracers (tracer_transport.cpp)
    if (cheap_update_step) {
      // The increments are relative to the advanced state: add the previous ones.
      builtins::inc_X_plus_Y(advection_inc[igh_d], (*os->prev_inc)[igh_d]);
      builtins::inc_X_plus_Y(advection_inc[igh_t], (*os->prev_inc)[igh_t]);
      builtins::inc_X_plus_Y(advection_inc[igh_u], (*os->prev_inc)[igh_u]);
    }
    return;
  }
  if (moist) throw std::runtime_error("gungho_model port: moisture transport is ported for split FFSL only");
  const bool edges_ok_mol = t.panel_edge_treatment == "none" ||
                            (t.panel_edge_treatment == "extended_mesh" && t.oned_reconstruction);
  if ((t.operators != "fv" && t.operators != "fem") || !edges_ok_mol || t.substep_transport != "off" ||
      t.calculate_detj != "upwind")
    throw std::runtime_error("gungho_model port: this combination of transport options is not ported");

  log_event("Transporting density...", LogLevel::Debug);
  {
    const int i = t.index_of("density");
    if (t.scheme[i] != 1 || t.splitting[i] != 1 || t.equation_form[i] != 1)
      throw std::runtime_error("gungho_model port: density transport must be 3D method of lines, conservative");
    const Field rho_np1(advected_fields[igh_d].fs_ptr(), "rho_np1");
    mol_conservative(tc, rho_np1, advected_fields[igh_d], i);
    builtins::X_minus_Y(advection_inc[igh_d], rho_np1, advected_fields[igh_d]);
  }

  log_event("Transporting wind...", LogLevel::Debug);
  {
    const int i = t.index_of("wind");
    if (t.scheme[i] != 1 || t.splitting[i] != 1 || t.equation_form[i] != 2)
      throw std::runtime_error("gungho_model port: wind transport must be 3D method of lines, advective");
    wind_transport(tc, advection_inc[igh_u], advected_fields[igh_u], i);
  }

  log_event("Transporting potential temperature...", LogLevel::Debug);
  {
    const int i = t.index_of("potential_temperature");
    if (t.scheme[i] != 1 || t.splitting[i] != 1 || t.equation_form[i] != 2)
      throw std::runtime_error("gungho_model port: theta transport must be 3D method of lines, advective");
    const Field theta_np1(advected_fields[igh_t].fs_ptr(), "theta_np1");
    mol_advective_wtheta(tc, theta_np1, advected_fields[igh_t], i);
    builtins::X_minus_Y(advection_inc[igh_t], theta_np1, advected_fields[igh_t]);
  }
}

// ---------------------------------------------------------------------------
// Method-of-lines split steps (mol_conservative_alg and mol_advective_alg in a
// horizontal or vertical direction of a split transport scheme)
// ---------------------------------------------------------------------------

void mol_split_step(FfslTransport& ftc, const int i, const int splitting, const int split_step, const Field& field_np1,
                    const Field& field, Field* flux) {
  Model& model = ftc.model;
  const NamelistTransport& t = model.settings.transport;
  if (t.operators != "fv" || model.k_h != 0 || model.k_v != 0)
    throw std::runtime_error("gungho_model port: split method-of-lines transport is ported for 'fv' at lowest order only");
  const Direction direction = get_splitting_direction(splitting, split_step);
  if (direction == Direction::d3) throw std::runtime_error("mol_split_step: not a split step");
  const bool do_h = direction == Direction::h, do_v = direction == Direction::v;
  // wind_precomputations: the Courant numbers on first use, then the number
  // of substeps for this direction and fraction of the step.
  if (!ftc.mol.computed)
    ftc.mol = mol_courant(model, ftc.transporting_wind, ftc.dt_substep,
                          ftc.wind_n.is_initialised() ? &ftc.wind_n : nullptr,
                          ftc.wind_np1.is_initialised() ? &ftc.wind_np1 : nullptr);
  const r_def eps_r_tran = 2.220446049250313e-16;
  const r_def frac_real = static_cast<r_def>(get_splitting_fraction(splitting, split_step));
  const r_def max_courant = (do_h ? ftc.mol.max_hori : ftc.mol.max_vert) / frac_real;
  const r_def cfl_limit = (do_h ? t.cfl_mol_2d_stab : t.cfl_mol_1d_stab) + eps_r_tran;
  const int number_substeps = 1 + static_cast<int>(max_courant / cfl_limit);
  const r_def step_factor = get_splitting_factor(splitting, split_step);
  const r_def dt_mol_substep = ftc.dt_substep * step_factor / static_cast<r_def>(number_substeps);
  const RkWeights rk = get_rk_transport_weights(t.runge_kutta_method);
  const Field& wind = ftc.transporting_wind;
  const FunctionSpace& fs = field.fs();
  const bool wtheta = fs.kind() == FsKind::Wtheta;
  const bool conservative = t.equation_form[i] == 1;
  if (conservative && wtheta) throw std::runtime_error("Wtheta flux is undefined");
  if (t.equation_form[i] == 3) throw std::runtime_error("gungho_model port: split consistent method-of-lines transport is not ported");
  if (t.enforce_min_value[i]) throw std::runtime_error("gungho_model port: split method-of-lines with minimum values is not ported");
  const int hmono = t.horizontal_monotone[i], vmono = t.vertical_monotone[i];
  if (do_h && hmono != 1 && hmono != 2 && !(hmono == 3 && wtheta))
    throw std::runtime_error("gungho_model port: this horizontal monotonicity is not ported for split method of lines");
  if (do_v && vmono != 1 && vmono != 2)
    throw std::runtime_error("gungho_model port: this vertical monotonicity is not ported for split method of lines");

  std::vector<Field> rk_field;
  for (int stage = 0; stage < rk.nstage; ++stage) rk_field.emplace_back(field.fs_ptr(), "rk_field");
  const Field rhs_field(field.fs_ptr(), "rhs_field"), field_n(field.fs_ptr(), "field_n"), rhs(field.fs_ptr(), "rhs");
  builtins::setval_X(field_np1, field);
  const Reconstruction recon("reconstruction", fs.mesh().ncells_2d(), wtheta ? 4 : 6, fs.nlayers() + (wtheta ? 1 : 0));

  if (conservative) {
    const Field flux_step(wind.fs_ptr(), "flux_step");
    *flux = Field(wind.fs_ptr(), "sum_flux");
    builtins::setval_c(*flux, 0.0);
    const bool final_split_step = split_step == get_num_split_steps(splitting);
    for (int substep = 1; substep <= number_substeps; ++substep) {
      const bool final_substep = substep == number_substeps;
      builtins::setval_X(field_n, field_np1);
      for (int stage = 0; stage < rk.nstage; ++stage) {
        const bool final_rk_stage = stage == rk.nstage - 1;
        builtins::setval_X(rk_field[stage], field_np1);
        rk_stage_state(rhs_field, rk, rk_field, stage);
        bool do_flux, do_advective;
        if (!final_rk_stage) {
          do_flux = false;
          do_advective = true;
        } else if (!final_split_step || !final_substep) {
          do_flux = true;
          do_advective = true;
        } else {
          do_flux = true;
          do_advective = false;
        }
        // reconstruct_w3_field_alg in this direction
        if (do_h) hori_reconstruct(model, recon, rhs_field);
        if (do_v) vert_w3_reconstruct(model, recon, rhs_field, t.log_space[i], t.reversible[i] && final_rk_stage);
        exchange_reconstruction(recon, field.fs_ptr(), 1);
        if (do_flux) mass_flux_from_reconstruction(flux_step, wind, recon, do_h, do_v);
        if (do_advective) {
          w3_advective_update(model, rhs, recon, wind, do_h, do_v);
          if (final_rk_stage && ((do_h && hmono == 2) || (do_v && vmono == 2)))
            monotonic_update(rhs, field_n, t.fv_horizontal_order / 2, dt_mol_substep, do_h && hmono == 2,
                             do_v && vmono == 2);
          builtins::X_minus_bY(field_np1, field_n, dt_mol_substep, rhs);
        }
      }
      builtins::inc_X_plus_bY(*flux, dt_mol_substep, flux_step);
    }
    if (t.field_names[i] == t.dry_field_name) {
      char line[96];
      std::snprintf(line, sizeof line, "Transport: number of MoL substeps in %s direction = %4d",
                    do_h ? "horizontal" : "vertical", number_substeps);
      log_event(line);
    }
    return;
  }

  // Advective form.
  const Field u_grad_f(field.fs_ptr(), "u_grad_f");
  for (int substep = 1; substep <= number_substeps; ++substep) {
    builtins::setval_X(field_n, field_np1);
    for (int stage = 0; stage < rk.nstage; ++stage) {
      const bool final_rk_stage = stage == rk.nstage - 1;
      builtins::setval_X(rk_field[stage], field_np1);
      rk_stage_state(rhs_field, rk, rk_field, stage);
      if (wtheta) {
        // wt_advective_update_alg
        builtins::setval_c(u_grad_f, 0.0);
        if (do_h) {
          hori_reconstruct(model, recon, rhs_field, hmono == 3);
          exchange_reconstruction(recon, field.fs_ptr(), 1);
          poly_adv_update(u_grad_f, recon, wind);
        } else {
          poly1d_vert_adv(model, u_grad_f, wind, rhs_field, t.log_space[i], t.reversible[i] && final_rk_stage);
        }
        builtins::X_times_Y(rhs, u_grad_f, get_mm_wtheta_lumped_inv(model));
      } else {
        if (do_h) hori_reconstruct(model, recon, rhs_field);
        if (do_v) vert_w3_reconstruct(model, recon, rhs_field, t.log_space[i], t.reversible[i] && final_rk_stage);
        exchange_reconstruction(recon, field.fs_ptr(), 1);
        w3_advective_update(model, rhs, recon, wind, do_h, do_v);
      }
      if (final_rk_stage && ((do_h && hmono == 2) || (do_v && vmono == 2)))
        monotonic_update(rhs, field_n, t.fv_horizontal_order / 2, dt_mol_substep, do_h && hmono == 2,
                         do_v && vmono == 2);
      builtins::X_minus_bY(field_np1, field_n, dt_mol_substep, rhs);
    }
  }
  log_field_minmax(LogLevel::Debug, "field_np1: end_of_advective_step", field_np1);
}

}  // namespace gungho_model
