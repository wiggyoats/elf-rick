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

#include "applications/gungho_model/lam.hpp"
#include "applications/gungho_model/gungho_model.hpp"
#include "applications/gungho_model/physics.hpp"
#include "applications/gungho_model/semi_implicit.hpp"
#include "applications/gungho_model/transport_kernels.hpp"
#include "applications/gungho_model/sample_field_kernel.hpp"
#include "applications/gungho_model/wind_ws_kernels.hpp"
#include "infrastructure/invoke.hpp"
#include "support/fortran_format.hpp"
#include "infrastructure/log.hpp"
#include "infrastructure/psy.hpp"
#include "infrastructure/quadrature.hpp"
#include "components/science/algorithms.hpp"
#include "components/science/builtins.hpp"
#include "science/gungho/dynamics.hpp"
#include "applications/gungho_model/ffsl.hpp"
#include "applications/gungho_model/ffsl_kernels.hpp"
#include "components/science/kernels.hpp"
#include "components/science/operators.hpp"

namespace gungho_model {

using namespace lfric;
namespace tk = transport_kernels;

namespace {

// Dofs of a lowest-order W2 cell: the faces W, S, E, N, bottom, top.
enum { W2_W = 0, W2_S = 1, W2_E = 2, W2_N = 3, W2_B = 4, W2_T = 5 };

// ---------------------------------------------------------------------------
// Mesh-dependent constants
// ---------------------------------------------------------------------------

}  // namespace

// get_detj_at_w3_fv on the shifted mesh (aerosol_ukca_alg's detj_shifted): the diagonal of its W3 mass matrix.
Field compute_detj_at_w3_shifted(Model& model) {
  if (!model.shifted || !model.shifted->constants)
    throw std::runtime_error("gungho_model port: detj on the shifted mesh needs the shifted mesh, which transport did not build");
  const Field d(model.spaces.get_fs(model.shifted->meshes.prime, 0, 0, FsKind::W3), "detj_at_w3_shifted");
  builtins::setval_c(d, 0.0);
  ops::mm_diagonal(d, model.shifted->constants->mass_matrix(FsKind::W3));
  return d;
}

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
    // transport_constants_mod: calc_detj_at_w3_kernel_type on the owned cells and the whole halo.
    detj = compute_detj_at_w3_extended(model.coordinates, model.fs(FsKind::W3));
  }
  return detj;
}

// Port of get_detj_at_w2_fv: det J at each W2 node, averaged over the cells
// that share it, for the mesh of the given coordinates and W2 space.
Field compute_detj_at_w2(const Coordinates& coordinates, const std::shared_ptr<const FunctionSpace>& w2) {
  const Field detj(w2, "detj_at_w2");
  const Field multiplicity(w2, "multiplicity_w2");
  builtins::setval_c(detj, 0.0);
  psy::invoke(kernels::calc_detj_at_w2_kernel{coordinates.transform}, detj, coordinates.chi, coordinates.panel_id);
  builtins::setval_c(multiplicity, 0.0);
  psy::invoke(kernels::multiplicity_kernel{}, multiplicity);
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
    const Coordinates& c = model.coordinates;
    psy::invoke(tk::calc_directional_detj_at_w2_kernel{c.transform}, detj, c.chi, c.panel_id, direction);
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
  psy::invoke(tk::calc_upwind_detj_at_w2_kernel{}, detj, above, below, advecting_wind);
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
  // wind_precomputations' wind_3d: a copy of the transporting wind that the method-of-lines kernels read (and
  // halo-exchange), so the controller's own wind keeps the annexed values its builtins computed on this process.
  Field wind_3d;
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
  psy::invoke(ffsl_k::fv_divergence_3d_kernel{}, divergence, mass_flux, detj_w3);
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

  tc.wind_3d = Field(wind_n.fs_ptr(), "wind_3d");
  builtins::setval_X(tc.wind_3d, tc.transporting_wind);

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

  // As wind_precomputations%compute_courant: split_w2_field_kernel gives the
  // horizontal (W2H) and vertical (W2V) Courant numbers at every order. The
  // face selectors are passed but unused above lowest order.
  const bool lowest_order = model.k_h == 0 && model.k_v == 0;
  const auto w2h = model.fs(FsKind::W2H), w2v = model.fs(FsKind::W2V);
  const Field courant_hori(w2h, "courant_hori"), courant_vert(w2v, "courant_vert");
  {
    const FfslMeshConstants& fc = get_ffsl_mesh_constants(model);
    psy::invoke(sci_k::split_w2_field_kernel<>{}, courant_hori, courant_vert, courant_3d,
                psy::read_only(fc.face_selector_ew, *fc.w3_2d), psy::read_only(fc.face_selector_ns, *fc.w3_2d));
  }

  // The maximum vertical Courant number: choice of method.
  if (t.max_vert_cfl_calc == "dep_point") {
    // From the vertical departure distance (calc_vert_dep_pts, time-averaged
    // wind: at this point both winds are the transporting wind), before it is
    // capped; it replaces the vertical Courant number.
    if (!lowest_order)
      throw std::runtime_error("gungho_model port: above lowest order only max_vert_cfl_calc = 'uniform' is ported");
    if (model.settings.departure_vertical_method != "timeaverage")
      throw std::runtime_error("gungho_model port: only the 'timeaverage' vertical departure method is ported");
    // calc_vert_dep_pts averages the winds at the start and end of the step
    // the precomputations were given (both the transporting wind when only it
    // is known; not so for the cheap update, which transports with half their
    // difference).
    const auto wth = model.fs(FsKind::Wtheta);
    const Field vert_wind(w2v, "vert_wind"), vert_wind_np1(w2v, "vert_wind_np1");
    const Field frac_vert_wind(w2v, "frac_vert_wind");
    psy::invoke(tk::extract_w_kernel{}, vert_wind.viewed_on(wth), wind_n ? *wind_n : wind_3d);
    psy::invoke(tk::extract_w_kernel{}, vert_wind_np1.viewed_on(wth), wind_np1 ? *wind_np1 : wind_3d);
    builtins::inc_X_plus_Y(vert_wind, vert_wind_np1);
    builtins::inc_a_times_X(0.5, vert_wind);
    builtins::inc_a_times_X(tc.dt_substep, vert_wind);
    psy::invoke(ffsl_k::vert_dep_dist_ffsl_kernel{}, courant_vert, frac_vert_wind, vert_wind,
                get_detj_at_w3(model));
  } else if (t.max_vert_cfl_calc != "uniform") {
    throw std::runtime_error("gungho_model port: unknown max_vert_cfl_calc");
  }
  const r_def max_courant_vert = max_abs(courant_vert);

  r_def max_courant_hori, max_courant_3d;
  if (lowest_order) {
    // The total CFL of each cell (calc_max_cfl_kernel): sum of the largest
    // per direction. No exchange first: it runs over owned cells with no
    // stencil (wind_precomputations_mod_psy.f90:576-580).
    const Field sum_courant_3d(w3, "sum_courant_3d"), sum_courant_hori(w3, "sum_courant_hori");
    psy::invoke(tk::calc_max_cfl_kernel{}, sum_courant_3d, sum_courant_hori, courant_hori, courant_vert);
    max_courant_hori = max_abs(sum_courant_hori);
    max_courant_3d = max_abs(sum_courant_3d);
  } else {
    // For higher order elements, just the maximum of the components.
    if (t.max_vert_cfl_calc != "uniform")
      throw std::runtime_error("gungho_model port: above lowest order only max_vert_cfl_calc = 'uniform' is ported");
    max_courant_hori = max_abs(courant_hori);
    max_courant_3d = std::max(max_courant_hori, max_courant_vert);
  }
  log_event("Transport: max horizontal MoL Courant " + fortran_e(max_courant_hori, 16, 8));
  log_event("Transport: max vertical MoL Courant " + fortran_e(max_courant_vert, 16, 8));
  log_event("Transport: max total MoL Courant " + fortran_e(max_courant_3d, 16, 8));
  return MolCourant{true, max_courant_hori, max_courant_vert, max_courant_3d};
}

int get_number_mol_substeps(TransportController& tc) {
  if (!tc.courant_computed) compute_courant(tc);
  return tc.num_mol_3d_substeps;
}

}  // namespace

// Port of extend_chi_field_code (get_extended_coordinates): the coordinates
// with every halo cell in another panel moved into the panel of this
// process's first cell, continuing that panel across the edge.
std::array<Field, 3> compute_extended_coordinates(const Coordinates& c);
const std::array<Field, 3>& get_extended_coordinates(Model& model) {
  std::array<Field, 3>& ext = model.transport.extended_chi;
  if (!ext[0].is_initialised()) ext = compute_extended_coordinates(model.coordinates);
  return ext;
}

std::array<Field, 3> compute_extended_coordinates(const Coordinates& c) {
  std::array<Field, 3> ext;
  if (c.transform.xyz) throw std::runtime_error("Extended coordinates only implemented for native coord_system option");
  if (c.chi[0].fs().ndf() > kernels::max_ndf_chi)
    throw std::runtime_error("Coordinate space order is too high for the kernels");
  for (int d = 0; d < 3; ++d) ext[d] = Field(c.chi[d].fs_ptr(), "extended_chi");
  const Mesh& mesh = c.chi[0].fs().mesh();
  psy::invoke(tk::extend_chi_field_kernel{}, ext, c.chi, c.panel_id, psy::halo_depth(mesh.halo_depth()));
  // the halo holds the extended values: never exchange them
  for (const Field& f : ext) f.set_clean(mesh.halo_depth());
  return ext;
}

// calc_detj_at_w3_code on the owned cells and the whole halo, from the extended coordinates of `c` (on `w3`).
Field compute_detj_at_w3_extended(const Coordinates& coords, const std::shared_ptr<const FunctionSpace>& w3) {
  Coordinates c = coords;
  const std::array<Field, 3> ext = compute_extended_coordinates(coords);
  for (int d = 0; d < 3; ++d) c.chi[d] = ext[d];
  if (c.chi[0].fs().ndf() > kernels::max_ndf_chi)
    throw std::runtime_error("Coordinate space order is too high for the kernels");
  const Field detj(w3, "detj_at_w3");
  psy::invoke(tk::calc_detj_at_w3_kernel{c.transform}, detj, c.chi, c.panel_id,
              psy::halo_depth(detj.fs().mesh().halo_depth()));
  return detj;
}

namespace {

constexpr int ext_mesh_stencil_depth = 6;

// Port of initialise_remap_on_extended_mesh (init_remap_on_extended_mesh_code,
// linear remap): for each halo cell in another panel, the two cells of the
// halo panel, along the line through it in the direction that crosses the
// edge, nearest its extended position, and the linear interpolation
// weights. As in the Fortran the two cells are held as their positions in
// that line (the two branches of the cross stencil, joined), in multidata
// W3 data on the 2D mesh.
void init_remap_on_extended_mesh(Model& model) {
  TransportConstants& tc = model.transport;
  if (tc.ext_remap_fs) return;
  const bool linear_remap = !model.settings.transport.panel_edge_high_order;
  const int ndata = linear_remap ? 2 : 4;
  const Coordinates& c = model.coordinates;
  const std::array<Field, 3>& ext = get_extended_coordinates(model);
  const Mesh& mesh = c.chi[0].fs().mesh();
  const auto remap_fs = model.spaces.get_fs(model.meshes.twod, 0, 0, FsKind::W3, ndata, true);
  // (psykal_lite_transport_mod's invoke: the halo cells, the stencils of chi and panel_id at the given depths)
  const Field remap_weights(remap_fs, "ext_remap_weights");
  const FieldT<int> remap_indices(remap_fs, "ext_remap_indices");
  psy::invoke(tk::init_remap_on_extended_mesh_kernel{}, remap_weights, remap_indices, ext,
              psy::stencil(c.chi, ext_mesh_stencil_depth), psy::stencil(c.panel_id, ext_mesh_stencil_depth), linear_remap,
              ndata, psy::halo_depth(mesh.halo_depth()));
  const lfric::View<r_def*> weights = remap_weights.data();
  const lfric::View<int*> indices = remap_indices.data();
  tc.ext_remap_weights = weights;
  tc.ext_remap_indices = indices;
  tc.ext_remap_fs = remap_fs;
}

// Port of remap_on_extended_mesh (remap_on_extended_mesh_alg_mod and the hand-written PSy layer
// invoke_remap_on_extended_mesh_kernel_type): a copy of the field whose halo cells, to the given depth, in another
// panel take the values interpolated onto their extended positions; `monotone` clips the cubic remap to the range of
// its four values, and `enforce_minvalue` the result to `minvalue`. The weights are the prime mesh's: they depend
// only on the cells' horizontal positions, which the shifted mesh shares.
Field remap_on_extended_mesh(Model& model, const Field& field, const int depth_in, const bool monotone = false,
                             const bool enforce_minvalue = false, const r_def minvalue = 0.0) {
  init_remap_on_extended_mesh(model);
  const TransportConstants& tc = model.transport;
  const FunctionSpace& fs = field.fs();
  fs.stencil_cross2d(ext_mesh_stencil_depth);  // the field's own 2D stencil, which LFRic builds here (and warns about)
  const Mesh& mesh = fs.mesh();
  // Ensure remapping depth is not larger than the halo depth
  const int depth = std::min(depth_in, mesh.halo_depth());
  // The field is exchanged to the whole halo: the interpolation along a panel edge may need many points.
  if (field.is_dirty(mesh.halo_depth())) field.halo_exchange(mesh.halo_depth());
  const Field remap(field.fs_ptr(), "remap_field");
  builtins::setval_X(remap, field);
  remap.halo_exchange(mesh.halo_depth());
  const int ndata = model.settings.transport.panel_edge_high_order ? 4 : 2;
  psy::invoke(tk::remap_on_extended_mesh_kernel{}, remap, psy::stencil(field, ext_mesh_stencil_depth),
              psy::read_only(tc.ext_remap_weights, *tc.ext_remap_fs, mesh.halo_depth()),
              psy::read_only(tc.ext_remap_indices, *tc.ext_remap_fs, mesh.halo_depth()), model.coordinates.panel_id,
              ndata, monotone, enforce_minvalue, minvalue, psy::halo_depth(depth));
  // The Fortran's PSy layer marks the remapped levels clean without a set_dirty first, so the levels beyond them
  // keep their exchanged values and stay clean.
  remap.set_clean(mesh.halo_depth());
  return remap;
}

// ---------------------------------------------------------------------------
// Method-of-lines transport of a W3 field in conservative form (ports of
// mol_conservative_alg, advective_and_flux_alg, reconstruct_w3_field_alg and
// end_of_conservative_step_alg for one forward-Euler stage)
// ---------------------------------------------------------------------------

// The reconstruction is a multidata field, as in the Fortran: on W3 (or Wtheta, one more level per column) with ndata
// = 2, 4 or 6 values per dof, layer first, holding for each cell the value on every face the cell is upwind of
// (W S E N bottom top). invoke exchanges it like any field, once, when a kernel reads it in the halo.
using Reconstruction = Field;

// A reconstruction field with `ndata` values per dof on the W3 or Wtheta space of `fs` (get_fs with ndata_first
// = .false.).
Field make_reconstruction(Model& model, const FunctionSpace& fs, const int ndata, const std::string& name) {
  return Field(model.spaces.get_fs(fs.mesh_ptr(), fs.element_order_h(), fs.element_order_v(), fs.kind(), ndata, false),
               name);
}

// Port of get_hori_w3_mol_coeffs / get_hori_wt_mol_coeffs: the horizontal reconstruction weights, a W3 multidata
// field on the 2D mesh (for each column, ndata = 4 faces (or top edges) x the stencil's cells), from
// poly1d_flux_coeffs / poly2d_flux_coeffs (W3) or poly1d_advective_coeffs / poly2d_advective_coeffs (Wtheta, with
// for_wtheta) through invoke. The W3 kernels work at mid-height of the top layer with Gaussian quadrature over the
// cells and their side faces; the Wtheta ones at the top of the model with Gauss-Lobatto points over the cells and
// Gaussian points along the top edges.
const Field& get_hori_mol_coeffs(Model& model, const bool for_wtheta) {
  Field& coeffs = for_wtheta ? model.transport.hori_wt_mol_coeffs : model.transport.hori_w3_mol_coeffs;
  if (coeffs.is_initialised()) return coeffs;
  const NamelistTransport& t = model.settings.transport;
  const int order = t.fv_horizontal_order;
  const bool oned = t.oned_reconstruction;
  if (order != 2)
    throw std::runtime_error(std::string("gungho_model port: ") + (oned ? "1D" : "2D") +
                             " horizontal reconstruction is ported for order 2 only");
  // With the 1D reconstruction on the extended mesh the coordinates are the extended ones and every point is in the
  // owned panel. (The extended mass-matrix diagonal LFRic builds equals the plain one: owned cells keep their
  // coordinates and the halo values are exchanged.)
  const bool extended_mesh = oned && t.panel_edge_treatment == "extended_mesh";
  Coordinates c = model.coordinates;
  if (extended_mesh) {
    const std::array<Field, 3>& ext = get_extended_coordinates(model);
    for (int d = 0; d < 3; ++d) c.chi[d] = ext[d];
  }
  if (!c.transform.xyz && c.transform.to_stretch)
    throw std::runtime_error("gungho_model port: stretched meshes are not ported");
  if (for_wtheta && !model.transport.mm_wtheta_diag.is_initialised()) {
    model.transport.mm_wtheta_diag = Field(model.fs(FsKind::Wtheta), "mm_wtheta_diag");
    builtins::setval_c(model.transport.mm_wtheta_diag, 0.0);
    ops::mm_diagonal(model.transport.mm_wtheta_diag, model.constants->mass_matrix(FsKind::Wtheta));
  }
  const Field& mm_diag = for_wtheta ? model.transport.mm_wtheta_diag : get_mm_w3_diag(model);
  const Mesh& mesh = mm_diag.fs().mesh();
  const bool spherical = mesh.is_spherical();
  const LocalMesh& lm = mesh.local_mesh();
  const r_def domain_x = lm.domain_max_x - lm.domain_min_x, domain_y = lm.domain_max_y - lm.domain_min_y;
  r_def transform_radius = 0.0;
  if ((oned ? spherical : true) && !c.transform.xyz) {
    r_def chi3_min, chi3_max;
    builtins::field_min_max(c.chi[2], chi3_min, chi3_max);
    transform_radius = 1.0 + std::fabs(chi3_min);
  }
  const int stencil_extent = order / 2, nlayers = mesh.nlayers(), nfaces_re_h = 4;
  const int stencil_size = oned ? order + 1 : 1 + 2 * order + order * order;
  const int ndata = 4 * stencil_size;
  coeffs = Field(model.spaces.get_fs(model.meshes.twod, 0, 0, FsKind::W3, ndata, true),
                 for_wtheta ? "hori_wt_mol_coeffs" : "hori_w3_mol_coeffs");
  const auto chi = psy::stencil(c.chi, stencil_extent);
  const auto mdiag = psy::stencil(mm_diag, stencil_extent);
  const auto pid = psy::stencil(c.panel_id, stencil_extent);
  // Wtheta: Gauss-Lobatto points over the cell, two levels; W3: Gaussian points, order + 1 each way.
  const QuadratureXYoZ qr_rule = for_wtheta ? QuadratureXYoZ(order + 3, order + 3, 2, gauss_lobatto_rule)
                                            : QuadratureXYoZ(order + 1, order + 1, order + 1);
  const kernels::QuadratureViews qr(qr_rule);
  const int face_points = oned ? 1 : order + 1;
  if (for_wtheta) {
    const QuadratureFace qre = QuadratureFace::horizontal_edges(face_points);
    if (oned)
      psy::invoke(tk::poly1d_advective_coeffs_kernel{c.transform, spherical}, coeffs, mdiag, chi, pid, ndata, order,
                  nfaces_re_h, transform_radius, domain_x, domain_y, extended_mesh, nlayers, qr, qre);
    else
      psy::invoke(tk::poly2d_advective_coeffs_kernel{c.transform, spherical}, coeffs, mdiag, chi, pid, ndata, order,
                  nfaces_re_h, stencil_size, transform_radius, domain_x, domain_y, nlayers, qr, qre);
  } else {
    const QuadratureFace qrf(face_points, 1);
    if (oned)
      psy::invoke(tk::poly1d_flux_coeffs_kernel{c.transform, spherical}, coeffs, mdiag, chi, pid, ndata, order,
                  transform_radius, domain_x, domain_y, extended_mesh, nlayers, qr, qrf);
    else
      psy::invoke(tk::poly2d_flux_coeffs_kernel{c.transform, spherical}, coeffs, mdiag, chi, pid, ndata, order, stencil_size,
                  transform_radius, domain_x, domain_y, nlayers, qr, qrf);
  }
  return coeffs;
}

// Port of get_vert_w3_mol_coeffs / get_reversible_vert_w3_mol_coeffs: a Wtheta multidata field, ndata values per
// level, from poly1d_vert_flux_coeffs_kernel with the Gaussian rule of fv_vertical_order + 1 points.
const Field& get_vert_w3_mol_coeffs(Model& model, const bool reversible, const int global_order, const int ndata) {
  Field& coeffs = reversible ? model.transport.rev_vert_w3_mol_coeffs : model.transport.vert_w3_mol_coeffs;
  if (!coeffs.is_initialised()) {
    const NamelistTransport& t = model.settings.transport;
    const FunctionSpace& wth = model.height_wth.fs();
    if (std::min(global_order, wth.nlayers() - 1) + 1 > kernels::max_ndf_local)
      throw std::runtime_error("poly1d_vert_flux_coeffs: order too high");
    const kernels::QuadratureViews qr(
        QuadratureXYoZ(t.fv_vertical_order + 1, t.fv_vertical_order + 1, t.fv_vertical_order + 1));
    coeffs = Field(model.spaces.get_fs(wth.mesh_ptr(), wth.element_order_h(), wth.element_order_v(), FsKind::Wtheta,
                                       ndata, true),
                   reversible ? "rev_vert_w3_mol_coeffs" : "vert_w3_mol_coeffs");
    psy::invoke(tk::poly1d_vert_flux_coeffs_kernel{}, coeffs, model.height_wth, ndata, global_order, qr);
  }
  return coeffs;
}

// Port of get_height_fv for Wtheta on the mesh of `fs` (the prime or the shifted mesh).
const Field& height_wtheta_fv(Model& model, const FunctionSpace& fs) {
  if (&fs.mesh() == &model.height_wth.fs().mesh()) return model.height_wth;
  Field& h = model.transport.height_wth_shifted;
  if (!h.is_initialised()) h = compute_height(model.shifted->coordinates, mesh_fs(model, 1, FsKind::Wtheta));
  if (&fs.mesh() != &h.fs().mesh()) throw std::runtime_error("height_wtheta_fv: not the prime or shifted mesh");
  return h;
}

// The reconstruction of a field on the four side faces of each cell, in `recon`: ports of the invokes of
// hori_w3_reconstruct_alg and wt_advective_update_alg (polyh_w3/wtheta_koren, poly1d_reconstruction and
// poly2d_reconstruction kernels).
void hori_reconstruct(Model& model, const Reconstruction& recon, const Field& field, const bool koren = false,
                      const bool enforce_min = false, const r_def min_value = 0.0) {
  const bool on_wtheta = field.fs().kind() == FsKind::Wtheta;
  const NamelistTransport& t = model.settings.transport;
  const int order = t.fv_horizontal_order;
  const int extent = order / 2;
  if (koren || t.oned_reconstruction) {
    // On the field remapped onto the extended mesh when the panel edges are
    // treated that way (monotone for the Koren limiter).
    const std::string& edges = t.panel_edge_treatment;
    if (edges != "none" && edges != "extended_mesh")
      throw std::runtime_error("gungho_model port: panel_edge_treatment '" + edges + "' with method-of-lines transport is not ported");
    const Field source =
        edges == "extended_mesh" ? remap_on_extended_mesh(model, field, extent, koren, enforce_min, min_value) : field;
    if (koren) {
      // polyh_wtheta_koren_code / polyh_w3_koren_code: the upwind-biased edge
      // value with the Koren limiter, from the cross of five columns.
      const std::string key = on_wtheta ? "polyh_wtheta_koren" : "polyh_w3_koren";
      const int call = trdump_call(key);
      trdump(key, call, "in", "field_ptr_data", source);
      if (on_wtheta)
        psy::invoke(tk::polyh_wtheta_koren_kernel{}, recon, psy::stencil(source, extent));
      else
        psy::invoke(tk::polyh_w3_koren_kernel{}, recon, psy::stencil(source, extent));
      trdump(key, call, "out", on_wtheta ? "h_reconstruction_data" : "field_new_data", recon);
      return;
    }
    // poly1d_reconstruction_code
    const Field& coeffs = get_hori_mol_coeffs(model, on_wtheta);
    psy::invoke(tk::poly1d_reconstruction_kernel{}, recon, psy::stencil(source, extent), coeffs, order);
    return;
  }
  const Field& coeffs = get_hori_mol_coeffs(model, on_wtheta);
  // poly2d_reconstruction_code: the 3 x 3 block of columns around the cell.
  const int stencil_size = field.fs().stencil_region(extent).size;
  const std::string key = on_wtheta ? "poly2d_reconstruction.2" : "poly2d_reconstruction.1";
  const int call = trdump_call(key);
  trdump(key, call, "in", on_wtheta ? "field_big_halo_data" : "field_old_big_halo_data", field);
  trdump(key, call, "in", on_wtheta ? "adv_coeffs_data" : "flux_coeffs_data", coeffs);
  psy::invoke(tk::poly2d_reconstruction_kernel{}, recon, psy::stencil(field, extent), coeffs, stencil_size);
}

// Port of vert_w3_reconstruct_alg (poly1d_vert_w3_reconstruction_kernel): the field's value on the bottom and top
// faces of each cell. `reversible` picks the two-cell weights centred on each face; otherwise the three-cell sets
// are used. The values go behind the four horizontal ones of the six-value reconstruction.
void vert_w3_reconstruct(Model& model, const Reconstruction& recon, const Field& field, const bool logspace,
                         const bool reversible, const bool koren = false) {
  if (koren) {
    // polyv_w3_koren_code, with the heights of the field's mesh's Wtheta points.
    const int call = trdump_call("polyv_w3_koren");
    trdump("polyv_w3_koren", call, "in", "field_old_data", field);
    trdump("polyv_w3_koren", call, "in", "height_tr_data", height_wtheta_fv(model, field.fs()));
    psy::invoke(tk::polyv_w3_koren_kernel{4}, recon, field, height_wtheta_fv(model, field.fs()), reversible, logspace);
    trdump("polyv_w3_koren", call, "out", "field_new6_data", recon);
    return;
  }
  const int fv_vertical_order = model.settings.transport.fv_vertical_order;
  const int global_order = reversible ? fv_vertical_order - 1 : fv_vertical_order;
  const int ndata = reversible ? fv_vertical_order : 2 * (fv_vertical_order + 1);
  const Field& coeffs = get_vert_w3_mol_coeffs(model, reversible, global_order, ndata);
  psy::invoke(tk::poly1d_vert_w3_reconstruction_kernel{4}, recon, field, coeffs, ndata, global_order, logspace);
}

// Ports of the invokes of horizontal_mass_flux_kernel_type and vertical_mass_flux_kernel_type in
// advective_and_flux_alg: the flux of the field through each face, taking the value reconstructed in the cell the
// wind blows out of. (The wind is exchanged and the reconstruction read to depth one by the horizontal kernel.)
void mass_flux_from_reconstruction(const Field& mass_flux, const Field& wind, const Reconstruction& recon,
                                   const bool do_h = true, const bool do_v = true) {
  builtins::setval_c(mass_flux, 0.0);
  const int call = trdump_call("horizontal_mass_flux");
  trdump("horizontal_mass_flux", call, "in", "wind_data", wind);
  trdump("horizontal_mass_flux", call, "in", "reconstruction_field_data", recon);
  if (do_h) psy::invoke(tk::horizontal_mass_flux_kernel{}, mass_flux, wind, recon);
  trdump("horizontal_mass_flux", call, "out", "mass_flux_data", mass_flux);
  if (do_v) psy::invoke(tk::vertical_mass_flux_kernel{}, mass_flux, wind, recon);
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
// The transport metadata of a field (transport_metadata_type) after
// update_metadata: in the earlier outer iterations of the semi-implicit
// scheme the fields other than the dry density are transported more simply.
struct MolMeta {
  std::string name;
  int equation_form = 2, hmono = 1, vmono = 1;
  bool log_space = false, reversible = false, enforce_min = false;
  r_def min_value = 0.0;
};

MolMeta mol_meta(Model& model, const int i, const int outer) {
  const NamelistTransport& t = model.settings.transport;
  MolMeta m{t.field_names[i], t.equation_form[i], t.horizontal_monotone[i], t.vertical_monotone[i],
            static_cast<bool>(t.log_space[i]), static_cast<bool>(t.reversible[i]),
            static_cast<bool>(t.enforce_min_value[i]), t.min_value[i]};
  if (t.si_outer_transport != "none" && outer > 0 && outer < model.settings.outer_iterations &&
      m.name != t.dry_field_name) {
    if (t.si_outer_transport == "advective" || t.si_outer_transport == "horizontal_sl") {
      m.equation_form = 2;  // (the split methods change too; these are 3D method of lines)
    } else if (t.si_outer_transport == "no_mono") {
      m.hmono = 1;
      m.vmono = 1;
    }
  }
  return m;
}

// monotone: 1 none, 2 clipping (advective Wtheta only), 3 Koren (Wtheta, and W3 in consistent form).
void check_mol_options(const MolMeta& m, const bool advective_wtheta = false, const bool koren_ok = false) {
  const auto ok = [&](const int mono) {
    return mono == 1 || (advective_wtheta && mono == 2) || ((advective_wtheta || koren_ok) && mono == 3);
  };
  if (!ok(m.hmono) || !ok(m.vmono))
    throw std::runtime_error("gungho_model port: this monotone method-of-lines transport is not ported");
  if (m.enforce_min && !advective_wtheta && !koren_ok)
    throw std::runtime_error("gungho_model port: enforce_min_value is not ported");
}
// The split method-of-lines steps do not overwrite a limited area's blending zone (the unsplit ones do).
void refuse_lam_mol(const Model& model) {
  if (lam_mol_overwrite(model))
    throw std::runtime_error("gungho_model port: split method-of-lines transport on a limited area is not ported");
}

// mol_*_alg's overwrites of a limited area's blending zone: after each Runge-Kutta stage one cell deep, after each
// substep transport_boundary_depth deep.
void mol_stage_overwrite(Model& model, const Field& np1, const Field& fill) {
  if (lam_mol_overwrite(model)) overwrite_blending_zone(model, np1, fill, 1);
}
void mol_substep_overwrite(Model& model, const Field& np1, const Field& fill) {
  if (lam_mol_overwrite(model)) overwrite_blending_zone(model, np1, fill, model.settings.lam.transport_boundary_depth);
}

void check_mol_options(TransportController& tc, const int field_index, const bool advective_wtheta = false) {
  check_mol_options(mol_meta(tc.model, field_index, 0), advective_wtheta);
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
  builtins::setval_c(multiplicity, 0.0);
  psy::invoke(kernels::multiplicity_kernel{}, multiplicity);
  builtins::setval_c(ones, 1.0);
  builtins::X_divideby_Y(rmultiplicity, ones, multiplicity);
  builtins::setval_c(recon, 0.0);
  psy::invoke(sci_k::sample_field_kernel<>{}, recon, rmultiplicity, density);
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
  // rtheta reads only its own cells, with no exchange first (an exchange of the wind would replace the annexed
  // values it reads); rtheta_bd reads depth-1 stencils, so invoke exchanges theta and the wind to depth 1 after it
  // (wt_advective_update_alg_mod_psy.f90, invoke_9).
  psy::invoke(transport_kernels::rtheta_kernel{}, r_theta, theta, u, q);
  const QuadratureFace qf(k_h + 3, k_v + 3);
  psy::invoke(transport_kernels::rtheta_bd_kernel{}, r_theta, psy::stencil(theta, 1), psy::stencil(u, 1), qf);
}

void mol_conservative(TransportController& tc, const Field& field_np1, const Field& field, const int field_index,
                      Field* flux_out = nullptr) {
  Model& model = tc.model;
  const NamelistTransport& t = model.settings.transport;
  check_mol_options(tc, field_index);
  const int number_substeps = get_number_mol_substeps(tc);
  const r_def dt_mol_substep = tc.dt_substep * 1.0 / static_cast<r_def>(number_substeps);
  const RkWeights rk = get_rk_transport_weights(t.runge_kutta_method);

  const FunctionSpace& w3 = field.fs();
  const Field flux_step(tc.wind_3d.fs_ptr(), "flux_step"), sum_flux(tc.wind_3d.fs_ptr(), "sum_flux");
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
  const Reconstruction recon = fem ? Field() : make_reconstruction(model, w3, 6, "reconstruction");
  const Field recon_fem = fem ? Field(tc.wind_3d.fs_ptr(), "reconstruction") : Field();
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
        if (do_flux) builtins::X_times_Y(flux_step, recon_fem, tc.wind_3d);
        if (do_advective) {
          fem_advective_update(model, adv_inc, rhs_field, recon_fem, tc.wind_3d, dt_mol_substep);
          builtins::X_minus_bY(field_np1, field_n, dt_mol_substep, adv_inc);
        }
        mol_stage_overwrite(model, field_np1, field_n);
        continue;
      }
      hori_reconstruct(model, recon, rhs_field);
      vert_w3_reconstruct(model, recon, rhs_field, t.log_space[field_index], t.reversible[field_index] && final_rk_stage);
      if (do_flux) mass_flux_from_reconstruction(flux_step, tc.wind_3d, recon);
      if (do_advective) {
        w3_advective_update(model, adv_inc, recon, tc.wind_3d);
        builtins::X_minus_bY(field_np1, field_n, dt_mol_substep, adv_inc);
      }
      mol_stage_overwrite(model, field_np1, field_n);
    }
    builtins::inc_X_plus_bY(sum_flux, dt_mol_substep, flux_step);
    mol_substep_overwrite(model, field_np1, field_n);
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
  end_of_transport_step_overwrite(model, field_np1, field, field, true);
  log_field_minmax(LogLevel::Debug, "field_np1: end_of_conservative_step", field_np1);
  if (flux_out) *flux_out = total_flux;  // flux_precomputations%initialise_step (the dry field)

  char line[96];
  std::snprintf(line, sizeof line, "Transport: number of MoL substeps in 3D direction = %4d", number_substeps);
  log_event(line);
}

// ---------------------------------------------------------------------------
// Method-of-lines transport of a Wtheta field in advective form (ports of
// mol_advective_alg and wt_advective_update_alg for one forward-Euler stage)
// ---------------------------------------------------------------------------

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
    builtins::inc_X_powint_n(inv, -1);
  }
  return inv;
}

namespace {

// The invoke of poly_adv_update_kernel_type in hori_wt_update_alg: u.grad(field) in the horizontal, from the field
// reconstructed on the four side faces.
void poly_adv_update(const Field& advective, const Reconstruction& recon, const Field& wind) {
  // The same wind gives the speed and the upwind direction (hori_wt_update_alg's wind and wind_dir).
  psy::invoke(tk::poly_adv_update_kernel{}, advective, psy::stencil(recon, 1), wind, psy::stencil(wind, 1));
  {
    const int c = trdump_call("poly_adv_update");
    trdump("poly_adv_update", c, "in", "h_reconstruction_data", recon);
    trdump("poly_adv_update", c, "in", "wind_data", wind);
    trdump("poly_adv_update", c, "out", "u_grad_f_data", advective);
  }
}

// Port of the invoke of poly1d_vert_adv_kernel_type in vert_wt_update_alg: adds w d(field)/dz at the interior
// levels. `reversible` uses the centred set of levels; otherwise one more level is used, taken from the side the
// wind blows from. The wind is the vertical part of the W2 wind, split off as wt_advective_update_alg does.
void poly1d_vert_adv(Model& model, const Field& advective, const Field& wind, const Field& field, const bool logspace,
                     const bool reversible, const bool koren = false) {
  if (koren) {
    // polyv_wtheta_koren_code, with the vertical part of the wind.
    const Field wind_h(model.spaces.get_fs(wind.fs().mesh_ptr(), 0, 0, FsKind::W2H), "wind_h"),
        wind_v(model.spaces.get_fs(wind.fs().mesh_ptr(), 0, 0, FsKind::W2V), "wind_v");
    split_w2_field(model, wind_h, wind_v, wind);
    const int call = trdump_call("polyv_wtheta_koren");
    trdump("polyv_wtheta_koren", call, "in", "u_grad_f_data", advective);
    trdump("polyv_wtheta_koren", call, "in", "wind_data", wind_v);
    trdump("polyv_wtheta_koren", call, "in", "field_data", field);
    psy::invoke(tk::polyv_wtheta_koren_kernel{}, advective, wind_v, field, model.height_wth, reversible, logspace);
    trdump("polyv_wtheta_koren", call, "out", "u_grad_f_data", advective);
    return;
  }
  const int global_order = model.settings.transport.fv_vertical_order + (reversible ? 0 : 1);
  Field& coeffs = reversible ? model.transport.rev_vert_wt_mol_coeffs : model.transport.vert_wt_mol_coeffs;
  const int ndata = 2 * (global_order + 1);
  if (!coeffs.is_initialised()) {
    const FunctionSpace& wth = field.fs();
    if (std::min(global_order, wth.nlayers() - 1) + 1 > kernels::max_ndf_local)
      throw std::runtime_error("poly1d_vert_adv_coeffs: order too high");
    coeffs = Field(model.spaces.get_fs(wth.mesh_ptr(), wth.element_order_h(), wth.element_order_v(), FsKind::Wtheta,
                                       ndata, true),
                   reversible ? "rev_vert_wt_mol_coeffs" : "vert_wt_mol_coeffs");
    psy::invoke(tk::poly1d_vert_adv_coeffs_kernel{}, coeffs, model.height_wth, ndata, global_order);
  }
  const Field wind_h(model.spaces.get_fs(wind.fs().mesh_ptr(), 0, 0, FsKind::W2H), "wind_h"),
      wind_v(model.spaces.get_fs(wind.fs().mesh_ptr(), 0, 0, FsKind::W2V), "wind_v");
  split_w2_field(model, wind_h, wind_v, wind);
  psy::invoke(tk::poly1d_vert_adv_kernel{}, advective, wind_v, field, coeffs, ndata, global_order, logspace);
}

}  // namespace

// Port of hori_wt_update_alg (u_grad_f = u.grad(field) in the horizontal)
// for consistent_wind_alg with method-of-lines theta transport.
void hori_wt_update(Model& model, const Field& u_grad_f, const Field& wind_h, const Field& field) {
  const FunctionSpace& wt = field.fs();
  const Reconstruction recon = make_reconstruction(model, wt, 4, "h_reconstruction");
  hori_reconstruct(model, recon, field);
  poly_adv_update(u_grad_f, recon, wind_h);
}

namespace {

// Port of monotonic_update_code ('clipping'): limits the advective
// increment so that the update stays within the range of the field's
// values in the cross stencil (horizontal) and the levels next to it
// (vertical).
void monotonic_update(const Field& adv, const Field& field, const int stencil_extent, const r_def dt,
                      const bool do_horizontal, const bool do_vertical) {
  psy::invoke(tk::monotonic_update_kernel{}, adv, psy::stencil(field, stencil_extent), dt, do_horizontal, do_vertical);
}

// field_np1 = a Wtheta field advected by the controller's wind.
void mol_advective_wtheta(TransportController& tc, const Field& field_np1, const Field& field, const MolMeta& m) {
  Model& model = tc.model;
  const NamelistTransport& t = model.settings.transport;
  check_mol_options(m, true);
  const int number_substeps = get_number_mol_substeps(tc);
  const r_def dt_mol_substep = tc.dt_substep * 1.0 / static_cast<r_def>(number_substeps);
  const RkWeights rk = get_rk_transport_weights(t.runge_kutta_method);

  const FunctionSpace& wt = field.fs();
  builtins::setval_X(field_np1, field);
  const Field field_n(field.fs_ptr(), "field_n"), u_grad_f(field.fs_ptr(), "u_grad_f"), rhs(field.fs_ptr(), "rhs");
  const Field rhs_field(field.fs_ptr(), "rhs_field");
  std::vector<Field> rk_field;
  for (int stage = 0; stage < rk.nstage; ++stage) rk_field.emplace_back(field.fs_ptr(), "rk_field");

  // The finite-element operators use no reconstruction (and above lowest order there is no multidata space for one).
  const Reconstruction recon = t.operators == "fem" ? Field() : make_reconstruction(model, wt, 4, "h_reconstruction");
  for (int substep = 1; substep <= number_substeps; ++substep) {
  builtins::setval_X(field_n, field_np1);
  for (int stage = 0; stage < rk.nstage; ++stage) {
    const bool final_rk_stage = stage == rk.nstage - 1;
    builtins::setval_X(rk_field[stage], field_np1);
    rk_stage_state(rhs_field, rk, rk_field, stage);
    builtins::setval_c(u_grad_f, 0.0);
    if (t.operators == "fem") {
      fem_wtheta_advective(model, u_grad_f, rhs_field, tc.wind_3d);
    } else {
    hori_reconstruct(model, recon, rhs_field, m.hmono == 3, m.enforce_min, m.min_value);
    poly_adv_update(u_grad_f, recon, tc.wind_3d);
    poly1d_vert_adv(model, u_grad_f, tc.wind_3d, rhs_field, m.log_space, m.reversible && final_rk_stage,
                    m.vmono == 3);
    }
    builtins::X_times_Y(rhs, u_grad_f, get_mm_wtheta_lumped_inv(model));
    // advective_and_flux_alg: 'clipping' limits the last stage's increment.
    const bool clip_h = m.hmono == 2, clip_v = m.vmono == 2;
    if (final_rk_stage && (clip_h || clip_v))
      monotonic_update(rhs, field_n, t.fv_horizontal_order / 2, dt_mol_substep, clip_h, clip_v);
    builtins::X_minus_bY(field_np1, field_n, dt_mol_substep, rhs);
    mol_stage_overwrite(model, field_np1, field_n);
  }
  mol_substep_overwrite(model, field_np1, field);
  }
  // end_of_advective_step_alg
  if (m.enforce_min) builtins::inc_max_aX(m.min_value, field_np1);
  end_of_transport_step_overwrite(model, field_np1, field, field_n, true);
  log_field_minmax(LogLevel::Debug, "field_np1: end_of_advective_step", field_np1);
}

// Port of mol_consistent_alg for a Wtheta field (unsplit): Runge-Kutta
// stages of the advective update, accumulating the field the flux is made
// from; that field, on the shifted mesh's W3, reconstructed and carried by
// the dry density's flux, then end_of_consistent_step_alg.
void mol_consistent_wtheta(TransportController& tc, FfslTransport& ftc, const Field& mr_np1, const Field& mr_in,
                           const MolMeta& m) {
  Model& model = tc.model;
  const NamelistTransport& t = model.settings.transport;
  check_mol_options(m, false, true);
  if (t.operators != "fv") throw std::runtime_error("gungho_model port: consistent method of lines is ported for 'fv'");
  if (m.hmono != 3 || m.vmono != 3)
    throw std::runtime_error("gungho_model port: consistent method of lines is ported with the Koren limiter only");
  if (mr_in.fs().kind() != FsKind::Wtheta)
    throw std::runtime_error("gungho_model port: consistent method of lines is ported for Wtheta fields only");
  const int number_substeps = get_number_mol_substeps(tc);
  const r_def dt_mol_substep = tc.dt_substep * 1.0 / static_cast<r_def>(number_substeps);
  const RkWeights rk = get_rk_transport_weights(t.runge_kutta_method);
  const int nstage = rk.nstage;
  FluxPrecomputations& fp = ftc.get_flux_precomputations();
  const Field& dry_flux = fp.ref_flux(1, 1);
  const auto wt = mr_in.fs_ptr();
  const auto sh_w3 = mesh_fs(model, 1, FsKind::W3);
  const Field flux_X(dry_flux.fs_ptr(), "flux_X"), mr_n(wt, "mr_n"), mr_for_flux(wt, "mr_for_flux"),
      mr_sh_w3_for_flux(sh_w3, "mr_sh_w3_for_flux"), rhs_adv(wt, "rhs_adv"), rhs_field(wt, "rhs_field"),
      u_grad_f(wt, "u_grad_f");
  std::vector<Field> rk_field;
  for (int stage = 0; stage < nstage; ++stage) rk_field.emplace_back(wt, "rk_field");
  builtins::setval_X(mr_n, mr_in);
  builtins::setval_X(mr_np1, mr_in);
  builtins::setval_c(mr_for_flux, 0.0);
  const Reconstruction recon = make_reconstruction(model, *wt, 4, "h_reconstruction");
  for (int substep = 1; substep <= number_substeps; ++substep) {
    const bool final_substep = substep == number_substeps;
    // The final stage of the final substep is the flux below.
    const int nstage_this_substep = final_substep ? nstage - 1 : nstage;
    builtins::setval_X(mr_n, mr_np1);
    builtins::inc_X_plus_bY(mr_for_flux, rk.ak[nstage - 1][0], mr_n);
    for (int stage = 0; stage < nstage_this_substep; ++stage) {
      const bool final_rk_stage = stage == nstage - 1;
      builtins::setval_X(rk_field[stage], mr_np1);
      rk_stage_state(rhs_field, rk, rk_field, stage);
      // advective_and_flux_alg: wt_advective_update_alg
      builtins::setval_c(u_grad_f, 0.0);
      hori_reconstruct(model, recon, rhs_field, true, m.enforce_min, m.min_value);
      poly_adv_update(u_grad_f, recon, tc.wind_3d);
      poly1d_vert_adv(model, u_grad_f, tc.wind_3d, rhs_field, m.log_space, m.reversible && final_rk_stage,
                      true);
      builtins::X_times_Y(rhs_adv, u_grad_f, get_mm_wtheta_lumped_inv(model));
      builtins::X_minus_bY(mr_np1, mr_n, dt_mol_substep, rhs_adv);
      if (!final_rk_stage) builtins::inc_X_plus_bY(mr_for_flux, rk.ak[nstage - 1][stage + 1], mr_np1);
      mol_stage_overwrite(model, mr_np1, mr_n);
    }
    mol_substep_overwrite(model, mr_np1, mr_n);
  }
  // The flux: with a minimum value the Wtheta dofs are used as the shifted W3 ones directly.
  if (m.enforce_min)
    builtins::setval_X(mr_sh_w3_for_flux, mr_for_flux.viewed_on(sh_w3));
  else
    wt_to_sh_w3(mr_sh_w3_for_flux, mr_for_flux);
  builtins::setval_c(flux_X, 0.0);
  // advective_and_flux_alg on the shifted mesh: reconstruct_w3_field_alg (3D) and the mass flux.
  const Reconstruction recon_sh = make_reconstruction(model, *sh_w3, 6, "reconstruction");
  hori_reconstruct(model, recon_sh, mr_sh_w3_for_flux, true, m.enforce_min, m.min_value);
  vert_w3_reconstruct(model, recon_sh, mr_sh_w3_for_flux, m.log_space, m.reversible, true);
  mass_flux_from_reconstruction(flux_X, dry_flux, recon_sh);
  builtins::inc_a_times_X(1.0 / static_cast<r_def>(number_substeps), flux_X);
  mol_end_of_consistent_step(ftc, m.name, m.log_space, m.enforce_min, m.min_value, mr_np1, mr_in, flux_X);
}

// transport_field for an unsplit method-of-lines field: by equation form.
void mol_transport_field(TransportController& tc, FfslTransport& ftc, const Field& field_np1, const Field& field,
                         const int i) {
  Model& model = tc.model;
  const NamelistTransport& t = model.settings.transport;
  if (t.scheme[i] != 1 || t.splitting[i] != 1)
    throw std::runtime_error("gungho_model port: " + t.field_names[i] + " transport must be 3D method of lines");
  const MolMeta m = mol_meta(model, i, ftc.outer);
  const bool wtheta = field.fs().kind() == FsKind::Wtheta;
  switch (m.equation_form) {
    case 1: {
      if (wtheta) throw std::runtime_error("Wtheta flux is undefined");
      Field flux;
      mol_conservative(tc, field_np1, field, i, &flux);
      if (m.name == t.dry_field_name && ftc.ref_field.is_initialised())
        ftc.get_flux_precomputations().initialise_step(1, flux);
      return;
    }
    case 2:
      if (!wtheta) throw std::runtime_error("gungho_model port: advective W3 method of lines is ported for the wind only");
      mol_advective_wtheta(tc, field_np1, field, m);
      return;
    case 3:
      mol_consistent_wtheta(tc, ftc, field_np1, field, m);
      return;
  }
  throw std::runtime_error("gungho_model port: unknown equation form");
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
  // No halo exchange of the wind: the kernel reads only owned cells' faces,
  // and the generated Fortran exchanges nothing here (an exchange would
  // replace this process's annexed values; see Finding 12).
  psy::invoke(tk::dg_convert_hdiv_native_kernel{c.transform, planar}, physical, hdiv, c.chi, c.panel_id);
}
namespace {

// The invokes of w3h_advective_update_kernel_type and w3v_advective_update_kernel_type in advective_and_flux_alg:
// m3_inv u.grad(field) from the field reconstructed on each cell's six faces.
void w3_advective_update(Model& model, const Field& adv_inc, const Reconstruction& recon, const Field& wind,
                         const bool do_h, const bool do_v) {
  const Operator& m3_inv = model.constants->inverse_mass_matrix_w3();
  builtins::setval_c(adv_inc, 0.0);
  if (do_h) {
    const int call = trdump_call("w3h_advective_update");
    trdump("w3h_advective_update", call, "in", "wind_data", wind);
    psy::invoke(tk::w3h_advective_update_kernel{}, adv_inc, psy::stencil(recon, 1), psy::stencil(wind, 1), m3_inv);
    trdump("w3h_advective_update", call, "out", "adv_inc_data", adv_inc);
  }
  if (do_v) {
    const int call = trdump_call("w3v_advective_update");
    psy::invoke(tk::w3v_advective_update_kernel{}, adv_inc, recon, wind, m3_inv);
    trdump("w3v_advective_update", call, "out", "adv_inc_data", adv_inc);
  }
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
  const Reconstruction recon = make_reconstruction(model, w3, 6, "reconstruction");
  for (int stage = 0; stage < rk.nstage; ++stage) {
    const bool final_rk_stage = stage == rk.nstage - 1;
    builtins::setval_X(rk_field[stage], field_np1);
    rk_stage_state(rhs_field, rk, rk_field, stage);
    hori_reconstruct(model, recon, rhs_field);
    vert_w3_reconstruct(model, recon, rhs_field, t.log_space[field_index], t.reversible[field_index] && final_rk_stage);
    w3_advective_update(model, rhs, recon, tc.wind_3d);
    builtins::X_minus_bY(field_np1, field_n, tc.dt_substep, rhs);
    mol_stage_overwrite(model, field_np1, field_n);
  }
  mol_substep_overwrite(model, field_np1, field);
  end_of_transport_step_overwrite(model, field_np1, field, field_n, true);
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
    ops::check_coordinates(c);
    psy::invoke(transport_kernels::project_ws_to_w2_operator_kernel{c.transform}, op, c.chi, c.panel_id, direction,
                model.constants->quadrature());
  }
  return op;
}

// rhs_u = the change in the wind from advection by itself, as a W2 residual.
template <class Transport>
void wind_transport_with(Model& model, const Field& rhs_u, const Field& wind_n, const Transport& transport_component);

void wind_transport(TransportController& tc, const Field& rhs_u, const Field& wind_n, const int field_index) {
  if (tc.model.settings.transport.native_w2_wind_transport)
    throw std::runtime_error("gungho_model port: native W2 wind transport is ported for the FFSL steps only");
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

// wind_transport_alg with native_w2_wind_transport: the wind split into a horizontal W2H part and a vertical
// Wtheta part, each transported by `transport_field(np1, n)`, and the increments put back together as a W2 field
// with the face areas and level slopes, then into a residual with the W2 mass matrix.
template <class Transport>
void native_w2_wind_transport(Model& model, const Field& rhs_u, const Field& wind_n, const Transport& transport_field) {
  if (model.settings.si_momentum_equation) {
    builtins::setval_c(rhs_u, 0.0);
    return;
  }
  const bool spherical = wind_n.fs().mesh().is_spherical();
  if (spherical && !model.coordinates.transform.lonlat)
    throw std::runtime_error("gungho_model port: native W2 wind transport on the sphere is ported for limited areas only");
  const FfslMeshConstants& c = get_ffsl_mesh_constants(model);
  const auto face_ew = psy::read_only(c.face_selector_ew, *c.w3_2d);
  const auto face_ns = psy::read_only(c.face_selector_ns, *c.w3_2d);
  // (the physics' face areas if it has them: get_da_at_w2)
  const Field da = model.physics && model.physics->da_at_w2.is_initialised() ? model.physics->da_at_w2
                                                                               : compute_da_at_w2(model);
  const auto w2h = model.fs(FsKind::W2H), wt = model.fs(FsKind::Wtheta), w2 = model.fs(FsKind::W2);
  const Field uv_n(w2h, "uv_w2h_n"), uv_np1(w2h, "uv_w2h_np1"), uv_inc(w2h, "uv_w2h_inc");
  const Field w_n(wt, "w_wt_n"), w_np1(wt, "w_wt_np1"), w_inc(wt, "w_wt_inc");
  builtins::setval_c(uv_n, 0.0);
  psy::invoke(wind_ws::split_w2_to_ws_kernel{}, uv_n, w_n, wind_n, model.coordinates.chi[2], da, face_ew, face_ns);
  transport_field(uv_np1, uv_n);
  transport_field(w_np1, w_n);
  // On the sphere the longitude and latitude are transported too, for their values at the departure points
  // (chi1_d, chi2_d), then sampled at the W2 nodes.
  Field chi1_d_w2(w2, "chi1_d_w2"), chi2_d_w2(w2, "chi2_d_w2");
  if (spherical) {
    const auto w3 = model.fs(FsKind::W3);
    const Field chi1_n(w3, "chi1_n"), chi2_n(w3, "chi2_n"), chi1_d(w3, "chi1_d"), chi2_d(w3, "chi2_d"),
        ones(w3, "ones");
    builtins::setval_c(ones, 1.0);
    builtins::setval_c(chi1_n, 0.0);
    builtins::setval_c(chi2_n, 0.0);
    psy::invoke(sci_k::sample_field_kernel<>{}, chi1_n, ones, model.coordinates.chi[0]);
    psy::invoke(sci_k::sample_field_kernel<>{}, chi2_n, ones, model.coordinates.chi[1]);
    transport_field(chi1_d, chi1_n);
    transport_field(chi2_d, chi2_n);
    log_field_minmax(LogLevel::Debug, "chi1_d", chi1_d);
    log_field_minmax(LogLevel::Debug, "chi2_d", chi2_d);
    const Field multiplicity_w2(w2, "multiplicity"), ones_w2(w2, "ones"), rmultiplicity_w2(w2, "rmultiplicity");
    builtins::setval_c(multiplicity_w2, 0.0);
    builtins::setval_c(ones_w2, 1.0);
    psy::invoke(kernels::multiplicity_kernel{}, multiplicity_w2);
    builtins::X_divideby_Y(rmultiplicity_w2, ones_w2, multiplicity_w2);
    builtins::setval_c(chi1_d_w2, 0.0);
    builtins::setval_c(chi2_d_w2, 0.0);
    psy::invoke(sci_k::sample_field_kernel<>{}, chi1_d_w2, rmultiplicity_w2, chi1_d);
    psy::invoke(sci_k::sample_field_kernel<>{}, chi2_d_w2, rmultiplicity_w2, chi2_d);
  }
  const Field u_inc(w2, "u_w2_inc"), u_inc_metrics(w2, "u_w2_inc_with_metrics");
  builtins::X_minus_Y(uv_inc, uv_np1, uv_n);
  builtins::X_minus_Y(w_inc, w_np1, w_n);
  builtins::setval_c(u_inc, 0.0);
  builtins::setval_c(u_inc_metrics, 0.0);
  psy::invoke(wind_ws::combine_ws_to_w2_kernel{}, u_inc, uv_inc, w_inc, face_ew, face_ns);
  if (spherical)
    psy::invoke(wind_ws::apply_wind_metrics_lonlat_kernel{}, u_inc_metrics, psy::stencil(u_inc, 1), da,
                model.coordinates.chi, chi1_d_w2, chi2_d_w2);
  else
    psy::invoke(wind_ws::apply_wind_metrics_planar_kernel{}, u_inc_metrics, u_inc, da, model.coordinates.chi);
  builtins::setval_c(rhs_u, 0.0);
  ops::matrix_vector(rhs_u, u_inc_metrics, model.constants->mass_matrix(FsKind::W2));
  ops::enforce_bc(rhs_u);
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
    // A planar mesh, or a limited area on the sphere, has no panel edges, so 'none' is the only treatment there.
    const bool planar = !model.u.fs().mesh().is_spherical() || model.coordinates.transform.lonlat;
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
    // The dry mass flux of the step (TR-BDF2: the TR flux, then the TR and
    // BDF2 fluxes together).
    Field tr_and_bdf2_flux;
    if (os && os->total_dry_flux) {
      const int last = model.settings.outer_iterations;
      const Field& total = *os->total_dry_flux;
      const Field& flux_this_outer = ftc.get_flux_precomputations().total_ref_flux();
      if (!flux_this_outer.is_initialised()) throw std::runtime_error("gungho_model port: no total reference flux");
      if (cheap || (stepper == Stepper::bdf2 && outer == last)) {
        builtins::inc_X_plus_Y(total, flux_this_outer);
      } else if (stepper == Stepper::bdf2 && outer < last) {
        tr_and_bdf2_flux = Field(total.fs_ptr(), "tr_and_bdf2_flux");
        builtins::X_plus_Y(tr_and_bdf2_flux, total, flux_this_outer);
      } else if (stepper == Stepper::tr && outer == last) {
        builtins::setval_X(total, flux_this_outer);
      }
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
      const auto transport_field = [&](const Field& np1, const Field& n) {
        ffsl_split_transport_field(ftc, np1, n, i);
      };
      if (t.native_w2_wind_transport)
        native_w2_wind_transport(model, advection_inc[igh_u], advected_fields[igh_u], transport_field);
      else
        wind_transport_with(model, advection_inc[igh_u], advected_fields[igh_u], transport_field);
    }
    if (moist) {
      if (model.settings.use_physics && model.settings.physics.write_conservation_diag && os && os->rho_d_n &&
          outer == model.settings.outer_iterations)
        moisture_conservation(model, *os->rho_d_n, *mr_in, "Before transport");
      // moist_mr_transport_alg: the first nummr_to_transport mixing
      // ratios are transported, the rest copied.
      log_event("Transporting moisture mixing ratio fields...", LogLevel::Debug);
      const int i = t.index_of("moisture");
      if (t.equation_form[i] != 3 && t.equation_form[i] != 2)
        throw std::runtime_error("gungho_model port: conservative moisture transport is not ported");
      const int nummr_to_transport = t.nummr_to_transport;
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
      // (a dry atmosphere has no vapour: the factor is exactly 1, so virtual_dry is plain dry transport; the
      // mixing ratios are not passed then)
      if (moist && t.theta_variable == "virtual_dry") {
        // theta_transport_alg, theta_variable_virtual_dry: transport theta * (1 + mr_v / epsilon)
        const r_def recip_epsilon = gas_constant_h2o / model.settings.rd;
        const Field mfi(advected_fields[igh_t].fs_ptr(), "moist_factor_in"), mfo(advected_fields[igh_t].fs_ptr(), "moist_factor_out");
        const Field theta_vd_in(advected_fields[igh_t].fs_ptr(), "theta_vd_in"), theta_vd_out(advected_fields[igh_t].fs_ptr(), "theta_vd_out");
        builtins::a_times_X(mfi, recip_epsilon, (*mr_in)[imr_v]);
        builtins::a_times_X(mfo, recip_epsilon, (*mr_out)[imr_v]);
        // inc_a_plus_X(one, x): x = 1 + x
        builtins::inc_a_plus_X(1.0, mfi);
        builtins::inc_a_plus_X(1.0, mfo);
        builtins::X_times_Y(theta_vd_in, advected_fields[igh_t], mfi);
        ffsl_split_transport_field(ftc, theta_vd_out, theta_vd_in, i);
        builtins::X_divideby_Y(theta_np1, theta_vd_out, mfo);
      } else {
        ffsl_split_transport_field(ftc, theta_np1, advected_fields[igh_t], i);
      }
      // The shifted mesh is in use here (theta in consistent form).
      if (moist && model.settings.theta_moist_source) theta_moist_source(ftc, theta_np1, *mr_out);
      if (t.adjust_theta) psy::invoke(tk::sort_column_above_kernel{}, theta_np1, model.height_wth, t.adjust_theta_above);
      builtins::X_minus_Y(advection_inc[igh_t], theta_np1, advected_fields[igh_t]);
    }
    // The physics tracers (tracer_transport.cpp). In the BDF2 stage they are
    // transported over the whole step: a controller with the time-averaged
    // wind from the density at the start of the step, and (at the last
    // outer iteration) the dry flux built up over the step.
    FfslTransport* tracer_tc = &ftc;
    std::unique_ptr<FfslTransport> ftc_whole;
    if (moist && stepper == Stepper::bdf2 && os && os->tracer_hook) {
      if (!os->rho_d_n_start || !os->total_dry_flux)
        throw std::runtime_error("gungho_model port: BDF2 tracer transport needs rho_d_n_start and total_dry_flux");
      if (t.consistent_metric) throw std::runtime_error("gungho_model port: consistent_metric with TR-BDF2 is not ported");
      TransportController tc2 = initialise_transport_controller(model, wind_n_in, wind_np1, Stepper::siqn);
      if (t.substep_transport == "adaptive" && tc2.max_lipschitz_3d > 0.95)
        throw std::runtime_error("gungho_model port: transport substepping is not ported");
      ftc_whole = std::make_unique<FfslTransport>(model);
      ftc_whole->transporting_wind = tc2.transporting_wind;
      ftc_whole->dt_substep = tc2.dt_substep;
      ftc_whole->outer = outer;
      ftc_whole->ref_field = Field(advected_fields[igh_d].fs_ptr(), "ref_field_rtran");
      builtins::setval_X(ftc_whole->ref_field, *os->rho_d_n_start);
      if (t.adjust_vhv_wind) ftc_whole->initialise_watkins();
      finish_transport_controller(model, tc2);
      if (outer == model.settings.outer_iterations) {
        ftc_whole->initialise_flux_precomputations(*os->total_dry_flux);
      } else if (!(t.si_outer_transport == "advective" || t.si_outer_transport == "horizontal_sl")) {
        ftc_whole->initialise_flux_precomputations(tr_and_bdf2_flux);
      }
      tracer_tc = ftc_whole.get();
    }
    if (os && os->tracer_hook) os->tracer_hook(*tracer_tc);
    if (cheap_update_step) {
      // The increments are relative to the advanced state: add the previous ones.
      builtins::inc_X_plus_Y(advection_inc[igh_d], (*os->prev_inc)[igh_d]);
      builtins::inc_X_plus_Y(advection_inc[igh_t], (*os->prev_inc)[igh_t]);
      builtins::inc_X_plus_Y(advection_inc[igh_u], (*os->prev_inc)[igh_u]);
    }
    return;
  }
  const bool edges_ok_mol = t.panel_edge_treatment == "none" ||
                            (t.panel_edge_treatment == "extended_mesh" &&
                             (t.oned_reconstruction || t.horizontal_monotone[t.index_of("potential_temperature")] == 3));
  if ((t.operators != "fv" && t.operators != "fem") || !edges_ok_mol || t.substep_transport != "off" ||
      t.calculate_detj != "upwind")
    throw std::runtime_error("gungho_model port: this combination of transport options is not ported");
  if (cheap_update_step) throw std::runtime_error("gungho_model port: cheap_update with method of lines is not ported");
  // The flux precomputations (for consistent transport) of an unsplit step.
  FfslTransport ftc(model);
  ftc.transporting_wind = tc.transporting_wind;
  ftc.dt_substep = tc.dt_substep;
  ftc.reference_splitting = splitting_none;
  ftc.outer = os ? os->outer : 0;
  ftc.ref_field = Field(advected_fields[igh_d].fs_ptr(), "ref_field_rtran");
  builtins::setval_X(ftc.ref_field, rho_d_latest.is_initialised() ? rho_d_latest : advected_fields[igh_d]);
  ftc.mol_transport = [&](const Field& np1, const Field& n, const int i) { mol_transport_field(tc, ftc, np1, n, i); };
  bool any_consistent = false;
  for (const int e : t.equation_form) any_consistent = any_consistent || e == 3;

  log_event("Transporting density...", LogLevel::Debug);
  {
    const int i = t.index_of("density");
    if (t.scheme[i] != 1 || t.splitting[i] != 1 || t.equation_form[i] != 1)
      throw std::runtime_error("gungho_model port: density transport must be 3D method of lines, conservative");
    const Field rho_np1(advected_fields[igh_d].fs_ptr(), "rho_np1");
    Field flux;
    mol_conservative(tc, rho_np1, advected_fields[igh_d], i, &flux);
    if (any_consistent) ftc.get_flux_precomputations().initialise_step(1, flux);
    builtins::X_minus_Y(advection_inc[igh_d], rho_np1, advected_fields[igh_d]);
  }
  if (any_consistent && !ftc.get_flux_precomputations().check_all_reference_field())
    throw std::runtime_error("gungho_model port: recovering from unsafe reference fields is not ported");

  log_event("Transporting wind...", LogLevel::Debug);
  {
    const int i = t.index_of("wind");
    if (t.scheme[i] != 1 || t.splitting[i] != 1 || t.equation_form[i] != 2)
      throw std::runtime_error("gungho_model port: wind transport must be 3D method of lines, advective");
    wind_transport(tc, advection_inc[igh_u], advected_fields[igh_u], i);
  }

  if (moist) {
    if (model.settings.use_physics && model.settings.physics.write_conservation_diag && os && os->rho_d_n &&
        outer == model.settings.outer_iterations)
      moisture_conservation(model, *os->rho_d_n, *mr_in, "Before transport");
    // moist_mr_transport_alg: the first nummr_to_transport mixing ratios are transported, the rest copied.
    log_event("Transporting moisture mixing ratio fields...", LogLevel::Debug);
    const int i = t.index_of("moisture");
    for (int imr = 0; imr < t.nummr_to_transport; ++imr) {
      const Field mr_np1((*mr_in)[imr].fs_ptr(), "mr_np1");
      mol_transport_field(tc, ftc, mr_np1, (*mr_in)[imr], i);
      builtins::setval_X((*mr_out)[imr], mr_np1);
    }
    for (int imr = t.nummr_to_transport; imr < nummr; ++imr) builtins::setval_X((*mr_out)[imr], (*mr_in)[imr]);
  }

  log_event("Transporting potential temperature...", LogLevel::Debug);
  {
    const int i = t.index_of("potential_temperature");
    const Field theta_np1(advected_fields[igh_t].fs_ptr(), "theta_np1");
    if (moist && t.theta_variable == "virtual_dry") {
      // theta_transport_alg, theta_variable_virtual_dry: transport theta * (1 + mr_v / epsilon)
      const r_def recip_epsilon = gas_constant_h2o / model.settings.rd;
      const auto wt = advected_fields[igh_t].fs_ptr();
      const Field mfi(wt, "moist_factor_in"), mfo(wt, "moist_factor_out"), theta_vd_in(wt, "theta_vd_in"),
          theta_vd_out(wt, "theta_vd_out");
      builtins::a_times_X(mfi, recip_epsilon, (*mr_in)[imr_v]);
      builtins::a_times_X(mfo, recip_epsilon, (*mr_out)[imr_v]);
      builtins::inc_a_plus_X(1.0, mfi);
      builtins::inc_a_plus_X(1.0, mfo);
      builtins::X_times_Y(theta_vd_in, advected_fields[igh_t], mfi);
      mol_transport_field(tc, ftc, theta_vd_out, theta_vd_in, i);
      builtins::X_divideby_Y(theta_np1, theta_vd_out, mfo);
    } else {
      if (moist && t.theta_variable != "dry")
        throw std::runtime_error("gungho_model port: theta_variable '" + t.theta_variable + "' is not ported");
      mol_transport_field(tc, ftc, theta_np1, advected_fields[igh_t], i);
    }
    if (moist && model.settings.theta_moist_source) theta_moist_source(ftc, theta_np1, *mr_out);
    if (t.adjust_theta) psy::invoke(tk::sort_column_above_kernel{}, theta_np1, model.height_wth, t.adjust_theta_above);
    builtins::X_minus_Y(advection_inc[igh_t], theta_np1, advected_fields[igh_t]);
  }
  if (os && os->tracer_hook) os->tracer_hook(ftc);  // the physics tracers (tracer_transport.cpp)
}

// ---------------------------------------------------------------------------
// Method-of-lines split steps (mol_conservative_alg and mol_advective_alg in a
// horizontal or vertical direction of a split transport scheme)
// ---------------------------------------------------------------------------

void mol_split_step(FfslTransport& ftc, const int i, const int splitting, const int split_step, const Field& field_np1,
                    const Field& field, Field* flux) {
  Model& model = ftc.model;
  refuse_lam_mol(model);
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
  if ((do_h ? t.cfl_mol_2d_stab : t.cfl_mol_1d_stab) == lfric::RMDI)
    throw std::runtime_error(std::string("gungho_model: the namelist does not set ") + (do_h ? "cfl_mol_2d_stab" : "cfl_mol_1d_stab") + " in &transport");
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
  const Reconstruction recon = make_reconstruction(model, fs, wtheta ? 4 : 6, "reconstruction");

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
          poly_adv_update(u_grad_f, recon, wind);
        } else {
          poly1d_vert_adv(model, u_grad_f, wind, rhs_field, t.log_space[i], t.reversible[i] && final_rk_stage);
        }
        builtins::X_times_Y(rhs, u_grad_f, get_mm_wtheta_lumped_inv(model));
      } else {
        if (do_h) hori_reconstruct(model, recon, rhs_field);
        if (do_v) vert_w3_reconstruct(model, recon, rhs_field, t.log_space[i], t.reversible[i] && final_rk_stage);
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
