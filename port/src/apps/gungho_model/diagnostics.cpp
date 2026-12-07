// Diagnostic output of gungho_model: ports of gungho_diagnostics_driver_mod,
// diagnostics_io_mod's write_scalar_diagnostic and write_vector_diagnostic
// (XIOS branch), split_wind_alg and diagnostics_calc_mod's divergence
// diagnostic, for the dry dynamical core without physics. The fields go to
// an lfric::io::Output (XIOS).
#include <Kokkos_Core.hpp>

#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

#include "apps/gungho_model/atm_physics.hpp"
#include "apps/gungho_model/gungho_model.hpp"
#include "apps/gungho_model/physics.hpp"
#include "infrastructure/fortran_format.hpp"
#include "infrastructure/log.hpp"
#include "io/output.hpp"
#include "science/builtins.hpp"
#include "science/coordinates.hpp"
#include "science/dynamics.hpp"
#include "science/operators.hpp"

namespace gungho_model {

using namespace lfric;

namespace {

std::vector<r_def> host_values(const Field& f) {
  const auto h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), f.data());
  return std::vector<r_def>(h.data(), h.data() + h.extent(0));
}

void to_device(const Field& f, const std::vector<r_def>& v) {
  auto h = Kokkos::create_mirror_view(f.data());
  for (std::size_t i = 0; i < v.size(); ++i) h(i) = v[i];
  Kokkos::deep_copy(f.data(), h);
  f.set_dirty();
}

std::vector<std::array<r_def, 3>> nodes_of(const FunctionSpace& fs) {
  std::vector<std::array<r_def, 3>> n(fs.ndf());
  for (int df = 0; df < fs.ndf(); ++df) n[df] = fs.nodal_coords(df);
  return n;
}

}  // namespace

// Port of cart2sphere_scalar: a Cartesian vector (u) at position (x) to
// zonal, meridional and radial components.
void cart2sphere_scalar(const r_def vx, const r_def vy, const r_def vz, r_def& su, r_def& sv, r_def& sw) {
  const r_def t = vx * vx + vy * vy;
  const r_def r = std::sqrt(t + vz * vz);
  const r_def s1 = (-vy * su + vx * sv) / t;
  const r_def s2 = (-vx * vz * su - vy * vz * sv + t * sw) / (r * r * std::sqrt(t));
  sw = (vx * su + vy * sv + vz * sw) / r;
  const r_def phi = 0.5 * PI - std::acos(vz / r);
  su = s1 * r * std::cos(phi);
  sv = s2 * r;
}

// Port of split_wind_alg for a W2 wind in native coordinates (lowest order):
// the eastward and northward wind at the horizontal faces and the upward
// wind at the Wtheta points.
void split_wind(Model& model, const Field& u1, const Field& u2, const Field& u3, const Field& wind) {
  const Coordinates& c = model.coordinates;
  // On a plane (native_jacobian) the Jacobian is the reference one and the
  // Cartesian components are already the physical ones.
  const bool planar = !wind.fs().mesh().is_spherical();
  if ((c.transform.xyz && !planar) || c.transform.to_stretch)
    throw std::runtime_error("gungho_model port: wind diagnostics are ported for native coordinates only");
  const FunctionSpace& w2 = wind.fs();
  const FunctionSpace& wx = c.chi[0].fs();
  const Mesh& mesh = w2.mesh();
  const int nlayers = w2.nlayers(), ndf_w2 = w2.ndf(), ndf_chi = wx.ndf();
  const auto w2_nodes = nodes_of(w2);
  const auto basis_w2 = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), w2.basis_at(w2_nodes, false));
  const auto basis_chi = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), wx.basis_at(w2_nodes, false));
  const auto diff_basis_chi = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), wx.basis_at(w2_nodes, true));

  // nodal_xyz_coordinates on W2 (cells to the last edge cell)
  for (const Field& f : c.chi) ops::exchange_if_dirty(f);
  ops::exchange_if_dirty(c.panel_id);
  const std::array<std::vector<r_def>, 3> chi = {host_values(c.chi[0]), host_values(c.chi[1]), host_values(c.chi[2])};
  const std::vector<r_def> pid = host_values(c.panel_id);
  std::array<std::vector<r_def>, 3> pchi;
  for (auto& v : pchi) v.assign(w2.undf(), 0.0);
  // (In parallel over cells. A face shared by two cells was written last by the higher cell, so only that
  // cell writes it here: the result does not depend on the thread count.)
  using HostRange = Kokkos::RangePolicy<Kokkos::DefaultHostExecutionSpace>;
  std::vector<int> last_writer(w2.undf(), -1);
  for (int cell = 0; cell < mesh.last_edge_cell(); ++cell)
    for (int dfx = 0; dfx < ndf_w2; ++dfx) last_writer[w2.dofmap_host(cell, dfx)] = cell;
  Kokkos::parallel_for("split_wind_xyz", HostRange(0, mesh.last_edge_cell()), [&](const int cell) {
    const int ipanel = static_cast<int>(pid[c.panel_id.fs().dofmap_host(cell, 0)]);
    for (int k = 0; k < nlayers; ++k)
      for (int dfx = 0; dfx < ndf_w2; ++dfx) {
        if (last_writer[w2.dofmap_host(cell, dfx)] != cell) continue;
        r_def p[3] = {0.0, 0.0, 0.0};
        for (int dfc = 0; dfc < ndf_chi; ++dfc) {
          const int i = wx.dofmap_host(cell, dfc) + k;
          for (int d = 0; d < 3; ++d) p[d] = p[d] + chi[d][i] * basis_chi(0, dfc, dfx);
        }
        const int j = w2.dofmap_host(cell, dfx) + k;
        if (planar) {
          for (int d = 0; d < 3; ++d) pchi[d][j] = p[d];
        } else {
          coords::alphabetar2xyz(p[0], p[1], p[2] + c.transform.scaled_radius, ipanel, pchi[0][j], pchi[1][j],
                                 pchi[2][j]);
        }
      }
  });

  // convert_hdiv_native (cells to the first halo row, after exchanging the wind)
  ops::exchange_if_dirty(wind);
  const std::vector<r_def> h = host_values(wind);
  std::array<std::vector<r_def>, 3> pw;
  for (auto& v : pw) v.assign(w2.undf(), 0.0);
  std::vector<int> multiplicity(w2.undf(), 0);
  const r_def radius = c.transform.scaled_radius;
  // (Each cell's contributions are computed in parallel, then summed per dof in ascending cell order, the
  // order of the serial loop: bit-identical for any thread count.)
  const int ncell_h1 = mesh.last_halo_cell(1);
  std::vector<r_def> contrib(std::size_t(ncell_h1) * ndf_w2 * nlayers * 3);
  Kokkos::parallel_for("split_wind_hdiv", HostRange(0, ncell_h1), [&](const int cell) {
    const int ipanel = static_cast<int>(pid[c.panel_id.fs().dofmap_host(cell, 0)]);
    for (int dfw = 0; dfw < ndf_w2; ++dfw)
      for (int k = 0; k < nlayers; ++k) {
        // native_jacobian at this W2 node: alpha and beta from the bottom layer.
        r_def ref[3][3] = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
        for (int dir = 0; dir < 3; ++dir)
          for (int df = 0; df < ndf_chi; ++df) {
            const int i = wx.dofmap_host(cell, df);
            ref[0][dir] = ref[0][dir] + chi[0][i] * diff_basis_chi(dir, df, dfw);
            ref[1][dir] = ref[1][dir] + chi[1][i] * diff_basis_chi(dir, df, dfw);
            ref[2][dir] = ref[2][dir] + chi[2][i + k] * diff_basis_chi(dir, df, dfw);
          }
        r_def alpha = 0.0, beta = 0.0, height = 0.0;
        for (int df = 0; df < ndf_chi; ++df) {
          const int i = wx.dofmap_host(cell, df);
          alpha = alpha + chi[0][i] * basis_chi(0, df, dfw);
          beta = beta + chi[1][i] * basis_chi(0, df, dfw);
          height = height + chi[2][i + k] * basis_chi(0, df, dfw);
        }
        const r_def r = height + radius;
        const r_def ta = std::tan(alpha), tb = std::tan(beta);
        const r_def panel_rho = std::sqrt(1.0 + ta * ta + tb * tb);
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
          for (int i = 0; i < 3; ++i) vector_in[i] = vector_in[i] + h[w2.dofmap_host(cell, df) + k] * basis_w2(i, df, dfw);
        r_def* out = &contrib[((std::size_t(cell) * ndf_w2 + dfw) * nlayers + k) * 3];
        for (int i = 0; i < 3; ++i) {
          r_def s = 0.0;
          for (int j = 0; j < 3; ++j) s = s + jac[i][j] * vector_in[j];
          out[i] = s / dj;
        }
      }
  });
  for (int cell = 0; cell < ncell_h1; ++cell)
    for (int dfw = 0; dfw < ndf_w2; ++dfw)
      for (int k = 0; k < nlayers; ++k) {
        const int idx = w2.dofmap_host(cell, dfw) + k;
        const r_def* in = &contrib[((std::size_t(cell) * ndf_w2 + dfw) * nlayers + k) * 3];
        for (int i = 0; i < 3; ++i) pw[i][idx] = pw[i][idx] + in[i];
        multiplicity[idx] += 1;
      }
  // times the W2 rmultiplicity, then to spherical components (annexed dofs)
  for (int df = 0; df < w2.last_dof_annexed(); ++df) {
    const r_def rmult = 1.0 / static_cast<r_def>(multiplicity[df]);
    for (int i = 0; i < 3; ++i) pw[i][df] = pw[i][df] * rmult;
    if (!planar) cart2sphere_scalar(pchi[0][df], pchi[1][df], pchi[2][df], pw[0][df], pw[1][df], pw[2][df]);
  }

  // extract_uv and extract_w (cells to the last edge cell). Every cell
  // writes the same value to a shared face, so the face selectors that
  // choose which cell writes it are not needed here.
  const FunctionSpace &w2h = u1.fs(), &wt = u3.fs();
  std::vector<r_def> v1(w2h.undf(), 0.0), v2(w2h.undf(), 0.0), v3(wt.undf(), 0.0);
  for (int cell = 0; cell < mesh.last_edge_cell(); ++cell) {
    for (int df = 0; df < 4; ++df)
      for (int k = 0; k < nlayers; ++k) {
        v1[w2h.dofmap_host(cell, df) + k] = pw[0][w2.dofmap_host(cell, df) + k];
        v2[w2h.dofmap_host(cell, df) + k] = pw[1][w2.dofmap_host(cell, df) + k];
      }
    for (int k = 0; k <= nlayers; ++k) v3[wt.dofmap_host(cell, 0) + k] = pw[2][w2.dofmap_host(cell, 4) + k];
  }
  to_device(u1, v1);
  to_device(u2, v2);
  to_device(u3, v3);
}

namespace {

void require_inactive(io::Output& out, const std::vector<std::string>& ids, const std::string& what) {
  for (const std::string& id : ids)
    if (out.is_active(id)) throw std::runtime_error("gungho_model port: the " + what + " diagnostic is not ported");
}

// l2_norm_alg: sqrt(f . M f) with the space's lowest-order mass matrix.
r_def l2_norm(Model& model, const Field& f) {
  const Field rhs(f.fs_ptr(), "rhs_field");
  builtins::setval_c(rhs, 0.0);
  ops::matrix_vector(rhs, f, model.constants->mass_matrix(f.fs().kind()));
  return std::sqrt(builtins::X_innerproduct_Y(rhs, f));
}

}  // namespace

void initialise_output(Model& model) {
  const Config::Io& io = model.config.io;
  // XIOS output of planar meshes is not ported; with no diagnostic output
  // requested there is nothing for it to write (the port writes no checkpoints).
  if (io.use_xios_io && (io.write_diag || model.u.fs().mesh().is_spherical())) {
    io::XiosSetup s;
    s.client_id = "gungho_model";
    s.context_id = "gungho_atm";
    s.calendar_type = model.config.time.calendar_type;
    s.calendar_origin = model.config.time.calendar_origin;
    s.calendar_start = model.config.time.calendar_start;
    if (model.config.time.calendar != "timestep")
      throw std::runtime_error("gungho_model port: only the timestep calendar is ported");
    s.seconds_per_step = model.settings.dt;
    s.first_step = model.config.time.timestep_start;
    s.file_convention = io.file_convention;
    if (io.write_diag) s.diag_files = io.diag_active_files;
    s.diagnostic_frequency = io.diagnostic_frequency;
    s.diag_always_on_sampling = io.diag_always_on_sampling;
    // gungho_model_mod's before_context_close, with physics: the multidata axis sizes.
    if (model.atm) {
      s.axis_dimensions = model.atm->multidata_axis_dimensions();
      for (const AtmPhysics::ZoomAxis& z : model.atm->multidata_zoom_axes()) s.zoom_axes.push_back({z.id, z.begin, z.n});
    }
    model.output = io::make_xios_output(s, model.meshes, model.spaces, model.coordinates);
    // write_initial_output: the clock's initialisation step.
    model.output->advance(0);
  }
  if (io.write_initial && io.write_diag) write_diagnostics(model, 0);
}

void advance_output(Model& model, const int timestep) {
  if (model.output) model.output->advance(timestep - model.config.time.timestep_start + 1);
}

// Port of gungho_diagnostics_driver (no physics, dry, global). With XIOS the
// fields are written; without it LFRic writes nodal text files (.m), which
// the port does not, but the logged norms are still computed. Timestep 0 is
// the initial state.
void write_diagnostics(Model& model, const int timestep) {
  const Config::Io& io = model.config.io;
  if (!io.write_diag) return;
  const bool init = timestep == 0;
  if (!init && timestep % io.diagnostic_frequency != 0) return;
  io::Output* out = model.output.get();
  const std::string prefix = init ? "init_" : "";
  // diagnostic_to_be_sampled: always true without XIOS.
  const auto sampled = [&](const std::string& id) { return out == nullptr || out->is_active(id); };
  const auto write = [&](const std::string& id, const Field& f) {
    if (out && out->is_active(prefix + id)) out->write(prefix + id, f);
  };
  log_event("Gungho: writing diagnostic output", LogLevel::Debug);
  write("rho", model.rho);
  write("theta", model.theta);
  write("exner", model.exner);
  if (out) {
    require_inactive(*out, {prefix + "height_w0", prefix + "height_w2h", prefix + "height_w3", prefix + "height_wth"},
                     "height");
    // write_vector_diagnostic('u'). On a copy: split_wind exchanges its
    // input's halos, and exchanging the prognostic wind would replace this
    // process's annexed values with the owners' copies (Finding 12),
    // changing the divergence computed below.
    const Field temp_field(model.u.fs_ptr(), "temp_field");
    builtins::setval_X(temp_field, model.u);
    const Field u1(model.fs(FsKind::W2H), "u1_wind"), u2(model.fs(FsKind::W2H), "u2_wind"),
        u3(model.fs(FsKind::Wtheta), "u3_wind");
    split_wind(model, u1, u2, u3, temp_field);
    write("u_in_w2h", u1);
    write("v_in_w2h", u2);
    write("w_in_wth", u3);
    require_inactive(*out, {"xi1", "xi2", "xi3", "init_xi1", "init_xi2", "init_xi3"}, "vorticity");
    require_inactive(*out, {"potential_vorticity", "init_potential_vorticity"}, "potential vorticity");
  }
  // (Without XIOS the Fortran also writes the wind, vorticity and potential
  // vorticity as nodal files; they log nothing and are not ported.)

  // write_divergence_diagnostic
  if (sampled("divergence") || sampled("init_divergence")) {
    const Field div(model.fs(FsKind::W3), "divergence");
    ops::dg_matrix_vector(div, model.u, model.constants->im3_div());
    log_event("L2 of divergence =" + fortran_e(l2_norm(model, div), 16, 8));
    write("divergence", div);
  }
  // write_hydbal_diagnostic (debug log level only)
  if (Logger::instance().at_level(LogLevel::Debug)) {
    const Field hyd(model.fs(FsKind::W2V), "hyd_imbal");
    builtins::setval_c(hyd, 0.0);
    const ops::ThermodynamicState thermo{model.exner, model.theta, model.moist_dyn[gas_law], model.moist_dyn[total_mass]};
    ops::hydrostatic(hyd, thermo, get_geopotential(model), model.settings.cp, model.constants->quadrature());
    ops::enforce_bc(hyd);
    log_event("L2 of hydrostatic imbalance =" + fortran_e(l2_norm(model, hyd), 16, 8), LogLevel::Debug);
  }
}

void finalise_output(Model& model) {
  if (model.output) model.output->finalise();
  model.output.reset();
}

}  // namespace gungho_model
