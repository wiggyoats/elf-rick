// Initialisation from a start dump: see start_dump.hpp.
#include "applications/gungho_model/start_dump.hpp"

#include <cmath>
#include <stdexcept>
#include <vector>

#include "applications/gungho_model/chemistry_fields.hpp"
#include "applications/gungho_model/column_physics.hpp"
#include "applications/gungho_model/ffsl.hpp"
#include "applications/gungho_model/gungho_model_kernels.hpp"
#include "applications/gungho_model/physics.hpp"
#include "applications/gungho_model/sample_w3_to_wtheta_kernel.hpp"
#include "applications/gungho_model/semi_implicit_kernels.hpp"
#include "applications/gungho_model/si_operators_kernels.hpp"
#include "applications/gungho_model/split_combine_w2_field_kernels.hpp"
#include "applications/gungho_model/start_dump_kernels.hpp"
#include "infrastructure/log.hpp"
#include "interfaces/jules_interface/modules/jules_control_init_mod.hpp"
#include "components/lfric-xios/output.hpp"
#include "infrastructure/psy.hpp"
#include "components/science/builtins.hpp"
#include "components/science/coordinates.hpp"
#include "components/science/mass_matrix_solver.hpp"
#include "components/science/operators.hpp"

namespace gungho_model {

using namespace lfric;

namespace {

// The model's Wtheta zero field (upward_wind_in_wtheta: set to zero after it is read).
Field zero_field(Model& model, FsKind kind, const char* name) {
  Field f(model.fs(kind), name);
  builtins::setval_c(f, 0.0);
  return f;
}

// get_nearest_level: the (one-based) level whose eta is nearest 0.01 * height.
int nearest_level(const Mesh& mesh, const int height) {
  const std::vector<r_def>& eta = mesh.eta();
  int best = 0;
  r_def best_abs = std::abs(eta[0] - 0.01 * height);
  for (std::size_t i = 1; i < eta.size(); ++i) {
    const r_def a = std::abs(eta[i] - 0.01 * height);
    if (a < best_abs) {
      best_abs = a;
      best = static_cast<int>(i);
    }
  }
  return best + 1;
}

}  // namespace

// hydrostatic_balance of map_fd_to_prognostics_alg_mod: with exner_from_rho, the Exner pressure from the equation of state at
// the level eos_height names; then, shallow, hydrostatic balance with the vertical Coriolis term from there (and, with recompute_rho, the
// density from the equation of state), in the columns the mask (W3, null for every column) is on.
void hydrostatic_balance(Model& model, const Field& exner, const Field& rho, const Field& theta, const Field& u,
                         const std::array<Field, num_moist_factors>& moist_dyn, const int eos_height, const bool recompute_rho,
                         const bool exner_from_rho, const Field* lbc_mask) {
  const Settings& s = model.settings;
  const Coordinates& c = model.coordinates;
  const Field& phi = get_geopotential(model);
  const bool planar = !model.u.fs().mesh().is_spherical();

  // vert_coriolis: get_vert_coriolis (lowest order, always built)
  const Operator vert_coriolis(model.fs(FsKind::Wtheta), model.fs(FsKind::W2), "vert_coriolis");
  ops::check_coordinates(c);
  psy::invoke(dumpk::compute_vert_coriolis_matrix_kernel{c.transform, planar}, vert_coriolis, c.chi, c.panel_id,
              s.gw.scaled_omega, s.f_lat, model.constants->quadrature());

  // c_vert_term = M_theta^-1 (vert_coriolis u), with the boundary conditions
  const Field c_vert_term(model.fs(FsKind::Wtheta), "c_vert_term"), r_c(model.fs(FsKind::Wtheta), "r_c");
  builtins::setval_c(c_vert_term, 0.0);
  builtins::setval_c(r_c, 0.0);
  psy::invoke(sik::dg_inc_matrix_vector_kernel<r_def>{}, r_c, u, vert_coriolis);
  ops::enforce_bc(r_c);
  mass_matrix_solver_alg(*model.constants, s.solver, c_vert_term, r_c, true);
  ops::enforce_bc(c_vert_term);

  int eos_level = nearest_level(*model.meshes.prime, eos_height);
  if (eos_level == model.meshes.prime->nlayers() + 1) eos_level = eos_level - 1;

  if (exner_from_rho) {
    // sample_eos_pressure at level eos_level - 1 (the kernel's levels start at zero)
    const int eos_lev_m1 = eos_level - 1;
    psy::invoke(sik::sample_eos_pressure_kernel{s.rd, s.p_zero, s.kappa}, exner, rho, theta, moist_dyn[gas_law], eos_lev_m1,
                eos_lev_m1);
  }

  Field ones;
  if (lbc_mask == nullptr) {
    ones = Field(exner.fs_ptr(), "mask");
    builtins::setval_c(ones, 1.0);
    lbc_mask = &ones;
  }
  if (s.shallow) {
    psy::invoke(dumpk::hydrostatic_coriolis_kernel{}, exner, theta, c_vert_term, moist_dyn, phi, model.height_w3, *lbc_mask, s.cp,
                eos_level);
    if (recompute_rho)
      psy::invoke(init::sample_eos_rho_kernel{}, rho, exner, theta, moist_dyn[gas_law], *lbc_mask, s.kappa, s.rd, s.p_zero);
    return;
  }

  // A deep atmosphere: the balance with a constant gravity down to the surface (the kernel does it to the top too), the absolute temperature
  // of that state, and from the surface up the balance with the model's own geopotential for that temperature; then theta and the density again
  // (whatever recompute_rho says). With regrav_interp the temperature is first moved from geopotential heights to the model's.
  const Field geopotential_g_const(phi.fs_ptr(), "geopotential_g_const"), exner_in_wth(theta.fs_ptr(), "exner_in_wth"),
      temperature(theta.fs_ptr(), "temperature");
  builtins::a_times_X(geopotential_g_const, s.gravity, model.height_w3);
  psy::invoke(dumpk::hydrostatic_coriolis_kernel{}, exner, theta, c_vert_term, moist_dyn, geopotential_g_const, model.height_w3, *lbc_mask,
              s.cp, eos_level);
  psy::invoke(sci_k::sample_w3_to_wtheta_kernel<>{}, exner_in_wth, exner, model.height_wth, model.height_w3);
  builtins::X_times_Y(temperature, exner_in_wth, theta);
  if (s.regrav_interp) {
    const Field temp(theta.fs_ptr(), "temp");
    builtins::setval_X(temp, temperature);
    psy::invoke(dumpk::regrav_geopot_kernel{}, temperature, temp, model.height_wth, s.planet_radius);
  }
  psy::invoke(dumpk::regrav_preserve_t_kernel{}, exner, temperature, c_vert_term, moist_dyn[gas_law], moist_dyn[total_mass], phi,
              model.height_w3, model.height_wth, *lbc_mask, s.cp);
  psy::invoke(sci_k::sample_w3_to_wtheta_kernel<>{}, exner_in_wth, exner, model.height_wth, model.height_w3);
  builtins::X_divideby_Y(theta, temperature, exner_in_wth);
  psy::invoke(init::sample_eos_rho_kernel{}, rho, exner, theta, moist_dyn[gas_law], *lbc_mask, s.kappa, s.rd, s.p_zero);
}

Field read_start_dump_field(const Model& model, const std::string& id, const std::string& variable,
                            const std::shared_ptr<const FunctionSpace>& fs) {
  if (!model.output) throw std::runtime_error("start dump: reading " + id + " needs XIOS (use_xios_io)");
  Field f(fs, variable);
  model.output->read_field(id, f);
  return f;
}

// create_fd_prognostics_mod's chemistry fields (chem_scheme strattrop): read in place over init_chemistry_fields_alg's values.
void start_dump_chemistry_fields(const Model& model, atm::Store& store, const std::string&) {
  log_event("Reading the StratTrop chemistry tracers", LogLevel::Debug);
  for (const std::string& name : strattrop_dump_tracers()) {
    atm::Fld& f = store[name];
    if (f.empty || !f.fs) throw std::runtime_error("start dump: the chemistry field " + name + " is not allocated");
    atm::import_field(f, read_start_dump_field(model, "read_" + name, name, f.fs), store.ncells);
  }
}

void start_dump_prognostics(Model& model) {
  const Settings& s = model.settings;
  const auto w3 = model.fs(FsKind::W3), wt = model.fs(FsKind::Wtheta);
  log_event("Physics: Creating Finite Difference prognostics...");
  log_event("Physics: Finite diff prognostics created");
  const bool w2h_wind = s.start_dump.w2h_wind, dump_exner = s.start_dump.exner_method == "dump";
  Field ew_wind, ns_wind, h_wind, exner_in;
  if (w2h_wind) {
    h_wind = read_start_dump_field(model, "read_h_wind", "h_wind", model.fs(FsKind::W2H));
  } else {
    ew_wind = read_start_dump_field(model, "read_ew_wind_in_w3", "ew_wind", w3);
    ns_wind = read_start_dump_field(model, "read_ns_wind_in_w3", "ns_wind", w3);
  }
  const Field dry_rho = read_start_dump_field(model, "read_dry_rho_in_w3", "rho", w3);
  if (dump_exner) exner_in = read_start_dump_field(model, "read_exner_in_w3", "exner", w3);
  // (combine_w2_field takes the vertical wind on W2V, whose two dofs a cell are Wtheta's)
  const Field upward_wind = zero_field(model, w2h_wind ? FsKind::W2V : FsKind::Wtheta, "upward_wind_in_wtheta");
  (void)read_start_dump_field(model, "read_upward_wind_in_wtheta", "upward_wind", wt);  // read, then set to zero below
  const Field theta_in = read_start_dump_field(model, "read_theta_in_wtheta", "theta", wt);
  const Field mv = read_start_dump_field(model, "read_mv_in_wtheta", "m_v", wt);
  const Field mcl = read_start_dump_field(model, "read_mcl_in_wtheta", "m_cl", wt);
  const Field mcf = read_start_dump_field(model, "read_mcf_in_wtheta", "m_cf", wt);
  const Field mrain = read_start_dump_field(model, "read_mr_in_wtheta", "m_r", wt);
  log_event("Physics: Initialised FD prognostic fields from UM2LFRic dump");

  // map_fd_to_prognostics
  builtins::setval_X(model.theta, theta_in);
  builtins::setval_X(model.rho, dry_rho);
  builtins::setval_X(model.mr[imr_v], mv);
  builtins::setval_X(model.mr[imr_cl], mcl);
  builtins::setval_X(model.mr[imr_s], mcf);
  builtins::setval_X(model.mr[imr_r], mrain);
  builtins::setval_c(model.mr[imr_ci], 0.0);
  builtins::setval_c(model.mr[imr_g], 0.0);
  builtins::setval_c(upward_wind, 0.0);
  if (w2h_wind) {
    // the wind on the cell faces, times their areas (no boundary condition is applied here, as in the Fortran)
    const FfslMeshConstants& c = get_ffsl_mesh_constants(model);
    psy::invoke(sci_k::combine_w2_field_kernel<r_def>{}, model.u, h_wind, upward_wind, psy::read_only(c.face_selector_ew, *c.w3_2d),
                psy::read_only(c.face_selector_ns, *c.w3_2d));
    builtins::inc_X_times_Y(model.u, compute_da_at_w2(model));
  } else {
    set_wind(model, model.u, ew_wind, ns_wind, upward_wind);
  }
  moist_dyn_factors(model);
  if (s.start_dump.sort_theta) psy::invoke(siop::sort_ref_kernel<r_def>{}, model.theta);
  if (dump_exner)
    builtins::setval_X(model.exner, exner_in);  // (as read: neither balanced nor consistent with the equation of state)
  else
    hydrostatic_balance(model, model.exner, model.rho, model.theta, model.u, model.moist_dyn, s.start_dump.eos_height, false, true,
                        nullptr);
  log_event("Gungho: Set prognostic fields from FD fields");
}

void start_dump_physics_fields(const Model& model, atm::Store& store) {
  // The fields read in place (setup_ancil_field adds the physics field itself to the dump's collection).
  const struct { const char* variable; const char* field; } in_place[] = {
      {"zh", "zh"}, {"area_fraction", "area_fraction"}, {"bulk_fraction", "bulk_fraction"},
      {"liquid_fraction", "liquid_fraction"}, {"frozen_fraction", "frozen_fraction"}, {"z0msea", "z0msea"}};
  for (const auto& e : in_place) {
    if (!store.has(e.field)) continue;
    atm::Fld& f = store[e.field];
    if (f.empty || !f.fs) continue;
    atm::import_field(f, read_start_dump_field(model, std::string("read_") + e.field, e.variable, f.fs), store.ncells);
  }
  if (model.settings.ancil.from_start_dump) {
    // ancil_option 'start_dump': the ozone, and the surface temperature on the sea tiles (update_tstar_alg)
    atm::Fld& ozone = store["ozone"];
    if (ozone.empty || !ozone.fs) throw std::runtime_error("start dump: the field ozone is not allocated");
    atm::import_field(ozone, read_start_dump_field(model, "read_ozone", "ozone", ozone.fs), store.ncells);
    const atm::Fld& zh = store["zh"];  // (a field of one value a column)
    const Field tstar = read_start_dump_field(model, "read_tstar", "tstar", zh.fs);
    const auto t = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), tstar.data());
    atm::Fld& tile_temperature = store["tile_temperature"];
    namespace jc = lfric::physics::jules_control_init_mod;
    for (int c = 0; c < store.nowned; ++c)
      for (int i = 0; i < jc::n_sea_tile; ++i)
        tile_temperature.r[static_cast<std::size_t>(tile_temperature.fs->dofmap_host(c, 0)) * static_cast<std::size_t>(tile_temperature.ndata) +
                           static_cast<std::size_t>(jc::first_sea_tile - 1 + i)] = t(zh.fs->dofmap_host(c, 0));
  }
  if (store.config->get_string("chemistry", "chem_scheme", "none") == "strattrop")
    start_dump_chemistry_fields(model, store, store.config->path());
  // dust_transform_kernel: GLOMAP-mode dust from the two dust divisions of the dump
  {
    const auto& nml = *store.config;
    if (nml.get_string("section_choice", "aerosol", "none") != "um" ||
        nml.get_string("aerosol", "glomap_mode", "off") != "dust_and_clim")
      return;
    atm::Fld& n_acc = store["n_acc_ins"];
    atm::Fld& acc_du = store["acc_ins_du"];
    atm::Fld& n_cor = store["n_cor_ins"];
    atm::Fld& cor_du = store["cor_ins_du"];
    const Field dust1 = read_start_dump_field(model, "read_dust1_mmr", "dust1_mmr", n_acc.fs);
    const Field dust2 = read_start_dump_field(model, "read_dust2_mmr", "dust2_mmr", n_acc.fs);
    const auto d1 = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), dust1.data());
    const auto d2 = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), dust2.data());
    const double rhop = 2.65e+3, rgas = model.settings.rd;
    const double boltzmann = 1.3804e-23;
    const double pi = 4.0 * std::atan(1.0);
    const double kext6[6] = {652.797, 3626.7, 976.290, 260.675, 77.6338, 23.9075};
    const double kext2[2] = {700.367, 141.453};
    const double drep6c[6] = {1.42261347e-21, 4.49873508e-20, 1.42261347e-18, 4.49873508e-17, 1.42261347e-15, 4.49873508e-14};
    double p1[6] = {0.0, 0.035, 0.22, 0.745, 0.0, 0.0};
    double p2[6] = {0.0, 0.0, 0.0, 0.219, 0.781, 0.0};
    double sum1 = 0.0, sum2 = 0.0;
    for (int i = 0; i < 6; ++i) sum1 = sum1 + kext6[i] * p1[i];
    for (int i = 0; i < 6; ++i) sum2 = sum2 + kext6[i] * p2[i];
    for (int i = 0; i < 6; ++i) p1[i] = p1[i] * kext2[0] / sum1;
    for (int i = 0; i < 6; ++i) p2[i] = p2[i] * kext2[1] / sum2;
    const double volconst = 6.0 * boltzmann / (rhop * rgas * pi);
    // indices of the Fortran's 1-based p1(2), ... are one less here
    for (std::size_t i = 0; i < n_acc.r.size(); ++i) {
      const double bin6_2 = d1(i) * p1[1];
      const double bin6_3 = d1(i) * p1[2];
      const double bin6_4 = d1(i) * p1[3] + d2(i) * p2[3];
      const double bin6_5 = d2(i) * p2[4];
      n_acc.r[i] = volconst * (bin6_2 / drep6c[1] + (bin6_3 * 0.5) / drep6c[2]);
      n_cor.r[i] = volconst * ((bin6_3 * 0.5) / drep6c[2] + bin6_4 / drep6c[3] + bin6_5 / drep6c[4]);
      acc_du.r[i] = bin6_2 + bin6_3 * 0.5;
      cor_du.r[i] = bin6_3 * 0.5 + bin6_4 + bin6_5;
    }
  }
}

}  // namespace gungho_model
