// The diagnostics of the GLOMAP and RADAER aerosol algorithms (glomap_aerosol_alg_mod, aerosol_ukca_alg_mod, glomap_ccn_diags_mod,
// radaer_diags_mod, and locate_tropopause_alg's processed__trop_level), by the XIOS ids the Fortran writes.
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

#include "applications/gungho_model/atm_physics.hpp"
#include "applications/gungho_model/diagnostic_requests.hpp"
#include "components/lfric-xios/output.hpp"
#include "interfaces/physics_schemes_interface/kernel/glomap_ccn_diag.hpp"
#include "ukca/modules/ukca_config_specification_mod.hpp"
#include "ukca/modules/ukca_mode_setup.hpp"

namespace gungho_model {

namespace {

using Names = std::vector<std::string>;

// aerosol__<name> of glomap_aerosol_alg (and, first, of aerosol_ukca_alg), in the order of the writes
const Names& glomap_fields() {
  static const Names n = {
      "n_nuc_sol",      "nuc_sol_su",     "nuc_sol_om",     "n_ait_sol",       "ait_sol_su",      "ait_sol_bc",      "ait_sol_om",
      "n_acc_sol",      "acc_sol_su",     "acc_sol_bc",     "acc_sol_om",      "acc_sol_ss",      "n_cor_sol",       "cor_sol_su",
      "cor_sol_bc",     "cor_sol_om",     "cor_sol_ss",     "n_ait_ins",       "ait_ins_bc",      "ait_ins_om",      "n_acc_ins",
      "acc_ins_du",     "n_cor_ins",      "cor_ins_du",     "drydp_ait_sol",   "drydp_acc_sol",   "drydp_cor_sol",   "drydp_ait_ins",
      "drydp_acc_ins",  "drydp_cor_ins",  "wetdp_ait_sol",  "wetdp_acc_sol",   "wetdp_cor_sol",   "rhopar_ait_sol",  "rhopar_acc_sol",
      "rhopar_cor_sol", "rhopar_ait_ins", "rhopar_acc_ins", "rhopar_cor_ins",  "pvol_wat_ait_sol", "pvol_wat_acc_sol", "pvol_wat_cor_sol",
      "pvol_su_ait_sol", "pvol_bc_ait_sol", "pvol_om_ait_sol", "cloud_drop_no_conc"};
  return n;
}

// The further partial volumes of aerosol_ukca_alg
const Names& ukca_volume_fields() {
  static const Names n = {"pvol_su_acc_sol", "pvol_bc_acc_sol", "pvol_om_acc_sol", "pvol_ss_acc_sol", "pvol_su_cor_sol", "pvol_bc_cor_sol",
                          "pvol_om_cor_sol", "pvol_ss_cor_sol", "pvol_bc_ait_ins", "pvol_om_ait_ins", "pvol_du_acc_ins", "pvol_du_cor_ins"};
  return n;
}

// output_diags_for_glomap_ccn
const Names& ccn_fields() {
  static const Names n = {"ccn_number_conc_3nm", "ccn_number_conc_30nm", "ccn_number_conc_50nm", "mconc_du_acc_ins", "mconc_du_cor_ins"};
  return n;
}

// output_main_diags_for_radaer
const Names& depth_fields() {
  static const Names n = {"aod_ukca_ait_sol", "aaod_ukca_ait_sol", "aod_ukca_acc_sol", "aaod_ukca_acc_sol", "aod_ukca_cor_sol", "aaod_ukca_cor_sol",
                          "aod_ukca_ait_ins", "aaod_ukca_ait_ins", "aod_ukca_acc_ins", "aaod_ukca_acc_ins", "aod_ukca_cor_ins", "aaod_ukca_cor_ins"};
  return n;
}

}  // namespace

// Whether the Fortran's write_field of the id would send it to XIOS now: write_diag and use_xios_io, and an enabled file takes the field
// at this step (field_is_active; diag_always_on_sampling makes fields, but does not send what no file takes).
bool AtmPhysics::diagnostic_requested(const std::string& id) const {
  return model_.output && nml_.get_logical("io", "write_diag", false) && nml_.get_logical("io", "use_xios_io", false) &&
         model_.output->field_valid(id) && model_.output->in_output_file(id);
}

// write_field of a field of store `s`, by write_field_generic: the owned columns
void AtmPhysics::write_diagnostic(const std::string& id, const atm::Fld& f, const atm::Store& s) const {
  if (!diagnostic_requested(id)) return;
  if (f.empty) throw std::runtime_error("the diagnostic " + id + " is requested, but its field is empty in this configuration (the Fortran would send values outside it)");
  const std::size_t ncell = std::size_t(s.ncells);
  if (f.is_int) {
    const std::vector<double> values(f.i.begin(), f.i.end());
    model_.output->write_columns(id, values.data(), int(values.size() / ncell), s.nowned);
  } else {
    model_.output->write_columns(id, f.r.data(), int(f.r.size() / ncell), s.nowned);
  }
}

void AtmPhysics::write_site(const char* site) {
  if (!model_.output) return;
  const std::string name = site;
  for (const PortedDiagnostic& p : ported_diagnostics()) {
    if (name != p.site || !*p.field || !diagnostic_requested(p.id)) continue;
    if (!store.has(p.field)) throw std::runtime_error(std::string("the diagnostic ") + p.id + " is requested, but the port has no field " + p.field + " in this configuration");
    write_diagnostic(p.id, store[p.field], store);
  }
  write_made_fields(name);
}

void AtmPhysics::write_derived_fields() {
  write_site("derived");
  const std::pair<const char*, const char*> pressures[] = {{"processed__pressure_in_w3", "exner"}, {"processed__pressure_in_wth", "exner_in_wth"}};
  for (const auto& [id, exner] : pressures) {
    if (!diagnostic_requested(id)) continue;
    atm::Fld p = store[exner];
    const double one_over_kappa = model_.settings.cp / model_.settings.rd;  // (planet_config_mod: cp / rd, not 1 / kappa)
    for (double& x : p.r) x = std::pow(x, one_over_kappa);
    atm::inc_a_times_X(model_.settings.p_zero, p);
    write_diagnostic(id, p, store);
  }
}

void AtmPhysics::write_site_at_frequency(const char* site) {
  if (int(model_.timestep) % model_.config.io.diagnostic_frequency == 0) write_site(site);
}

void AtmPhysics::write_aerosol_fields(const std::vector<std::string>& names) {
  static const Names prime_mesh = {"n_acc_ins", "acc_ins_du", "n_cor_ins", "cor_ins_du", "cloud_drop_no_conc"};
  const bool coarse = coarse_aerosol_ && coarse_aerosol_->rad();
  for (const std::string& n : names) {
    if (coarse && std::find(prime_mesh.begin(), prime_mesh.end(), n) == prime_mesh.end()) continue;  // (refused at the start: diagnostic_ported)
    if (diagnostic_requested("aerosol__" + n)) write_diagnostic("aerosol__" + n, store[n], store);
  }
}

// processed__trop_level: the integer field, as reals
void AtmPhysics::trop_level_diag() {
  if (!diagnostic_requested("processed__trop_level")) return;
  atm::Store& s = coarse_aerosol_ && coarse_aerosol_->rad() ? coarse_aerosol_->store : store;
  write_diagnostic("processed__trop_level", s["trop_level"], s);
}

void AtmPhysics::glomap_aerosol_diags() {
  write_aerosol_fields(glomap_fields());
  // (with prognostic dust aerosol_ukca_alg writes these, at the end of the step)
  if (nml_.get_string("aerosol", "glomap_mode", "climatology") == "climatology") glomap_ccn_diags(false);
}

// aerosol_ukca_alg's writes: the fields of glomap_aerosol_alg, which with dust_and_clim are so sent twice in a step (once here, at its end), then
// drydp_ait_sol to pvol_om_ait_sol once more, then the other partial volumes. XIOS takes one value of a field a step (field_is_active is false
// once it has it), so with dust_and_clim the output holds glomap_aerosol_alg's values, from the slow physics; the calls are made as in the Fortran.
void AtmPhysics::ukca_aerosol_diags() {
  const std::string chem = nml_.get_string("chemistry", "chem_scheme", "none");
  if (chem == "strattrop" || chem == "strat_test") write_site("ukca_chemistry");
  write_site("ukca");
  const Names& all = glomap_fields();
  write_aerosol_fields(all);
  const auto from = std::find(all.begin(), all.end(), "drydp_ait_sol"), to = std::find(all.begin(), all.end(), "pvol_om_ait_sol") + 1;
  write_aerosol_fields(Names(from, to));
  write_aerosol_fields(ukca_volume_fields());
  glomap_ccn_diags(true);
}

// output_diags_for_glomap_ccn, from aerosol_ukca_alg (the mode widths of UKCA's set-up) or glomap_aerosol_alg (the climatology's)
void AtmPhysics::glomap_ccn_diags(const bool ukca) {
  if (coarse_aerosol_ && coarse_aerosol_->rad()) return;  // (refused at the start: diagnostic_ported)
  bool any = false;
  std::vector<atm::Fld> made(ccn_fields().size());
  std::vector<double*> out(made.size(), nullptr);
  for (std::size_t i = 0; i < made.size(); ++i) {
    const std::string id = "aerosol__" + ccn_fields()[i];
    if (!diagnostic_requested(id)) continue;
    made[i] = store["theta"];
    std::fill(made[i].r.begin(), made[i].r.end(), atm::real_unset());
    out[i] = made[i].r.data();
    any = true;
  }
  if (!any) return;
  namespace ms = lfric::physics::uk::ukca_mode_setup;
  namespace spec = lfric::physics::uk::ukca_config_specification_mod;
  auto& vars = ukca ? spec::glomap_variables : spec::glomap_variables_climatology;
  const int modes[] = {ms::mode_ait_sol, ms::mode_acc_sol, ms::mode_cor_sol, ms::mode_ait_insol, ms::mode_acc_insol, ms::mode_cor_insol};
  static const char* const suffix[] = {"ait_sol", "acc_sol", "cor_sol", "ait_ins", "acc_ins", "cor_ins"};
  double sigmag[lfric::physics::glomap_ccn_modes];
  const double *number[lfric::physics::glomap_ccn_modes], *drydp[lfric::physics::glomap_ccn_modes];
  for (int i = 0; i < lfric::physics::glomap_ccn_modes; ++i) {
    sigmag[i] = vars.sigmag(modes[i]);
    number[i] = store[std::string("n_") + suffix[i]].r.data();
    drydp[i] = store[std::string("drydp_") + suffix[i]].r.data();
  }
  const auto& fs = *store["theta"].fs;
  for (int c = 0; c < store.nowned; ++c) {
    const std::int32_t map = fs.dofmap_host(c, 0) + 1;
    lfric::physics::glomap_ccn_diag_code(store.nlayers, out[0], out[1], out[2], out[3], out[4], model_.settings.rd, sigmag, store["rho_in_wth"].r.data(),
                                         number, drydp, store["acc_ins_du"].r.data(), store["cor_ins_du"].r.data(), &map);
  }
  for (std::size_t i = 0; i < made.size(); ++i)
    if (out[i]) write_diagnostic("aerosol__" + ccn_fields()[i], made[i], store);
}

// initialise_main_diags_for_radaer in the store the kernel is called on: a requested depth is a zeroed field of the 2D mesh with the AOD
// wavelengths' values, the others stay empty. (With diag_always_on_sampling the Fortran makes them all, but sends only the requested.)
bool AtmPhysics::radaer_diags_begin(atm::Store& s) {
  bool any = false;
  for (const std::string& n : depth_fields()) any = any || diagnostic_requested("aerosol__" + n);
  if (!any) return false;
  for (const std::string& n : depth_fields()) {
    if (diagnostic_requested("aerosol__" + n)) {
      atm::Store::setval(s.create_2d(n, s.axis_size("aod_wavel")), 0.0);
    } else {
      atm::Fld e;  // (without a space, so that the call takes the requested fields' dofmap)
      e.name = n;
      e.empty = true;
      e.r.assign(1, 0.0);
      s.add(std::move(e));
    }
  }
  return true;
}

// output_main_diags_for_radaer, and the store's empty fields back for the steps without them
void AtmPhysics::radaer_diags_end(atm::Store& s) {
  for (const std::string& n : depth_fields())
    if (!s[n].empty) write_diagnostic("aerosol__" + n, s[n], s);
  for (const std::string& n : depth_fields()) s.create(n);
}

}  // namespace gungho_model
