// The diagnostics of the GLOMAP and RADAER aerosol algorithms (glomap_aerosol_alg_mod, aerosol_ukca_alg_mod, glomap_ccn_diags_mod,
// radaer_diags_mod, and locate_tropopause_alg's processed__trop_level), by the XIOS ids the Fortran writes.
#include <stdexcept>
#include <string>
#include <vector>

#include "applications/gungho_model/atm_physics.hpp"
#include "components/lfric-xios/output.hpp"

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

void AtmPhysics::refuse_diagnostics(const char* prefix, const std::vector<std::string>& names, const std::string& why) const {
  for (const std::string& n : names)
    if (diagnostic_requested(prefix + n))
      throw std::runtime_error("the diagnostic " + (prefix + n) + ", which an output file requests, is not ported" + (why.empty() ? "" : ": " + why));
}

void AtmPhysics::trop_level_diag() { refuse_diagnostics("processed__", {"trop_level"}); }

void AtmPhysics::glomap_aerosol_diags() {
  refuse_diagnostics("aerosol__", glomap_fields());
  if (nml_.get_string("aerosol", "glomap_mode", "climatology") == "climatology") refuse_diagnostics("aerosol__", ccn_fields());
}

void AtmPhysics::ukca_aerosol_diags() {
  refuse_diagnostics("aerosol__", glomap_fields());
  refuse_diagnostics("aerosol__", ukca_volume_fields());
  refuse_diagnostics("aerosol__", ccn_fields());
}

void AtmPhysics::radaer_diags() { refuse_diagnostics("aerosol__", depth_fields()); }

// easyaerosol_diags_mod: none is in a diagnostic file of the suite
void AtmPhysics::easyaerosol_diags(const bool sw, const bool lw) {
  for (const char* q : {"aer_%_abs_per_m", "aer_%_sca_per_m", "easy_%_abs", "easy_%_sca", "easy_%_ext", "easy_%_asy"})
    for (const char* spectrum : {"sw", "lw"}) {
      if (!(spectrum[0] == 's' ? sw : lw)) continue;
      std::string id = q;
      id.replace(id.find('%'), 1, spectrum);
      refuse_diagnostics("aerosol__", {id});
    }
}

}  // namespace gungho_model
