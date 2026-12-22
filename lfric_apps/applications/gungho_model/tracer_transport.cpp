#include "applications/gungho_model/tracer_transport.hpp"

#include <cctype>
#include <map>
#include <string>
#include <vector>

#include "applications/gungho_model/atm_fields.hpp"
#include "applications/gungho_model/atm_physics.hpp"
#include "applications/gungho_model/chemistry_fields.hpp"
#include "applications/gungho_model/ffsl.hpp"
#include "infrastructure/kernel.hpp"
#include "components/science/builtins.hpp"

namespace gungho_model {

using lfric::Field;
namespace psy = lfric::psy;

namespace {

const char* const age_name = "ageofair";

// ageofair_kernel: zeros the lowest reset_level levels of the age-of-air tracer.
struct ageofair_kernel {
  static constexpr const char* name = "ageofair";
  static constexpr auto meta_args = psy::args(psy::field(psy::GH_REAL, psy::GH_WRITE, psy::W3),
                                              psy::scalar(psy::GH_INTEGER, psy::GH_READ));
  static constexpr auto operates_on = psy::CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& /*col*/, const psy::out<>& age, const int& reset_level) const {
    for (int k = 0; k < reset_level; ++k)
      for (int df = 0; df < age.ndf(); ++df) age(df, k) = 0.0;
  }
};

// The age-of-air field, in the model's W3 space (the 'ageofair' of pos_tracer_last_outer); init_ageofair zeros it.
Field& age_field(Model& model) {
  // (never destroyed: the field would be freed after Kokkos::finalize)
  static Field* f = nullptr;
  if (!f) {
    f = new Field(model.fs(lfric::FsKind::W3), age_name);
    lfric::builtins::setval_c(*f, 0.0);
  }
  return *f;
}

struct Tracers {
  std::vector<std::string> all_pos, all_gen, last_pos, last_gen;
  bool any() const { return !(all_pos.empty() && all_gen.empty() && last_pos.empty() && last_gen.empty()); }
};

// The collections of create_physics_prognostics_mod's adv_coll arguments that the configuration has (the fields
// the store holds).
Tracers collections(Model& model) {
  Tracers t;
  // gungho_transport_control_alg transports no tracer in a dry model, whatever collections the fields are in: neither the age of air, nor
  // the chemistry field h2o that create_physics_prognostics registers for h2o_rad_opt 'prognostic' in a dry model
  if (model.settings.moisture_formulation == "dry") return t;
  // ageofair (create_gungho_prognostics) is a last-outer positive tracer, independent of the physics
  if (model.settings.transport.transport_ageofair) t.last_pos.push_back(age_name);
  if (!model.atm) return t;
  const atm::Store& store = model.atm->store;
  const lfric::NamelistFile& nml = *store.config;
  const auto add = [&](std::vector<std::string>& to, const char* name) {
    if (store.has(name)) to.push_back(name);
  };
  if (nml.get_logical("microphysics", "l_mcr_precfrac", false)) add(t.all_pos, "precfrac");
  if (nml.get_logical("microphysics", "microphysics_casim", false)) {
    // the CASIM numbers; the droplet number only with mechanistic activation (casim_iopt_act /= 0)
    if (nml.get_string("microphysics", "casim_activation", "fixed") != "fixed") add(t.last_pos, "nl_mphys");
    for (const char* n : {"nr_mphys", "ni_mphys", "ns_mphys", "ng_mphys"}) add(t.last_pos, n);
  }
  // The tracers that are not ported must not be left untransported silently.
  const auto lower = [](std::string x) {
    for (char& c : x) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    return x;
  };
  // the HoC turbulence fields with adv_turb_field: tke_bl, and with bdy_tke my3 the variances (positive) and the
  // covariance (general)
  if (lower(nml.get_string("blayer", "bl_scheme", "")) == "hoc" && nml.get_logical("blayer", "adv_turb_field", false)) {
    add(t.last_pos, "tke_bl");
    if (lower(nml.get_string("blayer", "bdy_tke", "")) == "my3") {
      add(t.last_pos, "tsq_bl");
      add(t.last_pos, "qsq_bl");
      add(t.last_gen, "cov_bl");
    }
  }
  const std::string chem = lower(nml.get_string("chemistry", "chem_scheme", "none"));
  const bool um_aerosol = lower(nml.get_string("section_choice", "aerosol", "none")) == "um";
  const std::string glomap = lower(nml.get_string("aerosol", "glomap_mode", "climatology"));
  if (chem == "offline_ox") {
    // offline oxidants: H2O2 advected with GLOMAP-mode UKCA; O3, NO3, OH and HO2 are not advected
    if (um_aerosol && glomap == "ukca") add(t.last_pos, "h2o2");
  } else if (chem == "strattrop") {
    // create_physics_prognostics_mod (1270-1640): every tracer is a last-outer positive tracer except the six never advected
    // and, with l_ukca_ro2_ntp, the RO2 class; h2o2, o3, no3, oh and ho2 are advected with GLOMAP-mode UKCA (as here)
    if (!um_aerosol || glomap != "ukca")
      throw std::runtime_error("gungho_model port: StratTrop is ported with GLOMAP-mode UKCA only");
    const bool ro2_ntp = nml.get_logical("chemistry", "l_ukca_ro2_ntp", false);
    for (const std::string& n : strattrop_dump_tracers())
      if (!strattrop_never_advected(n) && !(ro2_ntp && strattrop_ro2(n))) add(t.last_pos, n.c_str());
  } else if (chem == "flexchem") {
    // the flexible chemistry's gas abundances are never advected (create_physics_prognostics: an 'ancil' gas has no advection collection)
  } else if (chem != "none") {
    throw std::runtime_error("gungho_model port: transport of the chemistry tracers of chem_scheme " + chem + " is not ported");
  }
  // (create_physics_prognostics: a prognostic gas is advected; h2o only in a dry model, which has returned above)
  for (const char* gas : {"ch4", "co", "co2", "n2o", "h2", "nh3", "hcn", "he", "n2", "o2", "cs", "k", "li", "na", "rb", "tio", "vo", "so2", "o3"})
    if (lower(nml.get_string("radiative_gases", std::string(gas) + "_rad_opt", "off")) == "prognostic")
      throw std::runtime_error(std::string("gungho_model port: transport of the prognostic gas ") + gas + " is not ported");
  if (um_aerosol) {
    // (create_physics_prognostics: the GLOMAP-mode dust with dust_and_clim; with ukca every mode's tracers)
    const std::string& gm = glomap;
    if (gm == "ukca")  // the aerosol precursors, then every mode's number and component mixing ratios
      for (const char* n : {"dms", "so2", "h2so4", "dmso", "monoterpene", "secondary_organic", "n_nuc_sol",
                            "nuc_sol_su", "nuc_sol_om", "n_ait_sol", "ait_sol_su", "ait_sol_bc", "ait_sol_om",
                            "n_acc_sol", "acc_sol_su", "acc_sol_bc", "acc_sol_om", "acc_sol_ss", "n_cor_sol",
                            "cor_sol_su", "cor_sol_bc", "cor_sol_om", "cor_sol_ss", "n_ait_ins", "ait_ins_bc",
                            "ait_ins_om", "n_acc_ins", "acc_ins_du", "n_cor_ins", "cor_ins_du"})
        add(t.last_pos, n);
    if (gm == "dust_and_clim")
      for (const char* n : {"n_acc_ins", "acc_ins_du", "n_cor_ins", "cor_ins_du"}) add(t.last_pos, n);
  }
  // murk_prognostic: the murk is advected with the last_pos tracers (create_physics_prognostics). The Fortran initialises it to
  // 0 only with aerosol 'um' (init_aerosol_fields); with another section it is left uninitialised, which is not ported.
  if (nml.get_logical("aerosol", "murk_prognostic", false)) {
    if (!um_aerosol) throw std::runtime_error("gungho_model port: murk_prognostic needs aerosol 'um' (otherwise murk is uninitialised)");
    add(t.last_pos, "murk");
  }
  if (nml.get_logical("convection", "l_conv_prog_dtheta", false) && nml.get_logical("convection", "adv_conv_prog_dtheta", false))
    add(t.all_gen, "conv_prog_dtheta");
  if (nml.get_logical("convection", "l_conv_prog_dq", false) && nml.get_logical("convection", "adv_conv_prog_dq", false))
    add(t.all_gen, "conv_prog_dmv");
  // l_conv_prog_precip: um_physics_init sets it with UM Gregory-Rowntree convection only
  if (lower(nml.get_string("section_choice", "convection", "none")) == "um" &&
      lower(nml.get_string("convection", "cv_scheme", "gregory_rowntree")) == "gregory_rowntree")
    add(t.all_pos, "conv_prog_precip");
  if (nml.get_string("cloud", "scheme", "") == "pc2") {
    add(t.all_pos, "liquid_fraction");
    add(t.all_pos, "frozen_fraction");
    add(t.all_pos, "bulk_fraction");
    add(t.last_pos, "departure_exner_wth");
  }
  return t;
}

// The values after slow physics, per tracer (the collections' _after_slow fields).
std::map<std::string, Field>& after_slow() {
  // (never destroyed: the fields would be freed after Kokkos::finalize)
  static auto* m = new std::map<std::string, Field>;
  return *m;
}

// tracer_collection_transport_alg: transports each tracer of a collection from its after-slow value, with the
// settings of the transport entry `entry`, and puts the result back in the store. Like check_transport_name, a
// collection without an entry is not transported.
void transport_collection(Model& model, FfslTransport& ftc, const std::vector<std::string>& names, const char* entry) {
  if (names.empty()) return;
  const NamelistTransport& t = model.settings.transport;
  bool listed = false;
  for (const std::string& n : t.field_names) listed = listed || n == entry;
  if (!listed) return;
  const int i = t.index_of(entry);
  if (t.scheme[i] != 3 && !ftc.mol_transport)
    throw std::runtime_error("gungho_model port: tracer transport is ported for split FFSL and 3D method of lines only");
  if (t.equation_form[i] != 2 && t.equation_form[i] != 3)
    throw std::runtime_error("gungho_model port: conservative tracer transport is not ported");
  for (const std::string& name : names) {
    lfric::log_event("Advecting " + name, lfric::LogLevel::Debug);
    const Field& before = after_slow().at(name);
    const Field after(before.fs_ptr(), name);
    if (ftc.mol_transport)
      ftc.mol_transport(after, before, i);
    else
      ffsl_split_transport_field(ftc, after, before, i);
    if (name == age_name)
      lfric::builtins::setval_X(age_field(model), after);
    else {
      atm::Store& store = model.atm->store;
      atm::import_field(store[name], after, store.ncells);
    }
  }
}

}  // namespace

std::function<void(FfslTransport&)> make_tracer_hook(Model& model, const int outer, const Stepper stepper) {
  if (!collections(model).any()) return {};
  if (stepper == Stepper::tr) return {};  // not transported in the TR stage of TR-BDF2
  return [&model, outer](FfslTransport& ftc) {
    const Tracers t = collections(model);
    if (outer == 1) {
      // the fields are still as slow physics left them: the _after_slow copies
      for (const auto* list : {&t.all_pos, &t.all_gen, &t.last_pos, &t.last_gen})
        for (const std::string& name : *list) {
          auto it = after_slow().find(name);
          if (name == age_name) {
            if (it == after_slow().end())
              it = after_slow().emplace(name, Field(model.fs(lfric::FsKind::W3), name + "_after_slow")).first;
            lfric::builtins::setval_X(it->second, age_field(model));
            continue;
          }
          atm::Store& store = model.atm->store;
          if (it == after_slow().end())
            it = after_slow().emplace(name, Field(model.theta.fs_ptr(), name + "_after_slow")).first;
          atm::export_field(store[name], it->second, store.ncells);
        }
    }
    transport_collection(model, ftc, t.all_gen, "gen_tracer");
    transport_collection(model, ftc, t.all_pos, "pos_tracer");
    if (outer == model.settings.outer_iterations) {
      transport_collection(model, ftc, t.last_gen, "gen_tracer");
      transport_collection(model, ftc, t.last_pos, "pos_tracer");
    }
  };
}

lfric::Field& ageofair_field(Model& model) { return age_field(model); }

void ageofair_update(Model& model) {
  const NamelistTransport& t = model.settings.transport;
  if (!t.transport_ageofair) return;
  Field& age = age_field(model);
  // ones = 1; age = age + dt * ones; the lowest levels zeroed
  lfric::builtins::inc_a_plus_X(model.settings.dt, age);
  psy::invoke(ageofair_kernel{}, age, t.ageofair_reset_level);
}

}  // namespace gungho_model
