// The StratTrop chemistry fields of lfric_atm (chem_scheme 'strattrop'): their names, which are advected, and the
// emissions. Written from create_fd_prognostics_mod.f90 (the 80 the start dump or the case's chemistry file holds),
// create_physics_prognostics_mod.f90 1215-1650 (the advection and the emissions) and init_chemistry_fields_alg.
#pragma once

#include <set>
#include <string>
#include <vector>

namespace gungho_model {

// The tracers read at start-up (create_fd_prognostics_mod: setup_ancil_field of each), in the order of the Fortran.
inline const std::vector<std::string>& strattrop_dump_tracers() {
  static const std::vector<std::string> v = {
      "o3p", "o1d", "o3", "lumped_n", "n", "no", "no3", "no2", "n2o5", "ho2no2", "hono2", "h2o2", "ch4", "co",
      "hcho", "meoo", "meooh", "h", "oh", "ho2", "cl", "cl2o2", "clo", "oclo", "br", "lumped_br", "bro", "brcl",
      "brono2", "n2o", "lumped_cl", "hcl", "hocl", "hbr", "hobr", "clono2", "cfcl3", "cf2cl2", "mebr", "hono",
      "c2h6", "etoo", "etooh", "mecho", "meco3", "pan", "c3h8", "n_proo", "i_proo", "n_prooh", "i_prooh", "etcho",
      "etco3", "me2co", "mecoch2oo", "mecoch2ooh", "ppan", "meono2", "c5h8", "isooh", "ison", "macr", "macrooh",
      "mpan", "hacet", "mgly", "nald", "hcooh", "meco3h", "meco2h", "h2", "meoh", "msa", "nh3", "cs2", "csul", "h2s",
      "so3", "passive_o3", "age_of_air"};
  return v;
}

// Tracers the model holds that the dump does not read (iso2, macro2: init_chemistry_fields_alg's 1e-15 stays)
inline const std::vector<std::string>& strattrop_unread_tracers() {
  static const std::vector<std::string> v = {"iso2", "macro2"};
  return v;
}

inline const std::set<std::string>& strattrop_tracers() {
  static const std::set<std::string> s = [] {
    std::set<std::string> r(strattrop_dump_tracers().begin(), strattrop_dump_tracers().end());
    r.insert(strattrop_unread_tracers().begin(), strattrop_unread_tracers().end());
    return r;
  }();
  return s;
}

// The tracers in the order of the checkpoint (create_physics_prognostics_mod: the chemistry block, without the five oxidants
// (h2o2, o3, no3, oh, ho2) that the aerosol-precursor block checkpoints after them).
inline const std::vector<std::string>& strattrop_checkpoint_tracers() {
  static const std::vector<std::string> v = {
      "o3p", "n", "no", "lumped_n", "n2o5", "ho2no2", "hono2", "ch4", "co", "hcho", "meooh", "h",
      "cl", "cl2o2", "clo", "oclo", "br", "lumped_br", "brcl", "brono2", "n2o", "lumped_cl", "hocl", "hbr",
      "hobr", "clono2", "cfcl3", "cf2cl2", "mebr", "hono", "c2h6", "etooh", "mecho", "pan", "c3h8", "n_prooh",
      "i_prooh", "etcho", "me2co", "mecoch2ooh", "ppan", "meono2", "c5h8", "isooh", "ison", "macr", "macrooh", "mpan",
      "hacet", "mgly", "nald", "hcooh", "meco3h", "meco2h", "h2", "meoh", "msa", "nh3", "cs2", "csul",
      "h2s", "so3", "passive_o3", "age_of_air", "meoo", "etoo", "meco3", "n_proo", "i_proo", "etco3", "mecoch2oo", "o1d",
      "no2", "bro", "hcl", "iso2", "macro2"};
  return v;
}

// Never advected (create_physics_prognostics_mod: 'Fields that are never advected')
inline bool strattrop_never_advected(const std::string& n) {
  return n == "o1d" || n == "no2" || n == "bro" || n == "hcl" || n == "iso2" || n == "macro2";
}

// The RO2 class: advected unless l_ukca_ro2_ntp
inline bool strattrop_ro2(const std::string& n) {
  return n == "meoo" || n == "etoo" || n == "meco3" || n == "n_proo" || n == "i_proo" || n == "etco3" || n == "mecoch2oo";
}

// The emissions (create_physics_prognostics_mod 1224-1265): 2D except emiss_no_aircrft. Never advected, read from the ancillaries.
inline const std::vector<std::string>& strattrop_emission_list() {
  static const std::vector<std::string> v = {"emiss_c2h6", "emiss_c3h8", "emiss_c5h8", "emiss_ch4", "emiss_co", "emiss_hcho",
                                             "emiss_me2co", "emiss_mecho", "emiss_nh3", "emiss_no", "emiss_meoh",
                                             "emiss_no_aircrft"};
  return v;
}
inline const std::set<std::string>& strattrop_emissions() {
  static const std::set<std::string> s(strattrop_emission_list().begin(), strattrop_emission_list().end());
  return s;
}

}  // namespace gungho_model
