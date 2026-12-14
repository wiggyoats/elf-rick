// um_ukca_init_mod.f90 um_ukca_init: the dust_and_clim branch (aerosol_ukca_dust_only_init) and the full UKCA
// branch (glomap_mode ukca, or a chemistry scheme: ukca_init, translated as um_ukca_init_ukca_init).
// um_physics_init's GLOMAP climatology set-up comes first, as in the model.
#include "physics/ukca/um_ukca_init.hpp"

#include <cctype>
#include <stdexcept>
#include <vector>
#include <string>

#include "physics/ukca/gen/um_ukca_init_mod.hpp"
#include "physics/ukca/gen/ukca_tracers_mod.hpp"
#include "physics/ukca/modules/chemistry_config_mod.hpp"
#include "physics/ukca/modules/section_choice_config_mod.hpp"
#include "physics/jules/modules/jules_control_init_mod.hpp"
#include "physics/jules/modules/jules_sea_seaice_mod.hpp"
#include "physics/jules/modules/jules_snow_mod.hpp"
#include "physics/jules/modules/jules_surface_mod.hpp"
#include "physics/jules/modules/jules_urban_mod.hpp"
#include "physics/jules/modules/jules_vegetation_mod.hpp"
#include "physics/jules/modules/nvegparm_mod.hpp"
#include "physics/jules/modules/pftparm_mod.hpp"
#include "physics/jules/modules/jules_surface_types_mod.hpp"
#include "physics/ukca/glomap_clim_init.hpp"
#include "physics/ukca/modules/ukca_nmspec_mod.hpp"
#include "physics/ukca/modules/um_ukca_init_mod.hpp"
#include "physics/um/modules/aerosol_config_mod.hpp"
#include "physics/um/modules/cv_run_mod.hpp"
#include "physics/um/modules/microphysics_config_mod.hpp"
#include "physics/um/modules/mphys_diags_mod.hpp"
#include "physics/um/modules/nlsizes_namelist_mod.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"
#include "physics/um/modules/ukca_option_mod.hpp"
#include "physics/um/ukca_scavenging_mod.hpp"

namespace lfric::physics::uk {

namespace {

// chemistry_config_mod and section_choice_config_mod (LFRic namelist modules) as read_*_namelist sets them;
// the mirrors (ukca/modules) hold only the defaults
void init_config(const lfric::NamelistFile& nml) {
  namespace cc = chemistry_config_mod;
  auto low = [](std::string x) { for (auto& c : x) c = char(std::tolower(static_cast<unsigned char>(c))); return x; };
  if (low(nml.get_string("section_choice", "aerosol", "")) == "um")
    section_choice_config_mod::aerosol = section_choice_config_mod::aerosol_um;
  const char* g = "chemistry";
  const std::string cs = low(nml.get_string(g, "chem_scheme", ""));
  if (cs == "offline_ox") cc::chem_scheme = cc::chem_scheme_offline_ox;
  else if (cs == "strat_test") cc::chem_scheme = cc::chem_scheme_strat_test;
  else if (cs == "strattrop") cc::chem_scheme = cc::chem_scheme_strattrop;
  else if (cs == "none") cc::chem_scheme = 1812984055;
  else if (cs == "flexchem") cc::chem_scheme = 415846852;
  else if (!cs.empty()) throw std::runtime_error("um_ukca_init: unknown chem_scheme " + cs);
  if (nml.raw(g, "i_chem_timestep_halvings")) cc::i_chem_timestep_halvings = nml.get_int(g, "i_chem_timestep_halvings");
  if (nml.raw(g, "i_ukca_chem_version")) cc::i_ukca_chem_version = nml.get_int(g, "i_ukca_chem_version");
  cc::l_ukca_asad_full = nml.get_logical(g, "l_ukca_asad_full", false);
  cc::l_ukca_linox_scaling = nml.get_logical(g, "l_ukca_linox_scaling", false);
  cc::l_ukca_quasinewton = nml.get_logical(g, "l_ukca_quasinewton", false);
  cc::l_ukca_ro2_ntp = nml.get_logical(g, "l_ukca_ro2_ntp", false);
  if (nml.raw(g, "lightnox_scale_fac")) cc::lightnox_scale_fac = nml.get_real(g, "lightnox_scale_fac");
  if (nml.raw(g, "ukca_chem_full_chunk_size")) {
    const auto v = nml.get_real_list(g, "ukca_chem_full_chunk_size");
    for (int i = 1; i <= 3 && i <= int(v.size()); ++i) cc::ukca_chem_full_chunk_size(i) = int(v[std::size_t(i - 1)]);
  }
  if (nml.raw(g, "photol_scheme") || nml.raw(g, "top_bdy_opt") || nml.raw(g, "fjx_solcyc_type"))
    throw std::runtime_error("um_ukca_init: photolysis / top boundary options (strattrop) not ported");
}

}  // namespace

void um_ukca_init(const lfric::NamelistFile& nml, int ncells_ukca, double timestep) {
  static bool done = false;
  if (done) return;
  namespace ac = aerosol_config_mod;
  ac::init(nml);
  init_config(nml);
  namespace cc = chemistry_config_mod;
  const bool aer_um = nml.get_string("section_choice", "aerosol", "none") == "um";
  const bool dust = aer_um && ac::glomap_mode == ac::glomap_mode_dust_and_clim;
  const bool full = (aer_um && ac::glomap_mode == ac::glomap_mode_ukca) || cc::chem_scheme == cc::chem_scheme_offline_ox ||
                    cc::chem_scheme == cc::chem_scheme_strat_test || cc::chem_scheme == cc::chem_scheme_strattrop;
  if (!dust && !full) return;
  // jules_control_init and um_physics_init, before um_ukca_init
  if (full) {
    // the JULES state UKCA reads (the land-tile environment fields, sparm for the tile roughness)
    jules_control_init_mod::init(nml);
    jules_surface_types_mod::init(nml);
    jules_surface_types_mod::init_albedo(nml);
    jules_sea_seaice_mod::init(nml);
    jules_vegetation_mod::init(nml);
    jules_snow_mod::init_canopy_snow(nml);
    jules_surface_mod::init_veg(nml);
    jules_surface_mod::init_tiles(nml);
    jules_urban_mod::init(nml);
    pftparm::init(nml);
    nvegparm::init(nml);
  }
  planet_constants_mod::init(nml);
  planet_constants_mod::init_radius(nml);
  glomap_clim_init(nml);
  ukca_option_mod::init(nml);
  mphys_diags_mod::init(nml);
  cv_run_mod::init(nml);
  microphysics_config_mod::microphysics_casim = nml.get_logical("microphysics", "microphysics_casim", false);
  if (nml.raw("microphysics", "casim_activation")) microphysics_config_mod::init_casim(nml);
  nlsizes_namelist_mod::init_bl_levels(nml);
  nlsizes_namelist_mod::init_model_levels(nml);
  // chem_timestep: &chemistry chem_timestep, imdi (< 0) when absent -> default_chem_timestep
  int chem_timestep = -32768;
  if (nml.raw("chemistry", "chem_timestep")) chem_timestep = nml.get_int("chemistry", "chem_timestep");
  if (chem_timestep < 0) {
    um_ukca_init_mod::i_chem_timestep = 3600;
  } else {
    const int i_timestep = int(timestep);
    if (chem_timestep < i_timestep || chem_timestep % i_timestep != 0)
      throw std::runtime_error("um_ukca_init: incorrect chem_timestep " + std::to_string(chem_timestep));
    um_ukca_init_mod::i_chem_timestep = chem_timestep;
  }
  if (dust) {
    aerosol_ukca_dust_only_init(ncells_ukca, nlsizes_namelist_mod::rows, nlsizes_namelist_mod::model_levels,
                                nlsizes_namelist_mod::bl_levels, timestep, cv_run_mod::l_param_conv);
  } else {
    namespace st = jules_surface_types_mod;
    jules_surface_types_mod::init(nml);
    const char* g = "jules_surface_types";
    auto ti = [&](const char* k) { return nml.get_int(g, k); };
    const double dzsoil_io_1 = 0.1;  // jules_physics_init: dzsoil_io(1:4) = 0.1, 0.25, 0.65, 2.0
    um_ukca_init_ukca_init(ncells_ukca, nlsizes_namelist_mod::rows, nlsizes_namelist_mod::model_levels,
                           nlsizes_namelist_mod::bl_levels, st::ntype, st::npft, ti("brd_leaf"), ti("ndl_leaf"),
                           ti("c3_grass"), ti("c4_grass"), ti("shrub"), ti("urban"), ti("lake"), ti("soil"), ti("ice"),
                           dzsoil_io_1, timestep, cv_run_mod::l_param_conv);
  }
  done = true;
}

void um_ukca_init_dust_only(const lfric::NamelistFile& nml, int ncells_ukca, double timestep) {
  um_ukca_init(nml, ncells_ukca, timestep);
}

namespace {
// UKCA field names (fldname_*, as ukca_get_tracer_varlist returns). The tracer list of StratTrop (chem_scheme 'strattrop', GLOMAP-mode UKCA) when UKCA itself is not set up (um_ukca_init
// does not yet port the StratTrop set-up): the names ukca_get_tracer_varlist returns, as conv_gr's select case knows them.
// The chemistry tracers (advt) of the 80 StratTrop fields except the steady-state o1d, the lumped-away no2, bro and hcl
// (not tracers), and age_of_air (only with l_ukca_ageair, false in um_ukca_init); with l_ukca_ro2_ntp the RO2 class is not
// a tracer; then the GLOMAP precursors and mode tracers (7-mode set), then passive_o3 (ukca_tracers_mod 330-333).
// The order is not the Fortran's (that comes from the mechanism's species list); convection treats each tracer alone.
std::vector<std::string> g_strattrop_tracers;
}  // namespace

static std::string trim(std::string x) {
  while (!x.empty() && x.back() == ' ') x.pop_back();
  return x;
}

void um_ukca_init_strattrop_tracers(const lfric::NamelistFile& nml) {
  static const std::string* const chem[] = {
      &um_ukca_init_mod::fldname_o3p, &um_ukca_init_mod::fldname_o3, &um_ukca_init_mod::fldname_lumped_n, &um_ukca_init_mod::fldname_n, &um_ukca_init_mod::fldname_no, &um_ukca_init_mod::fldname_no3, &um_ukca_init_mod::fldname_n2o5, &um_ukca_init_mod::fldname_ho2no2, &um_ukca_init_mod::fldname_hono2, &um_ukca_init_mod::fldname_h2o2, &um_ukca_init_mod::fldname_ch4, &um_ukca_init_mod::fldname_co, &um_ukca_init_mod::fldname_hcho, &um_ukca_init_mod::fldname_meoo, &um_ukca_init_mod::fldname_meooh,
      &um_ukca_init_mod::fldname_h, &um_ukca_init_mod::fldname_oh, &um_ukca_init_mod::fldname_ho2, &um_ukca_init_mod::fldname_cl, &um_ukca_init_mod::fldname_cl2o2, &um_ukca_init_mod::fldname_clo, &um_ukca_init_mod::fldname_oclo, &um_ukca_init_mod::fldname_br, &um_ukca_init_mod::fldname_lumped_br, &um_ukca_init_mod::fldname_brcl, &um_ukca_init_mod::fldname_brono2, &um_ukca_init_mod::fldname_n2o, &um_ukca_init_mod::fldname_lumped_cl, &um_ukca_init_mod::fldname_hocl,
      &um_ukca_init_mod::fldname_hbr, &um_ukca_init_mod::fldname_hobr, &um_ukca_init_mod::fldname_clono2, &um_ukca_init_mod::fldname_cfcl3, &um_ukca_init_mod::fldname_cf2cl2, &um_ukca_init_mod::fldname_mebr, &um_ukca_init_mod::fldname_hono, &um_ukca_init_mod::fldname_c2h6, &um_ukca_init_mod::fldname_etoo, &um_ukca_init_mod::fldname_etooh, &um_ukca_init_mod::fldname_mecho, &um_ukca_init_mod::fldname_meco3, &um_ukca_init_mod::fldname_pan, &um_ukca_init_mod::fldname_c3h8,
      &um_ukca_init_mod::fldname_n_proo, &um_ukca_init_mod::fldname_i_proo, &um_ukca_init_mod::fldname_n_prooh, &um_ukca_init_mod::fldname_i_prooh, &um_ukca_init_mod::fldname_etcho, &um_ukca_init_mod::fldname_etco3, &um_ukca_init_mod::fldname_me2co, &um_ukca_init_mod::fldname_mecoch2oo, &um_ukca_init_mod::fldname_mecoch2ooh, &um_ukca_init_mod::fldname_ppan, &um_ukca_init_mod::fldname_meono2,
      &um_ukca_init_mod::fldname_c5h8, &um_ukca_init_mod::fldname_iso2, &um_ukca_init_mod::fldname_isooh, &um_ukca_init_mod::fldname_ison, &um_ukca_init_mod::fldname_macr, &um_ukca_init_mod::fldname_macro2, &um_ukca_init_mod::fldname_macrooh, &um_ukca_init_mod::fldname_mpan, &um_ukca_init_mod::fldname_hacet, &um_ukca_init_mod::fldname_mgly, &um_ukca_init_mod::fldname_nald, &um_ukca_init_mod::fldname_hcooh, &um_ukca_init_mod::fldname_meco3h,
      &um_ukca_init_mod::fldname_meco2h, &um_ukca_init_mod::fldname_h2, &um_ukca_init_mod::fldname_meoh, &um_ukca_init_mod::fldname_msa, &um_ukca_init_mod::fldname_nh3, &um_ukca_init_mod::fldname_cs2, &um_ukca_init_mod::fldname_csul, &um_ukca_init_mod::fldname_h2s, &um_ukca_init_mod::fldname_so3};
  static const std::string* const ro2[] = {&um_ukca_init_mod::fldname_meoo, &um_ukca_init_mod::fldname_etoo, &um_ukca_init_mod::fldname_meco3, &um_ukca_init_mod::fldname_n_proo, &um_ukca_init_mod::fldname_i_proo, &um_ukca_init_mod::fldname_etco3, &um_ukca_init_mod::fldname_mecoch2oo};
  static const std::string* const aero[] = {
      &um_ukca_init_mod::fldname_dms, &um_ukca_init_mod::fldname_so2, &um_ukca_init_mod::fldname_h2so4, &um_ukca_init_mod::fldname_dmso, &um_ukca_init_mod::fldname_monoterpene, &um_ukca_init_mod::fldname_secondary_organic, &um_ukca_init_mod::fldname_n_nuc_sol, &um_ukca_init_mod::fldname_nuc_sol_su, &um_ukca_init_mod::fldname_nuc_sol_om,
      &um_ukca_init_mod::fldname_n_ait_sol, &um_ukca_init_mod::fldname_ait_sol_su, &um_ukca_init_mod::fldname_ait_sol_bc, &um_ukca_init_mod::fldname_ait_sol_om, &um_ukca_init_mod::fldname_n_acc_sol, &um_ukca_init_mod::fldname_acc_sol_su, &um_ukca_init_mod::fldname_acc_sol_bc, &um_ukca_init_mod::fldname_acc_sol_om,
      &um_ukca_init_mod::fldname_acc_sol_ss, &um_ukca_init_mod::fldname_n_cor_sol, &um_ukca_init_mod::fldname_cor_sol_su, &um_ukca_init_mod::fldname_cor_sol_bc, &um_ukca_init_mod::fldname_cor_sol_om, &um_ukca_init_mod::fldname_cor_sol_ss, &um_ukca_init_mod::fldname_n_ait_ins, &um_ukca_init_mod::fldname_ait_ins_bc,
      &um_ukca_init_mod::fldname_ait_ins_om, &um_ukca_init_mod::fldname_n_acc_ins, &um_ukca_init_mod::fldname_acc_ins_du, &um_ukca_init_mod::fldname_n_cor_ins, &um_ukca_init_mod::fldname_cor_ins_du};
  const bool ntp = nml.get_logical("chemistry", "l_ukca_ro2_ntp", false);
  g_strattrop_tracers.clear();
  for (const std::string* n : chem) {
    bool skip = false;
    if (ntp) for (const std::string* r : ro2) skip = skip || r == n;
    if (!skip) g_strattrop_tracers.push_back(trim(*n));
  }
  for (const std::string* n : aero) g_strattrop_tracers.push_back(trim(*n));
  g_strattrop_tracers.push_back(trim(um_ukca_init_mod::fldname_passive_o3));
  // ukca_plume_scav's state (the tracer list; glomap_variables%topmode of the 7-mode set-up = mode_cor_insol)
  auto& s = ukca_plume_scav_state;
  s.nm_spec_active = g_strattrop_tracers;
  s.i_ukca_first = 1;
  s.i_ukca_last = int(s.nm_spec_active.size());
  s.topmode = 7;
  s.tracers_only = true;
}

bool ukca_tracer_names(std::vector<std::string>& names) {
  if (!g_strattrop_tracers.empty()) {
    names = g_strattrop_tracers;
    return true;
  }
  V1<std::string> v;
  int err = 0;
  std::string msg, rtn;
  ukca_get_tracer_varlist(v, err, &msg, &rtn);
  names.clear();
  if (err != 0) return false;
  for (int i = v.lb(); i < v.lb() + v.n; ++i) {
    std::string x = v(i);
    while (!x.empty() && x.back() == ' ') x.pop_back();
    names.push_back(x);
  }
  return true;
}

}  // namespace lfric::physics::uk
