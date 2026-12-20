// um_ukca_init_mod.f90 um_ukca_init: the dust_and_clim branch (aerosol_ukca_dust_only_init) and the full UKCA
// branch (glomap_mode ukca, or a chemistry scheme: ukca_init, translated as um_ukca_init_ukca_init).
// um_physics_init's GLOMAP climatology set-up comes first, as in the model.
#include "interfaces/physics_schemes_interface/ukca/um_ukca_init.hpp"

#include <cctype>
#include <stdexcept>
#include <vector>
#include <string>

#include "interfaces/physics_schemes_interface/ukca/gen/um_ukca_init_mod.hpp"
#include "ukca/gen/ukca_tracers_mod.hpp"
#include "interfaces/physics_schemes_interface/ukca/modules/chemistry_config_mod.hpp"
#include "interfaces/physics_schemes_interface/ukca/modules/section_choice_config_mod.hpp"
#include "interfaces/jules_interface/modules/jules_control_init_mod.hpp"
#include "jules/modules/jules_sea_seaice_mod.hpp"
#include "jules/modules/jules_snow_mod.hpp"
#include "jules/modules/jules_surface_mod.hpp"
#include "jules/modules/jules_urban_mod.hpp"
#include "jules/modules/jules_vegetation_mod.hpp"
#include "jules/modules/nvegparm_mod.hpp"
#include "jules/modules/pftparm_mod.hpp"
#include "jules/modules/jules_surface_types_mod.hpp"
#include "interfaces/physics_schemes_interface/ukca/glomap_clim_init.hpp"
#include "interfaces/physics_schemes_interface/ukca/modules/ukca_nmspec_mod.hpp"
#include "interfaces/physics_schemes_interface/ukca/modules/um_ukca_init_mod.hpp"
#include "science/physics_schemes/um/modules/aerosol_config_mod.hpp"
#include "science/physics_schemes/um/modules/cloud_config_mod.hpp"
#include "science/physics_schemes/um/modules/extrusion_config_mod.hpp"
#include "science/physics_schemes/um/modules/cv_run_mod.hpp"
#include "science/physics_schemes/um/modules/microphysics_config_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_diags_mod.hpp"
#include "science/physics_schemes/um/modules/nlsizes_namelist_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/ukca_option_mod.hpp"
#include "science/physics_schemes/um/ukca_scavenging_mod.hpp"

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
  // photolysis and top boundary options (StratTrop)
  if (nml.raw(g, "photol_scheme")) {
    const std::string k = low(nml.get_string(g, "photol_scheme", ""));
    if (k == "off") cc::photol_scheme = cc::photol_scheme_off;
    else if (k == "fastjx") cc::photol_scheme = cc::photol_scheme_fastjx;
    else if (k == "prescribed") cc::photol_scheme = cc::photol_scheme_prescribed;
    else throw std::runtime_error("um_ukca_init: unknown photol_scheme " + k);
  }
  if (nml.raw(g, "top_bdy_opt")) {
    const std::string k = low(nml.get_string(g, "top_bdy_opt", ""));
    if (k == "no_overwrt") cc::top_bdy_opt = cc::top_bdy_opt_no_overwrt;
    else if (k == "overwrt_top_two_lev") cc::top_bdy_opt = cc::top_bdy_opt_overwrt_top_two_lev;
    else if (k == "overwrt_only_top_lev") cc::top_bdy_opt = cc::top_bdy_opt_overwrt_only_top_lev;
    else if (k == "overwrt_co_no_o3_top") cc::top_bdy_opt = cc::top_bdy_opt_overwrt_co_no_o3_top;
    else if (k == "overwrt_co_no_o3_h2o_top") cc::top_bdy_opt = cc::top_bdy_opt_overwrt_co_no_o3_h2o_top;
    else throw std::runtime_error("um_ukca_init: unknown top_bdy_opt " + k);
  }
  if (nml.raw(g, "chem_timestep")) cc::chem_timestep = nml.get_int(g, "chem_timestep");
  if (nml.raw(g, "fastjx_mode")) cc::fastjx_mode = nml.get_int(g, "fastjx_mode");
  if (nml.raw(g, "fastjx_numwavel")) cc::fastjx_numwavel = nml.get_int(g, "fastjx_numwavel");
  if (nml.raw(g, "fastjx_prescutoff")) cc::fastjx_prescutoff = nml.get_real(g, "fastjx_prescutoff");
  if (nml.raw(g, "fjx_solcyc_type")) cc::fjx_solcyc_type = nml.get_int(g, "fjx_solcyc_type");
  if (nml.raw(g, "fjx_solcyc_months")) cc::fjx_solcyc_months = nml.get_int(g, "fjx_solcyc_months");
  if (nml.raw(g, "fastjx_dir")) cc::fastjx_dir = nml.get_string(g, "fastjx_dir", "");
  if (nml.raw(g, "fjx_spec_file")) cc::fjx_spec_file = nml.get_string(g, "fjx_spec_file", "");
  if (nml.raw(g, "fjx_scat_file")) cc::fjx_scat_file = nml.get_string(g, "fjx_scat_file", "");
  if (nml.raw(g, "fjx_solar_file")) cc::fjx_solar_file = nml.get_string(g, "fjx_solar_file", "");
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
  extrusion_config_mod::number_of_layers = nml.get_int("extrusion", "number_of_layers");
  cloud_config_mod::init_scheme(nml);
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
  // n_solcyc_ts: the namelist's fjx_solcyc_months when a solar cycle is asked for, otherwise 1 (for the allocations)
  um_ukca_init_mod::n_solcyc_ts =
      (chemistry_config_mod::fjx_solcyc_type > 0 && chemistry_config_mod::fjx_solcyc_months > 0) ? chemistry_config_mod::fjx_solcyc_months : 1;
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

bool ukca_tracer_names(std::vector<std::string>& names) {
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
