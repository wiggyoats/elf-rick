// um_ukca_init_mod.f90 um_ukca_init, the dust_and_clim branch (the rest of the routine sets up full UKCA
// chemistry, not ported). um_physics_init's GLOMAP climatology set-up comes first, as in the model.
#include "physics/ukca/um_ukca_init.hpp"

#include <stdexcept>
#include <string>

#include "physics/ukca/gen/um_ukca_init_mod.hpp"
#include "physics/ukca/glomap_clim_init.hpp"
#include "physics/ukca/modules/ukca_nmspec_mod.hpp"
#include "physics/ukca/modules/um_ukca_init_mod.hpp"
#include "physics/um/modules/aerosol_config_mod.hpp"
#include "physics/um/modules/cv_run_mod.hpp"
#include "physics/um/modules/mphys_diags_mod.hpp"
#include "physics/um/modules/nlsizes_namelist_mod.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"
#include "physics/um/modules/ukca_option_mod.hpp"
#include "physics/um/ukca_scavenging_mod.hpp"

namespace lfric::physics::uk {

void um_ukca_init_dust_only(const lfric::NamelistFile& nml, int ncells_ukca, double timestep) {
  static bool done = false;
  if (done) return;
  namespace ac = aerosol_config_mod;
  ac::init(nml);
  if (nml.get_string("section_choice", "aerosol", "none") != "um" || ac::glomap_mode != ac::glomap_mode_dust_and_clim)
    throw std::runtime_error("um_ukca_init: only aerosol = um with glomap_mode dust_and_clim is ported");
  // um_physics_init, before um_ukca_init
  planet_constants_mod::init(nml);
  glomap_clim_init(nml);
  ukca_option_mod::init(nml);
  mphys_diags_mod::init(nml);
  cv_run_mod::init(nml);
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
  aerosol_ukca_dust_only_init(ncells_ukca, nlsizes_namelist_mod::rows, nlsizes_namelist_mod::model_levels,
                              nlsizes_namelist_mod::bl_levels, timestep, cv_run_mod::l_param_conv);
  // convection's plume scavenging (physics/um/ukca_scavenging_mod) holds its own copy of the tracer list
  const auto& s = ukca_plume_scav_state;
  const auto& nm = ukca_nmspec_mod::nm_spec_active;
  bool same = nm.size() == int(s.nm_spec_active.size());
  for (int i = 1; same && i <= nm.size(); ++i)
    same = fstreq(nm(i), s.nm_spec_active[std::size_t(i - 1)]);
  if (!same) throw std::runtime_error("um_ukca_init: UKCA tracers differ from convection's plume-scavenging list");
  done = true;
}

}  // namespace lfric::physics::uk
