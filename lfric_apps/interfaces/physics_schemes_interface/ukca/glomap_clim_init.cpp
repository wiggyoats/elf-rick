// um_physics_init_mod.f90, the glomap_mode climatology / dust_and_clim / radaer_test branch.
#include "interfaces/physics_schemes_interface/ukca/glomap_clim_init.hpp"

#include <stdexcept>
#include <string>

#include "jules/modules/c_rmol_mod.hpp"
#include "interfaces/socrates_interface/modules/science_chemistry_constants_mod.hpp"
#include "ukca/gen/glomap_clim_mode_setup_interface_mod.hpp"
#include "ukca/gen/ukca_constants_setup_mod.hpp"
#include "ukca/modules/ukca_config_specification_mod.hpp"
#include "science/physics_schemes/um/modules/aerosol_config_mod.hpp"
#include "science/physics_schemes/um/modules/water_constants_mod.hpp"

namespace lfric::physics::uk {

void glomap_clim_init(const lfric::NamelistFile& nml) {
  static bool done = false;
  if (done) return;
  aerosol_config_mod::init(nml);
  namespace ac = aerosol_config_mod;
  if (nml.get_string("section_choice", "aerosol", "none") != "um") return;
  if (ac::glomap_mode != ac::glomap_mode_climatology && ac::glomap_mode != ac::glomap_mode_dust_and_clim &&
      ac::glomap_mode != ac::glomap_mode_radaer_test)
    return;
  // The climatology path never calls ukca_setup/init_ukca_configuration, so the Fortran glomap_config stays
  // zero-initialised static storage: every "fix" logical is .false. (the port's defaults are the ukca_setup ones)
  {
    auto& g = ukca_config_specification_mod::glomap_config;
    g.l_fix_neg_pvol_wat = false;
    g.l_fix_ukca_impscav = false;
    g.l_fix_nacl_density = false;
    g.l_improve_aero_drydep = false;
    g.l_fix_ukca_water_content = false;
    g.l_fix_ukca_activate_pdf = false;
    g.l_fix_ukca_activate_vert_rep = false;
    g.l_bug_repro_tke_index = false;
    g.l_fix_ukca_hygroscopicities = false;
  }
  int error_code = 0;
  double rmol = c_rmol::rmol, rho_water = water_constants_mod::rho_water;
  double avogadro = science_chemistry_constants_mod::avogadro, boltzmann = science_chemistry_constants_mod::boltzmann;
  double rho_so4 = 1769.0;  // density_so4 (science_chemistry_constants_mod)
  ukca_constants_setup(error_code, &rmol, nullptr, &rho_water, nullptr, nullptr, &avogadro, &boltzmann, &rho_so4, nullptr, nullptr);
  if (error_code > 0) throw std::runtime_error("glomap_clim_init: ukca_constants_setup returned " + std::to_string(error_code));
  const int i_ukca_bc_tuned = 1;  // ukca_mode_setup
  glomap_clim_mode_setup_interface(ukca_config_specification_mod::i_sussbcocdu_7mode, ac::l_radaer, i_ukca_bc_tuned,
                                   /*l_fix_nacl_density=*/1, /*l_fix_ukca_hygroscopicities=*/0,
                                   /*l_dust_mp_ageing=*/0);
  done = true;
}

}  // namespace lfric::physics::uk
