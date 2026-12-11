// um_physics_init_mod.f90, the glomap_mode climatology / dust_and_clim / radaer_test branch.
#include "physics/ukca/glomap_clim_init.hpp"

#include <stdexcept>
#include <string>

#include "physics/jules/modules/c_rmol_mod.hpp"
#include "physics/socrates/modules/science_chemistry_constants_mod.hpp"
#include "physics/ukca/gen/glomap_clim_mode_setup_interface_mod.hpp"
#include "physics/ukca/gen/ukca_constants_setup_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/um/modules/aerosol_config_mod.hpp"
#include "physics/um/modules/water_constants_mod.hpp"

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
