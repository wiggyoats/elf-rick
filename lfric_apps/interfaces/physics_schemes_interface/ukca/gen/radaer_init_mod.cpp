// radaer_init_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "interfaces/physics_schemes_interface/ukca/gen/radaer_init_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "ukca/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/aerosol_config_mod.hpp"
#include "ukca/modules/ukca_config_specification_mod.hpp"
#include "ukca/modules/ukca_mode_setup.hpp"
#include "ukca/gen/ukca_radaer_lfric_init_mod.hpp"

namespace lfric::physics::uk {

// um_radaer_init (radaer_init_mod.f90 lines 43-129)
void um_radaer_init() {
  using aerosol_config_mod::glomap_mode;
  using aerosol_config_mod::glomap_mode_climatology;
  using aerosol_config_mod::glomap_mode_dust_and_clim;
  using aerosol_config_mod::glomap_mode_radaer_test;
  using aerosol_config_mod::glomap_mode_ukca;
  using aerosol_config_mod::mode_setup;
  using aerosol_config_mod::mode_setup_subcocssdu_7mode;
  using aerosol_config_mod::mode_setup_duonly_2mode;
  using aerosol_config_mod::l_dust_mp_ageing;
  using aerosol_config_mod::l_ukca_radaer_sustrat;
  const auto& ukca_i_sussbcocdu_7mode = ukca_config_specification_mod::i_sussbcocdu_7mode;
  const auto& ukca_i_du_2mode = ukca_config_specification_mod::i_du_2mode;
  const auto& ukca_i_ukca_bc_tuned = ukca_mode_setup::i_ukca_bc_tuned;
  [[maybe_unused]] int i_mode_setup_radaer_local = uninit_value<int>();
  [[maybe_unused]] int i_ukca_tune_bc_local = uninit_value<int>();
  [[maybe_unused]] lg l_dust_mp_ageing_local = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_ukca_radaer_sustrat_local = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  if ((glomap_mode == glomap_mode_climatology)) {
    i_mode_setup_radaer_local = ukca_i_sussbcocdu_7mode;
    i_ukca_tune_bc_local = ukca_mode_setup::i_ukca_tune_bc_off;
    l_dust_mp_ageing_local = 0;
    l_ukca_radaer_sustrat_local = 1;
    ukca_radaer_lfric_init(i_mode_setup_radaer_local, i_ukca_tune_bc_local, l_dust_mp_ageing_local, l_ukca_radaer_sustrat_local);
  } else if ((((glomap_mode == glomap_mode_dust_and_clim)) || ((glomap_mode == glomap_mode_radaer_test)))) {
    i_mode_setup_radaer_local = ukca_i_sussbcocdu_7mode;
    i_ukca_tune_bc_local = ukca_mode_setup::i_ukca_tune_bc_off;
    l_dust_mp_ageing_local = 0;
    l_ukca_radaer_sustrat_local = 1;
    ukca_radaer_lfric_init(i_mode_setup_radaer_local, i_ukca_tune_bc_local, l_dust_mp_ageing_local, l_ukca_radaer_sustrat_local);
  } else if ((glomap_mode == glomap_mode_ukca)) {
    { const auto _c1 = mode_setup;
    if (_c1 == mode_setup_subcocssdu_7mode) {
      i_mode_setup_radaer_local = ukca_i_sussbcocdu_7mode;
    }
    else if (_c1 == mode_setup_duonly_2mode) {
      i_mode_setup_radaer_local = ukca_i_du_2mode;
    }
    else {
    }
    }
    i_ukca_tune_bc_local = ukca_i_ukca_bc_tuned;
    l_dust_mp_ageing_local = l_dust_mp_ageing;
    l_ukca_radaer_sustrat_local = l_ukca_radaer_sustrat;
    ukca_radaer_lfric_init(i_mode_setup_radaer_local, i_ukca_tune_bc_local, l_dust_mp_ageing_local, l_ukca_radaer_sustrat_local);
  }
}

}  // namespace lfric::physics::uk
