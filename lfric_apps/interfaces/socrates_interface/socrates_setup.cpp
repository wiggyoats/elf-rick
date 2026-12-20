#include "interfaces/socrates_interface/socrates_setup.hpp"

#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <string>

#include "interfaces/jules_interface/modules/jules_control_init_mod.hpp"
#include "interfaces/socrates_interface/modules/aerosol_config_mod_soc.hpp"
#include "interfaces/socrates_interface/modules/gas_calc_all_soc.hpp"
#include "science/physics_schemes/um/modules/gas_calc_all_mod.hpp"
#include "interfaces/socrates_interface/modules/radiation_config_mod_all.hpp"
#include "interfaces/socrates_interface/modules/radiative_gases_config_mod.hpp"
#include "interfaces/socrates_interface/modules/socrates_init_mod.hpp"
#include "interfaces/socrates_interface/modules/tuning_segments_mod_soc.hpp"
#include "interfaces/socrates_interface/modules/um_physics_init_mod.hpp"
#include "interfaces/socrates_interface/socrates_init_mod.hpp"
#include "science/physics_schemes/um/modules/cosp_config_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"

namespace lfric::physics::socrates_setup {

namespace {
std::string initialised_for;

std::string resolve(const std::filesystem::path& dir, const std::string& f) {
  std::filesystem::path p(f);
  return p.is_absolute() ? f : (dir / p).string();
}
}  // namespace

void init(const lfric::NamelistFile& nml, int ncells) {
  const std::string key = nml.path() + "#" + std::to_string(ncells);
  if (initialised_for == key) return;
  namespace rc = radiation_config_mod_all;
  planet_constants_mod::init(nml);
  planet_constants_mod::init_radius(nml);
  rc::init(nml);
  radiative_gases_config_mod::init(nml);
  cosp_config_mod::init(nml);
  jules_control_init_mod::init(nml);
  tuning_segments_mod_soc::init(nml, ncells);
  // the spectral files are named relative to the case directory (the working directory of the Fortran run)
  const std::filesystem::path dir = std::filesystem::path(nml.path()).parent_path();
  rc::spectral_file_sw = resolve(dir, rc::spectral_file_sw);
  rc::spectral_file_lw = resolve(dir, rc::spectral_file_lw);
  rc::mcica_data_file = resolve(dir, rc::mcica_data_file);
  if (rc::l_inc_radstep) {
    rc::spectral_file_swinc = resolve(dir, rc::spectral_file_swinc);
    rc::spectral_file_lwinc = resolve(dir, rc::spectral_file_lwinc);
  }
  socrates_init();
  um_physics_init_mod::init(nml, socrates_init_mod::n_sw_band, socrates_init_mod::n_lw_band);
  // calendar origin for the time-varying gases
  {
    const std::string o = nml.get_string("time", "calendar_origin");
    int y = 0, mo = 0, d = 0;
    if (std::sscanf(o.c_str(), "%d-%d-%d", &y, &mo, &d) != 3) throw std::runtime_error("socrates_setup: calendar_origin " + o);
    gas_calc_all_soc::origin_y = y;
    gas_calc_all_soc::origin_m = mo;
    gas_calc_all_soc::origin_d = d;
  }
  initialised_for = key;
}

void gas_now(const lfric::NamelistFile&, double model_seconds) {
  gas_calc_all_soc::gas_calc_all(model_seconds);
  // the UM's co2_mix_ratio_now (jules_exp, jules_imp) is the same module variable of the Fortran's gas_calc_all_mod
  if (radiative_gases_config_mod::co2_rad_opt == radiative_gases_config_mod::co2_rad_opt_time_varying)
    gas_calc_all_mod::co2_mix_ratio_now = gas_calc_all_soc::co2_mix_ratio_now;
}

}  // namespace lfric::physics::socrates_setup
