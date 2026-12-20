// um_physics_init's bl_scheme_HoC settings of the Mellor-Yamada options (mym_option_mod) and the LFRic configuration
// values the translated HoC code reads (blayer_config_mod, jules_surface_config_mod). Idempotent.
#pragma once

#include <stdexcept>
#include <string>

#include "infrastructure/namelist.hpp"
#include "science/physics_schemes/hoc/modules/blayer_config_mod.hpp"
#include "science/physics_schemes/hoc/modules/jules_surface_config_mod.hpp"
#include "science/physics_schemes/hoc/modules/mym_option_mod.hpp"

namespace lfric::physics::hoc {

inline void init_hoc(const lfric::NamelistFile& nml) {
  namespace mo = mym_option_mod;
  const std::string tke = nml.get_string("blayer", "bdy_tke");
  // (blayer_config_mod's enumerations: only bdy_tke_deardorff and formdrag_dist_drag are compared with)
  blayer_config_mod::bdy_tke = tke == "deardorff" ? blayer_config_mod::bdy_tke_deardorff : 0;
  blayer_config_mod::shcu_buoy = nml.get_logical("blayer", "shcu_buoy");
  jules_surface_config_mod::formdrag =
      nml.get_string("jules_surface", "formdrag") == "dist_drag" ? jules_surface_config_mod::formdrag_dist_drag : 0;
  if (nml.get_string("blayer", "bl_scheme") != "HoC") return;
  if (tke == "my3") mo::bdy_tke = mo::mymodel3;
  else if (tke == "my25") mo::bdy_tke = mo::mymodel25;
  else if (tke == "deardorff") mo::bdy_tke = mo::deardorff;
  else throw std::runtime_error("hoc: bdy_tke " + tke + " unknown");
  const int bl_levels = nml.get_int("blayer", "bl_levels");
  const int tl = nml.get_int("blayer", "tke_levels");
  mo::tke_levels = (tl < 0 || tl > bl_levels) ? bl_levels : tl;
  mo::l_local_above_tkelvs = nml.get_logical("blayer", "local_above_tkelvs");
  if (nml.get_logical("io", "checkpoint_read", false)) mo::l_my_initialize = false;
  else if (nml.get_string("initialization", "init_option") == "checkpoint_dump")
    mo::l_my_initialize = nml.get_logical("blayer", "my_force_initialise");
  else mo::l_my_initialize = true;
  mo::my_ini_dbdz_min = nml.get_real("blayer", "my_ini_dbdz_min");
  mo::l_my_condense = nml.get_logical("blayer", "my_condense");
  mo::l_shcu_buoy = nml.get_logical("blayer", "shcu_buoy");
  const std::string pd = nml.get_string("blayer", "my_lowest_pd_surf");
  if (pd == "off") mo::my_lowest_pd_surf = 0;  // no_pd_surf
  else if (pd == "businger") mo::my_lowest_pd_surf = mo::businger;
  else if (pd == "bh91") mo::my_lowest_pd_surf = mo::bh1991;
  else throw std::runtime_error("hoc: my_lowest_pd_surf " + pd + " unknown");
  if (tke == "my3") {
    mo::l_my_prod_adj = nml.get_logical("blayer", "my_prod_adj");
    const std::string sv = nml.get_string("blayer", "my_simeq_solver");
    if (sv == "bicgstab") mo::simeq_solver = mo::bicgstab;
    else if (sv == "gauss") mo::simeq_solver = mo::gauss;
    else throw std::runtime_error("hoc: my_simeq_solver " + sv + " unknown");
  }
  mo::my_z_limit_elb = 1.0e10;
  // the Smagorinsky blending (blending_hoc)
  mo::l_3dtke = false;
  mo::l_use_l_sq = false;
  if (nml.get_logical("mixing", "smagorinsky", false) && nml.get_string("blayer", "blending_hoc") == "3dte_mk1") {
    mo::l_3dtke = true;
    mo::l_use_l_sq = nml.get_logical("blayer", "use_l_sq");
  }
  mo::l_leonard_tke = nml.get_logical("mixing", "leonard_tke", false);
}

}  // namespace lfric::physics::hoc
