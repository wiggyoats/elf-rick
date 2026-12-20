// def_ss_prop (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_dimen.hpp"

namespace lfric::physics {

struct str_ss_prop {
  Fal<double, 2> k_grey_tot_clr;
  Fal<double, 2> k_ext_scat_clr;
  Fal<double, 3> phase_fnc_clr;
  Fal<double, 2> forward_scatter_clr;
  Fal<double, 2> forward_scatter_clr_csr;
  Fal<double, 3> phase_fnc_solar_clr;
  Fal<double, 2> forward_solar_clr;
  Fal<double, 2> tau_clr;
  Fal<double, 2> tau_clr_dir;
  Fal<double, 2> omega_clr;
  Fal<double, 3> k_grey_tot;
  Fal<double, 3> k_ext_scat;
  Fal<double, 4> phase_fnc;
  Fal<double, 3> forward_scatter;
  Fal<double, 3> forward_scatter_csr;
  Fal<double, 4> phase_fnc_solar;
  Fal<double, 3> forward_solar;
  Fal<double, 3> tau;
  Fal<double, 3> tau_dir;
  Fal<double, 3> omega;
  Fal<double, 3> k_ext_tot_cloud_comp;
  Fal<double, 3> k_ext_scat_cloud_comp;
  Fal<double, 4> phase_fnc_cloud_comp;
  Fal<double, 3> forward_scatter_cloud_comp;
  Fal<double, 4> phase_fnc_solar_cloud_comp;
  Fal<double, 3> forward_solar_cloud_comp;
  Fal<double, 3> phase_fnc_no_cloud;
  Fal<double, 2> forward_scatter_no_cloud;
};

void allocate_ss_prop(str_ss_prop& ss_prop, strdim& dimen);
void deallocate_ss_prop(str_ss_prop& ss_prop);

}  // namespace lfric::physics
