// def_ss_prop (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/def_ss_prop.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_dimen.hpp"

namespace lfric::physics {

// allocate_ss_prop (def_ss_prop.f90 lines 120-212)
void allocate_ss_prop(str_ss_prop& ss_prop, strdim& dimen) {
  ss_prop.k_grey_tot_clr.allocate(1, dimen.nd_profile, 1, dimen.nd_layer_clr);
  ss_prop.k_ext_scat_clr.allocate(1, dimen.nd_profile, 1, dimen.nd_layer_clr);
  ss_prop.phase_fnc_clr.allocate(1, dimen.nd_profile, 1, dimen.nd_layer_clr, 1, dimen.nd_max_order);
  ss_prop.forward_scatter_clr.allocate(1, dimen.nd_profile, 1, dimen.nd_layer_clr);
  ss_prop.forward_scatter_clr_csr.allocate(1, dimen.nd_profile, 1, dimen.nd_layer_clr);
  ss_prop.phase_fnc_solar_clr.allocate(1, dimen.nd_radiance_profile, 1, dimen.nd_layer_clr, 1, dimen.nd_direction);
  ss_prop.forward_solar_clr.allocate(1, dimen.nd_radiance_profile, 1, dimen.nd_layer_clr);
  ss_prop.tau_clr.allocate(1, dimen.nd_profile, 1, dimen.nd_layer_clr);
  ss_prop.tau_clr_dir.allocate(1, dimen.nd_profile, 1, dimen.nd_layer_clr);
  ss_prop.omega_clr.allocate(1, dimen.nd_profile, 1, dimen.nd_layer_clr);
  ss_prop.k_grey_tot.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer, 0, dimen.nd_cloud_type);
  ss_prop.k_ext_scat.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer, 0, dimen.nd_cloud_type);
  ss_prop.phase_fnc.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer, 1, dimen.nd_max_order, 0, dimen.nd_cloud_type);
  ss_prop.forward_scatter.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer, 0, dimen.nd_cloud_type);
  ss_prop.forward_scatter_csr.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer, 0, dimen.nd_cloud_type);
  ss_prop.phase_fnc_solar.allocate(1, dimen.nd_radiance_profile, dimen.id_cloud_top, dimen.nd_layer, 1, dimen.nd_direction, 0, dimen.nd_cloud_type);
  ss_prop.forward_solar.allocate(1, dimen.nd_radiance_profile, dimen.id_cloud_top, dimen.nd_layer, 0, dimen.nd_cloud_type);
  ss_prop.tau.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer, 0, dimen.nd_cloud_type);
  ss_prop.tau_dir.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer, 0, dimen.nd_cloud_type);
  ss_prop.omega.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer, 0, dimen.nd_cloud_type);
  ss_prop.k_ext_tot_cloud_comp.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer, 0, dimen.nd_cloud_component);
  ss_prop.k_ext_scat_cloud_comp.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer, 0, dimen.nd_cloud_component);
  ss_prop.phase_fnc_cloud_comp.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer, 1, dimen.nd_max_order, 0, dimen.nd_cloud_component);
  ss_prop.forward_scatter_cloud_comp.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer, 0, dimen.nd_cloud_component);
  ss_prop.phase_fnc_solar_cloud_comp.allocate(1, dimen.nd_radiance_profile, dimen.id_cloud_top, dimen.nd_layer, 1, dimen.nd_direction, 0, dimen.nd_cloud_component);
  ss_prop.forward_solar_cloud_comp.allocate(1, dimen.nd_radiance_profile, dimen.id_cloud_top, dimen.nd_layer, 0, dimen.nd_cloud_component);
  ss_prop.phase_fnc_no_cloud.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer, 1, dimen.nd_max_order);
  ss_prop.forward_scatter_no_cloud.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer);
}

// deallocate_ss_prop (def_ss_prop.f90 lines 214-253)
void deallocate_ss_prop(str_ss_prop& ss_prop) {
  ss_prop.forward_scatter_no_cloud.deallocate();
  ss_prop.phase_fnc_no_cloud.deallocate();
  ss_prop.forward_solar_cloud_comp.deallocate();
  ss_prop.phase_fnc_solar_cloud_comp.deallocate();
  ss_prop.forward_scatter_cloud_comp.deallocate();
  ss_prop.phase_fnc_cloud_comp.deallocate();
  ss_prop.k_ext_scat_cloud_comp.deallocate();
  ss_prop.k_ext_tot_cloud_comp.deallocate();
  ss_prop.omega.deallocate();
  ss_prop.tau.deallocate();
  ss_prop.tau_dir.deallocate();
  ss_prop.forward_solar.deallocate();
  ss_prop.phase_fnc_solar.deallocate();
  ss_prop.forward_scatter.deallocate();
  ss_prop.forward_scatter_csr.deallocate();
  ss_prop.phase_fnc.deallocate();
  ss_prop.k_ext_scat.deallocate();
  ss_prop.k_grey_tot.deallocate();
  ss_prop.omega_clr.deallocate();
  ss_prop.tau_clr.deallocate();
  ss_prop.tau_clr_dir.deallocate();
  ss_prop.forward_solar_clr.deallocate();
  ss_prop.phase_fnc_solar_clr.deallocate();
  ss_prop.forward_scatter_clr.deallocate();
  ss_prop.forward_scatter_clr_csr.deallocate();
  ss_prop.phase_fnc_clr.deallocate();
  ss_prop.k_ext_scat_clr.deallocate();
  ss_prop.k_grey_tot_clr.deallocate();
}

}  // namespace lfric::physics
