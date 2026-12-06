// def_cld (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/def_cld.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_dimen.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

// deallocate_cld_mcica (def_cld.f90 lines 311-324)
void deallocate_cld_mcica(strcld& cld) {
  if (cld.subcol_reorder.allocated()) cld.subcol_reorder.deallocate();
  if (cld.first_subcol_k.allocated()) cld.first_subcol_k.deallocate();
  if (cld.subcol_k.allocated()) cld.subcol_k.deallocate();
  if (cld.n_subcol_cld.allocated()) cld.n_subcol_cld.deallocate();
  if (cld.frac_cloudy.allocated()) cld.frac_cloudy.deallocate();
  if (cld.c_sub.allocated()) cld.c_sub.deallocate();
}

// deallocate_cld_prsc (def_cld.f90 lines 294-309)
void deallocate_cld_prsc(strcld& cld) {
  if (cld.ice_phase_fnc_prsc.allocated()) cld.ice_phase_fnc_prsc.deallocate();
  if (cld.ice_scattering_prsc.allocated()) cld.ice_scattering_prsc.deallocate();
  if (cld.ice_absorption_prsc.allocated()) cld.ice_absorption_prsc.deallocate();
  if (cld.ice_pressure_prsc.allocated()) cld.ice_pressure_prsc.deallocate();
  if (cld.drop_phase_fnc_prsc.allocated()) cld.drop_phase_fnc_prsc.deallocate();
  if (cld.drop_scattering_prsc.allocated()) cld.drop_scattering_prsc.deallocate();
  if (cld.drop_absorption_prsc.allocated()) cld.drop_absorption_prsc.deallocate();
  if (cld.drop_pressure_prsc.allocated()) cld.drop_pressure_prsc.deallocate();
}

// deallocate_cld (def_cld.f90 lines 272-292)
void deallocate_cld(strcld& cld) {
  if (cld.condensed_rel_var_dens.allocated()) cld.condensed_rel_var_dens.deallocate();
  if (cld.c_ratio.allocated()) cld.c_ratio.deallocate();
  if (cld.c_cloud.allocated()) cld.c_cloud.deallocate();
  if (cld.condensed_param_list.allocated()) cld.condensed_param_list.deallocate();
  if (cld.condensed_dim_char.allocated()) cld.condensed_dim_char.deallocate();
  if (cld.condensed_mix_ratio.allocated()) cld.condensed_mix_ratio.deallocate();
  if (cld.frac_cloud.allocated()) cld.frac_cloud.deallocate();
  if (cld.w_cloud.allocated()) cld.w_cloud.deallocate();
  if (cld.condensed_n_phf.allocated()) cld.condensed_n_phf.deallocate();
  if (cld.i_condensed_param.allocated()) cld.i_condensed_param.deallocate();
  if (cld.i_cloud_type.allocated()) cld.i_cloud_type.deallocate();
  if (cld.type_condensed.allocated()) cld.type_condensed.deallocate();
}

// allocate_cld (def_cld.f90 lines 121-181)
void allocate_cld(strcld& cld, strdim& dimen, strspecdata& sp) {
  if ((!cld.type_condensed.allocated())) cld.type_condensed.allocate(1, dimen.nd_cloud_component);
  if ((!cld.i_cloud_type.allocated())) cld.i_cloud_type.allocate(1, dimen.nd_cloud_component);
  if ((!cld.i_condensed_param.allocated())) cld.i_condensed_param.allocate(1, dimen.nd_cloud_component);
  if ((!cld.condensed_n_phf.allocated())) cld.condensed_n_phf.allocate(1, dimen.nd_cloud_component);
  if ((!cld.w_cloud.allocated())) cld.w_cloud.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer);
  if ((!cld.frac_cloud.allocated())) cld.frac_cloud.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer, 1, dimen.nd_cloud_type);
  if ((!cld.condensed_mix_ratio.allocated())) cld.condensed_mix_ratio.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer, 1, dimen.nd_cloud_component);
  if ((!cld.condensed_dim_char.allocated())) cld.condensed_dim_char.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer, 1, dimen.nd_cloud_component);
  if ((!cld.condensed_param_list.allocated())) cld.condensed_param_list.allocate(1, sp.dim.nd_cloud_parameter, 1, dimen.nd_cloud_component, 1, sp.dim.nd_band);
  if ((!cld.c_cloud.allocated())) cld.c_cloud.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer);
  if ((!cld.c_ratio.allocated())) cld.c_ratio.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer);
  if ((!cld.condensed_rel_var_dens.allocated())) cld.condensed_rel_var_dens.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer, 1, dimen.nd_cloud_component);
}

// allocate_cld_prsc (def_cld.f90 lines 183-234)
void allocate_cld_prsc(strcld& cld, strdim& dimen, strspecdata& sp) {
  if ((!cld.drop_pressure_prsc.allocated())) cld.drop_pressure_prsc.allocate(1, dimen.nd_profile_cloud_prsc, 1, dimen.nd_opt_level_cloud_prsc);
  if ((!cld.drop_absorption_prsc.allocated())) cld.drop_absorption_prsc.allocate(1, dimen.nd_profile_cloud_prsc, 1, dimen.nd_opt_level_cloud_prsc, 1, sp.dim.nd_band);
  if ((!cld.drop_scattering_prsc.allocated())) cld.drop_scattering_prsc.allocate(1, dimen.nd_profile_cloud_prsc, 1, dimen.nd_opt_level_cloud_prsc, 1, sp.dim.nd_band);
  if ((!cld.drop_phase_fnc_prsc.allocated())) cld.drop_phase_fnc_prsc.allocate(1, dimen.nd_profile_cloud_prsc, 1, dimen.nd_opt_level_cloud_prsc, 1, dimen.nd_phf_term_cloud_prsc, 1, sp.dim.nd_band);
  if ((!cld.ice_pressure_prsc.allocated())) cld.ice_pressure_prsc.allocate(1, dimen.nd_profile_cloud_prsc, 1, dimen.nd_opt_level_cloud_prsc);
  if ((!cld.ice_absorption_prsc.allocated())) cld.ice_absorption_prsc.allocate(1, dimen.nd_profile_cloud_prsc, 1, dimen.nd_opt_level_cloud_prsc, 1, sp.dim.nd_band);
  if ((!cld.ice_scattering_prsc.allocated())) cld.ice_scattering_prsc.allocate(1, dimen.nd_profile_cloud_prsc, 1, dimen.nd_opt_level_cloud_prsc, 1, sp.dim.nd_band);
  if ((!cld.ice_phase_fnc_prsc.allocated())) cld.ice_phase_fnc_prsc.allocate(1, dimen.nd_profile_cloud_prsc, 1, dimen.nd_opt_level_cloud_prsc, 1, dimen.nd_phf_term_cloud_prsc, 1, sp.dim.nd_band);
}

// allocate_cld_mcica (def_cld.f90 lines 236-270)
void allocate_cld_mcica(strcld& cld, strdim& dimen, strspecdata& sp) {
  if ((!cld.c_sub.allocated())) cld.c_sub.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer, 1, dimen.nd_subcol_gen, 1, cld.n_cloud_type);
  if ((!cld.frac_cloudy.allocated())) cld.frac_cloudy.allocate(1, dimen.nd_profile);
  if ((!cld.n_subcol_cld.allocated())) cld.n_subcol_cld.allocate(1, dimen.nd_profile);
  if ((!cld.subcol_k.allocated())) cld.subcol_k.allocate(1, sp.dim.nd_band, 1, sp.dim.nd_k_term);
  if ((!cld.first_subcol_k.allocated())) cld.first_subcol_k.allocate(1, sp.dim.nd_band, 1, (sp.dim.nd_k_term + 1));
  if ((!cld.subcol_reorder.allocated())) cld.subcol_reorder.allocate(1, dimen.nd_subcol_req);
}

}  // namespace lfric::physics
