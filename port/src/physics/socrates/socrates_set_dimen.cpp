// socrates_set_dimen (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/socrates_set_dimen.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/def_mcica.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/modules/errormessagelength_mod.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_dimen.hpp"
#include "physics/socrates/def_mcica.hpp"

namespace lfric::physics {

// set_dimen (socrates_set_dimen.f90 lines 26-265)
void set_dimen(strdim& dimen, strctrl& control, int n_profile, int n_layer, strmcica* mcica_data_p, int* n_channel_p, int* n_tile_p, int* n_cloud_layer_p, int* n_aer_mode_p, int* n_subcol_gen_p, int* n_direction_p, int* n_viewing_level_p, int* n_brdf_basis_fnc_p, int* n_brdf_trunc_p, int* n_profile_aerosol_prsc_p, int* n_profile_cloud_prsc_p, int* n_opt_level_aerosol_prsc_p, int* n_opt_level_cloud_prsc_p) {
  using def_mcica::ip_mcica_full_sampling;
  using def_mcica::ip_mcica_single_sampling;
  using def_mcica::ip_mcica_optimal_sampling;
  using rad_pcf::ip_cloud_homogen;
  using rad_pcf::ip_cloud_ice_water;
  using rad_pcf::ip_cloud_conv_strat;
  using rad_pcf::ip_cloud_csiw;
  using rad_pcf::ip_cloud_combine_homogen;
  using rad_pcf::ip_cloud_combine_ice_water;
  using rad_pcf::ip_cloud_split_homogen;
  using rad_pcf::ip_cloud_split_ice_water;
  using rad_pcf::ip_cloud_column_max;
  using rad_pcf::ip_solver_mix_app_scat;
  using rad_pcf::ip_solver_mix_direct;
  using rad_pcf::ip_solver_mix_direct_hogan;
  using rad_pcf::ip_solver_triple_app_scat;
  using rad_pcf::ip_solver_triple;
  using rad_pcf::ip_solver_triple_hogan;
  using rad_pcf::ip_two_stream;
  using rad_pcf::ip_spherical_harmonic;
  using rad_pcf::i_normal;
  using errormessagelength_mod::errormessagelength;
  const std::string routinename = "SET_DIMEN";
  static int ierr = i_normal;
  std::string cmessage(errormessagelength, ' ');
  dimen.nd_profile = n_profile;
  dimen.nd_layer = n_layer;
  if ((n_channel_p != nullptr)) {
    throw std::runtime_error("set_dimen: lines 80-80 not ported (not run in the reference cases)");
  } else {
    dimen.nd_channel = 1;
  }
  { const auto _c1 = control.i_cloud_representation;
  if (_c1 == ip_cloud_homogen || _c1 == ip_cloud_ice_water || _c1 == ip_cloud_combine_homogen || _c1 == ip_cloud_combine_ice_water) {
    throw std::runtime_error("set_dimen: lines 90-91 not ported (not run in the reference cases)");
  }
  else if (_c1 == ip_cloud_conv_strat || _c1 == ip_cloud_csiw || _c1 == ip_cloud_split_homogen || _c1 == ip_cloud_split_ice_water) {
    throw std::runtime_error("set_dimen: lines 94-95 not ported (not run in the reference cases)");
  }
  else {
    dimen.nd_cloud_type = 1;
    dimen.nd_cloud_component = 1;
  }
  }
  { const auto _c2 = control.i_cloud;
  if (_c2 == ip_cloud_column_max) {
    throw std::runtime_error("set_dimen: lines 102-106 not ported (not run in the reference cases)");
  }
  else {
    dimen.nd_column = 1;
  }
  }
  if ((mcica_data_p != nullptr)) {
    if ((n_subcol_gen_p != nullptr)) {
      throw std::runtime_error("set_dimen: lines 112-112 not ported (not run in the reference cases)");
    } else {
      dimen.nd_subcol_gen = (*mcica_data_p).n_subcol_gen;
    }
    { const auto _c3 = control.i_mcica_sampling;
    if (_c3 == ip_mcica_full_sampling) {
      throw std::runtime_error("set_dimen: lines 118-118 not ported (not run in the reference cases)");
    }
    else if (_c3 == ip_mcica_single_sampling) {
      throw std::runtime_error("set_dimen: lines 120-120 not ported (not run in the reference cases)");
    }
    else if (_c3 == ip_mcica_optimal_sampling) {
      dimen.nd_subcol_req = (*mcica_data_p).n_subcol_req_optimal;
    }
    else {
      dimen.nd_subcol_req = 1;
    }
    }
  } else {
    throw std::runtime_error("set_dimen: lines 127-128 not ported (not run in the reference cases)");
  }
  if (control.l_cloud) {
    throw std::runtime_error("set_dimen: lines 132-138 not ported (not run in the reference cases)");
  } else {
    dimen.id_cloud_top = dimen.nd_layer;
    dimen.nd_layer_clr = dimen.nd_layer;
  }
  if ((n_aer_mode_p != nullptr)) {
    dimen.nd_aerosol_mode = std::max<int>(1, (*n_aer_mode_p));
  } else {
    throw std::runtime_error("set_dimen: lines 149-149 not ported (not run in the reference cases)");
  }
  if ((n_profile_aerosol_prsc_p != nullptr)) {
    throw std::runtime_error("set_dimen: lines 154-154 not ported (not run in the reference cases)");
  } else {
    dimen.nd_profile_aerosol_prsc = 1;
  }
  if ((n_profile_cloud_prsc_p != nullptr)) {
    throw std::runtime_error("set_dimen: lines 159-159 not ported (not run in the reference cases)");
  } else {
    dimen.nd_profile_cloud_prsc = 1;
  }
  if ((n_opt_level_aerosol_prsc_p != nullptr)) {
    throw std::runtime_error("set_dimen: lines 164-164 not ported (not run in the reference cases)");
  } else {
    dimen.nd_opt_level_aerosol_prsc = 1;
  }
  if ((n_opt_level_cloud_prsc_p != nullptr)) {
    throw std::runtime_error("set_dimen: lines 169-169 not ported (not run in the reference cases)");
  } else {
    dimen.nd_opt_level_cloud_prsc = 1;
  }
  if (control.l_tile) {
    dimen.nd_point_tile = std::max<int>(1, n_profile);
    if ((n_tile_p != nullptr)) {
      dimen.nd_tile = (*n_tile_p);
    } else {
      throw std::runtime_error("set_dimen: lines 181-181 not ported (not run in the reference cases)");
    }
  } else {
    throw std::runtime_error("set_dimen: lines 184-185 not ported (not run in the reference cases)");
  }
  if ((control.i_angular_integration == ip_two_stream)) {
    dimen.nd_viewing_level = 1;
    dimen.nd_radiance_profile = 1;
    dimen.nd_j_profile = 1;
    dimen.nd_direction = 1;
    dimen.nd_brdf_basis_fnc = 2;
    dimen.nd_brdf_trunc = 1;
    dimen.nd_flux_profile = dimen.nd_profile;
    dimen.nd_2sg_profile = dimen.nd_profile;
    dimen.nd_source_coeff = 2;
    dimen.nd_max_order = 1;
    dimen.nd_sph_coeff = 1;
    { const auto _c4 = control.i_solver;
    if (_c4 == ip_solver_mix_app_scat || _c4 == ip_solver_mix_direct || _c4 == ip_solver_mix_direct_hogan) {
      throw std::runtime_error("set_dimen: lines 205-206 not ported (not run in the reference cases)");
    }
    else if (_c4 == ip_solver_triple_app_scat || _c4 == ip_solver_triple || _c4 == ip_solver_triple_hogan) {
      throw std::runtime_error("set_dimen: lines 208-209 not ported (not run in the reference cases)");
    }
    else {
      dimen.nd_overlap_coeff = 1;
      dimen.nd_region = 2;
    }
    }
  } else if ((control.i_angular_integration == ip_spherical_harmonic)) {
    throw std::runtime_error("set_dimen: lines 217-261 not ported (not run in the reference cases)");
  }
}

}  // namespace lfric::physics
