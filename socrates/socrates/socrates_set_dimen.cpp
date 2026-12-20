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
  using rad_pcf::ip_sph_mode_flux;
  using rad_pcf::ip_trunc_triangular;
  using rad_pcf::ip_trunc_azim_sym;
  using rad_pcf::i_normal;
  using rad_pcf::i_err_fatal;
  using errormessagelength_mod::errormessagelength;
  const std::string routinename = "SET_DIMEN";
  static int ierr = i_normal;
  std::string cmessage(errormessagelength, ' ');
  dimen.nd_profile = n_profile;
  dimen.nd_layer = n_layer;
  if ((n_channel_p != nullptr)) {
    dimen.nd_channel = (*n_channel_p);
  } else {
    dimen.nd_channel = 1;
  }
  { const auto _c1 = control.i_cloud_representation;
  if (_c1 == ip_cloud_homogen || _c1 == ip_cloud_ice_water || _c1 == ip_cloud_combine_homogen || _c1 == ip_cloud_combine_ice_water) {
    dimen.nd_cloud_type = 2;
    dimen.nd_cloud_component = 2;
  }
  else if (_c1 == ip_cloud_conv_strat || _c1 == ip_cloud_csiw || _c1 == ip_cloud_split_homogen || _c1 == ip_cloud_split_ice_water) {
    dimen.nd_cloud_type = 4;
    dimen.nd_cloud_component = 4;
  }
  else {
    dimen.nd_cloud_type = 1;
    dimen.nd_cloud_component = 1;
  }
  }
  { const auto _c2 = control.i_cloud;
  if (_c2 == ip_cloud_column_max) {
    if ((n_cloud_layer_p != nullptr)) {
      dimen.nd_column = ((3 * (*n_cloud_layer_p)) + 2);
    } else {
      dimen.nd_column = ((3 * n_layer) + 2);
    }
  }
  else {
    dimen.nd_column = 1;
  }
  }
  if ((mcica_data_p != nullptr)) {
    if ((n_subcol_gen_p != nullptr)) {
      dimen.nd_subcol_gen = (*n_subcol_gen_p);
    } else {
      dimen.nd_subcol_gen = (*mcica_data_p).n_subcol_gen;
    }
    { const auto _c3 = control.i_mcica_sampling;
    if (_c3 == ip_mcica_full_sampling) {
      dimen.nd_subcol_req = dimen.nd_subcol_gen;
    }
    else if (_c3 == ip_mcica_single_sampling) {
      dimen.nd_subcol_req = (*mcica_data_p).n_subcol_req_single;
    }
    else if (_c3 == ip_mcica_optimal_sampling) {
      dimen.nd_subcol_req = (*mcica_data_p).n_subcol_req_optimal;
    }
    else {
      dimen.nd_subcol_req = 1;
    }
    }
  } else {
    dimen.nd_subcol_gen = 1;
    dimen.nd_subcol_req = 1;
  }
  if (control.l_cloud) {
    if ((n_cloud_layer_p != nullptr)) {
      dimen.id_cloud_top = ((dimen.nd_layer + 1) - std::max<int>(1, (*n_cloud_layer_p)));
      dimen.nd_layer_clr = (dimen.nd_layer - std::max<int>(0, (*n_cloud_layer_p)));
    } else {
      dimen.id_cloud_top = 1;
      dimen.nd_layer_clr = dimen.nd_layer;
    }
  } else {
    dimen.id_cloud_top = dimen.nd_layer;
    dimen.nd_layer_clr = dimen.nd_layer;
  }
  if ((n_aer_mode_p != nullptr)) {
    dimen.nd_aerosol_mode = std::max<int>(1, (*n_aer_mode_p));
  } else {
    dimen.nd_aerosol_mode = 1;
  }
  if ((n_profile_aerosol_prsc_p != nullptr)) {
    dimen.nd_profile_aerosol_prsc = (*n_profile_aerosol_prsc_p);
  } else {
    dimen.nd_profile_aerosol_prsc = 1;
  }
  if ((n_profile_cloud_prsc_p != nullptr)) {
    dimen.nd_profile_cloud_prsc = (*n_profile_cloud_prsc_p);
  } else {
    dimen.nd_profile_cloud_prsc = 1;
  }
  if ((n_opt_level_aerosol_prsc_p != nullptr)) {
    dimen.nd_opt_level_aerosol_prsc = (*n_opt_level_aerosol_prsc_p);
  } else {
    dimen.nd_opt_level_aerosol_prsc = 1;
  }
  if ((n_opt_level_cloud_prsc_p != nullptr)) {
    dimen.nd_opt_level_cloud_prsc = (*n_opt_level_cloud_prsc_p);
  } else {
    dimen.nd_opt_level_cloud_prsc = 1;
  }
  if (control.l_tile) {
    dimen.nd_point_tile = std::max<int>(1, n_profile);
    if ((n_tile_p != nullptr)) {
      dimen.nd_tile = (*n_tile_p);
    } else {
      dimen.nd_tile = 1;
    }
  } else {
    dimen.nd_point_tile = 1;
    dimen.nd_tile = 1;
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
      dimen.nd_overlap_coeff = 8;
      dimen.nd_region = 2;
    }
    else if (_c4 == ip_solver_triple_app_scat || _c4 == ip_solver_triple || _c4 == ip_solver_triple_hogan) {
      dimen.nd_overlap_coeff = 18;
      dimen.nd_region = 3;
    }
    else {
      dimen.nd_overlap_coeff = 1;
      dimen.nd_region = 2;
    }
    }
  } else if ((control.i_angular_integration == ip_spherical_harmonic)) {
    if ((n_direction_p != nullptr)) {
      dimen.nd_direction = (*n_direction_p);
    } else {
      dimen.nd_direction = 1;
    }
    if ((n_brdf_basis_fnc_p != nullptr)) {
      dimen.nd_brdf_basis_fnc = (*n_brdf_basis_fnc_p);
    } else {
      dimen.nd_brdf_basis_fnc = 2;
    }
    if ((n_brdf_trunc_p != nullptr)) {
      dimen.nd_brdf_trunc = (*n_brdf_trunc_p);
    } else {
      dimen.nd_brdf_trunc = 1;
    }
    dimen.nd_radiance_profile = dimen.nd_profile;
    dimen.nd_j_profile = 1;
    if ((control.i_sph_mode == ip_sph_mode_flux)) {
      dimen.nd_viewing_level = (n_layer + 1);
      dimen.nd_flux_profile = dimen.nd_profile;
    } else {
      if ((n_viewing_level_p != nullptr)) {
        dimen.nd_viewing_level = (*n_viewing_level_p);
      } else {
        dimen.nd_viewing_level = 1;
      }
      dimen.nd_flux_profile = 1;
    }
    dimen.nd_2sg_profile = 1;
    dimen.nd_source_coeff = 1;
    dimen.nd_overlap_coeff = 1;
    dimen.nd_region = 1;
    dimen.nd_max_order = (control.ls_global_trunc + 2);
    if ((control.i_truncation == ip_trunc_triangular)) {
      dimen.nd_sph_coeff = ((((control.ls_global_trunc + 3)) * ((control.ls_global_trunc + 4))) / 2);
    } else if ((control.i_truncation == ip_trunc_azim_sym)) {
      dimen.nd_sph_coeff = (control.ls_global_trunc + 2);
    } else {
      cmessage = "Illegal truncation";
      ierr = i_err_fatal;
      throw std::runtime_error("set_dimen: error exit (ereport): " + ftrim(cmessage));
    }
  }
}

}  // namespace lfric::physics
