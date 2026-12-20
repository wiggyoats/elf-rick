// def_dimen (SOCRATES): derived types
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

struct strdim {
  int nd_profile = 1;
  int nd_layer = 1;
  int nd_layer_clr = 1;
  int id_cloud_top = 1;
  int nd_2sg_profile = 1;
  int nd_flux_profile = 1;
  int nd_radiance_profile = 1;
  int nd_j_profile = 1;
  int nd_channel = 1;
  int nd_max_order = 1;
  int nd_direction = 1;
  int nd_viewing_level = 1;
  int nd_sph_coeff = 1;
  int nd_brdf_basis_fnc = 1;
  int nd_brdf_trunc = 1;
  int nd_tile_type = 1;
  int nd_aerosol_mode = 1;
  int nd_profile_aerosol_prsc = 1;
  int nd_profile_cloud_prsc = 1;
  int nd_opt_level_aerosol_prsc = 1;
  int nd_opt_level_cloud_prsc = 1;
  int nd_phf_term_aerosol_prsc = 1;
  int nd_phf_term_cloud_prsc = 1;
  int nd_cloud_component = 1;
  int nd_cloud_type = 1;
  int nd_cloud_representation = 1;
  int nd_column = 1;
  int nd_subcol_gen = 1;
  int nd_subcol_req = 1;
  int nd_overlap_coeff = 1;
  int nd_source_coeff = 1;
  int nd_region = 1;
  int nd_point_tile = 1;
  int nd_tile = 1;
  int nd_k_term_inner = 1;
};

}  // namespace lfric::physics
