// um_ukca_init_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void aerosol_ukca_dust_only_init(int row_length, int rows, int model_levels, int bl_levels, double timestep, lg l_param_conv);
void um_ukca_init_ukca_init(int row_length, int rows, int model_levels, int bl_levels, int ntype, int npft, int i_brd_leaf, int i_ndl_leaf, int i_c3_grass, int i_c4_grass, int i_shrub, int i_urban, int i_lake, int i_soil, int i_ice, double dzsoil_layer1, double timestep, lg l_param_conv);
void set_ukca_field_lists();
void ukca_emiss_init();

void allocate_fastjx_filevars();
void deallocate_fastjx_filevars();
}  // namespace lfric::physics::uk
