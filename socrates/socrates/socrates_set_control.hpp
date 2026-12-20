// socrates_set_control (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/socrates_def_diag.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

void set_control(strctrl& control, strdiag& diag, strspecdata* spectrum_p, lg* l_set_defaults_p, lg* l_rayleigh_p, lg* l_gas_p, lg* l_continuum_p, lg* l_cont_gen_p, lg* l_orog_p, lg* l_solvar_p, lg* l_rescale_p, lg* l_ir_source_quad_p, lg* l_mixing_ratio_p, lg* l_aerosol_p, lg* l_aerosol_mode_p, lg* l_aerosol_ccn_p, lg* l_tile_p, lg* l_flux_ground_p, Fa<lg, 1> l_flux_tile_a, int* n_tile_p, int* n_cloud_layer_p, int* n_aer_mode_p, int* isolir_p, int* i_scatter_method_p, int* i_gas_overlap_p, int* i_cloud_representation_p, int* i_overlap_p, int* i_inhom_p, int* i_cloud_entrapment_p, int* i_mcica_sampling_p, int* i_st_water_p, int* i_cnv_water_p, int* i_st_ice_p, int* i_cnv_ice_p, int* i_drop_re_p);

}  // namespace lfric::physics
