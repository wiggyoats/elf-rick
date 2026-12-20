// inter_pt_lookup (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void inter_pt_lookup(int nd_profile, int nd_layer, int nd_pre, int nd_tmp, int nd_gas_frac, int nd_species, int nd_species_sb, int n_profile, int n_layer, int n_gas_frac, int n_absorb, int* type_absorb_p, lg* l_self_broadening_p, int* index_sb_p, lg l_water, lg l_mixing_ratio, int i_pointer_water, double* p_p, double* t_p, double* gas_mix_ratio_p, double* p_lookup_p, double* t_lookup_p, double* gf_lookup_p, double* fac00_p, double* fac01_p, double* fac10_p, double* fac11_p, int* jp_p, int* jt_p, int* jtt_p, double* fgf_p, int* jgf_p, int* jgfp1_p);

}  // namespace lfric::physics
